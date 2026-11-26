import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
from scipy.ndimage import gaussian_filter1d, median_filter, binary_dilation
from scipy.optimize import curve_fit
from scipy.signal import find_peaks

from inspect_runs import OUT

ROOT = OUT.parents[2]
FOLDER = OUT / 'aligned_spectra'
PDF_FOLDER = ROOT / 'output' / 'pdf'
FACTOR = 8
VERSION = 3
plt.rcParams.update({'font.size': 8, 'pdf.fonttype': 42, 'font.family': 'DejaVu Sans'})


def lorentzian(f, amplitude, centre, gamma, floor):
    return floor + amplitude / (1 + ((f - centre) / gamma) ** 2)


def assess_average_fit(result):
    fit = result.get('average_fit')
    if result['kind'] == 'Driven' and fit and fit.get('accepted'):
        width = result['FWHM_mean_Hz']
        if fit['FWHM_Hz'] < .75 * width or abs(fit['centre_Hz']) > max(30, .2 * width):
            fit['accepted'] = False
            fit['reason'] = 'overlapping shifted drive features bias the additional Lorentzian fit to the mean'


def bin_power(f, p):
    n = len(f) // FACTOR * FACTOR
    return f[:n].reshape(-1, FACTOR).mean(axis=1), p[:n].reshape(-1, FACTOR).mean(axis=1)


def spur_mask(f, y):
    local = median_filter(y, size=31, mode='nearest')
    spikes = (y > 6 * local) & (y > 8 * np.median(y))
    return binary_dilation(spikes, iterations=1) | (np.abs(f) < 5)


def fit_slice(f, p, anomalous=False, halfwidth=1400, centre_hint=None, extra_spur_width_Hz=0):
    fb, yb = bin_power(f, p)
    excluded = spur_mask(fb, yb)
    if extra_spur_width_Hz:
        excluded = binary_dilation(excluded, iterations=int(np.ceil(extra_spur_width_Hz / np.median(np.diff(fb)))))
    if anomalous:
        return {'accepted': False, 'reason': 'recorded near-zero spike without a resolved mechanical envelope', 'excluded_bin_count': int(excluded.sum())}
    clean = np.interp(fb, fb[~excluded], yb[~excluded])
    smoothed = gaussian_filter1d(median_filter(clean, size=7, mode='nearest'), sigma=10)
    search = (np.abs(fb) < 6000)
    base = np.percentile(smoothed[search], 25)
    peaks, props = find_peaks(smoothed, prominence=.15 * base, distance=50)
    peaks = [i for i in peaks if search[i]]
    if centre_hint is not None:
        peaks = [i for i in peaks if abs(fb[i] - centre_hint) < 400]
    peaks = sorted(peaks, key=lambda i: smoothed[i], reverse=True)[:3]
    if not peaks:
        return {'accepted': False, 'reason': 'no resolved broad peak', 'excluded_bin_count': int(excluded.sum())}
    candidates = []
    for peak in peaks:
        seed = fb[peak]
        select = (np.abs(fb - seed) < halfwidth) & ~excluded
        x, y = fb[select], yb[select]
        scale = float(np.median(y))
        yn = y / scale
        sigma = np.maximum(median_filter(yn, size=11, mode='nearest'), .1) / np.sqrt(FACTOR)
        best = None
        for width in (70, 220, 600):
            try:
                popt, pcov = curve_fit(lorentzian, x, yn, p0=[max(.1, smoothed[peak] / scale - .5), seed, width, .6], bounds=([0, seed - 600, 10, 0], [1000, seed + 600, 1000, 10]), sigma=sigma, maxfev=5000, x_scale=[1, 100, 100, 1])
                for _ in range(2):
                    sigma = np.maximum(lorentzian(x, *popt), .1) / np.sqrt(FACTOR)
                    popt, pcov = curve_fit(lorentzian, x, yn, p0=popt, bounds=([0, seed - 600, 10, 0], [1000, seed + 600, 1000, 10]), sigma=sigma, maxfev=5000, x_scale=[1, 100, 100, 1])
                resid = (yn - lorentzian(x, *popt)) / sigma
                sse = float(np.sum(resid ** 2))
                if best is None or sse < best[0]:
                    best = sse, popt, pcov, sigma
            except (RuntimeError, ValueError):
                continue
        if best is None:
            continue
        sse, popt, pcov, sigma = best
        a, f0, gamma, floor = map(float, popt)
        errors = np.sqrt(np.maximum(0, np.diag(pcov)))
        flat = np.average(yn, weights=1 / sigma ** 2)
        null_sse = float(np.sum(((yn - flat) / sigma) ** 2))
        delta_bic = len(x) * np.log(null_sse / sse) - 3 * np.log(len(x))
        reasons = []
        if delta_bic < 25 or a / max(floor, 1e-12) < .35 or a < 4 * errors[0]:
            reasons.append('weak mechanical response')
        if gamma < 12 or gamma > 850 or errors[2] > .5 * gamma:
            reasons.append('linewidth unresolved or poorly constrained')
        if errors[1] > max(20, .5 * gamma) or min(f0 - x[0], x[-1] - f0) < 2 * gamma or abs(f0 - seed) > 590:
            reasons.append('centre poorly constrained or at fit boundary')
        fit = {'accepted': not reasons, 'reason': '; '.join(reasons) or 'resolved mechanical response', 'centre_Hz': f0, 'gamma_HWHM_Hz': gamma, 'FWHM_Hz': 2 * gamma, 'amplitude_W_Hz': a * scale, 'floor_W_Hz': floor * scale, 'centre_error_Hz': float(errors[1]), 'gamma_error_Hz': float(errors[2]), 'peak_over_floor': a / max(floor, 1e-12), 'delta_BIC': float(delta_bic), 'fit_window_Hz': [float(x[0]), float(x[-1])], 'excluded_bin_count': int(excluded[select | excluded].sum()), 'residual_RMS_fraction': float(np.sqrt(sse / len(x)) / np.sqrt(FACTOR))}
        candidates.append(fit)
    if not candidates:
        return {'accepted': False, 'reason': 'Lorentzian fit failed', 'excluded_bin_count': int(excluded.sum())}
    good = [v for v in candidates if v['accepted']]
    return max(good or candidates, key=lambda v: v['delta_BIC'])


def calculate(pair, details, force=False):
    rid, raw_id = pair['spectrum_run'], pair['raw_run']
    json_path = FOLDER / f'fit_{rid}.json'
    npz_path = FOLDER / f'average_{rid}.npz'
    cached = None
    if not force and json_path.exists() and npz_path.exists():
        result = json.loads(json_path.read_text())
        if result.get('version') == VERSION:
            return result
        if result.get('version') == 2 and not any(fit.get('accepted') and ((pair['kind'] == 'Driven' and fit.get('FWHM_Hz', 1000) < 150) or fit.get('residual_RMS_fraction', 0) > .8) for fit in result['slice_fits']):
            result['version'] = VERSION
            json_path.write_text(json.dumps(result, indent=2))
            return result
        if result.get('version') in (1, 2):
            cached = result['slice_fits']
    with np.load(OUT / 'maps_cache' / f'raw_map_{raw_id}.npz') as data:
        f, t, v = data['freq'], data['time'], data['voltage']
    rbw = float(details[rid]['metadata']['rbw'])
    p = v ** 2 / (50 * rbw)
    results = []
    for index, time in enumerate(t):
        fit = dict(cached[index]) if cached else fit_slice(f, p[index], rid in (2934, 2936))
        if fit.get('accepted') and fit.get('residual_RMS_fraction', 0) > .8:
            refined = fit_slice(f, p[index], halfwidth=900, centre_hint=fit['centre_Hz'])
            if refined.get('accepted') and refined.get('residual_RMS_fraction', 0) <= .8:
                fit = refined
                fit['window_refined'] = True
            else:
                fit['accepted'] = False
                fit['reason'] = 'additional response is inconsistent with one well-constrained Lorentzian'
        if fit.get('accepted') and pair['kind'] == 'Driven' and fit['FWHM_Hz'] < 150:
            refined = fit_slice(f, p[index], centre_hint=fit['centre_Hz'], extra_spur_width_Hz=40)
            if refined.get('accepted') and refined.get('FWHM_Hz', 0) >= 150:
                fit = refined
                fit['extra_spur_width_Hz'] = 40
            else:
                fit['accepted'] = False
                fit['reason'] = 'fit centre follows the narrow drive feature rather than a resolved broad mechanical response'
        fit.update(time_index=index, saved_time_s=float(time))
        results.append(fit)
    accepted = [r for r in results if r['accepted']]
    ids = np.array([r['time_index'] for r in accepted], int)
    df = float(np.median(np.diff(f)))
    arrays = {'raw_freq_Hz': f, 'unaligned_all_psd_W_Hz': p.mean(axis=0), 'times_s': t, 'accepted_indices': ids}
    summary = {**pair, 'version': VERSION, 'rbw_Hz': rbw, 'raw_df_Hz': df, 'fit_bin_width_Hz': FACTOR * df, 'total_time_slices': len(t), 'accepted_time_slices': len(accepted), 'slice_fits': results}
    if accepted:
        centres = np.array([r['centre_Hz'] for r in accepted])
        gammas = np.array([r['gamma_HWHM_Hz'] for r in accepted])
        lo, hi = np.max(f[0] - centres), np.min(f[-1] - centres)
        relative = np.arange(np.ceil(lo / df), np.floor(hi / df) + 1) * df
        shifted = np.array([np.interp(relative + centre, f, p[index]) for index, centre in zip(ids, centres)])
        average = shifted.mean(axis=0)
        fref = float(centres.mean())
        unaligned = np.interp(relative + fref, f, p[ids].mean(axis=0))
        avg_fit = fit_slice(relative, average)
        arrays.update(relative_freq_Hz=relative, shifted_psd_W_Hz=shifted, aligned_mean_psd_W_Hz=average, aligned_sem_W_Hz=shifted.std(axis=0, ddof=1) / np.sqrt(len(ids)) if len(ids) > 1 else np.full_like(average, np.nan), unaligned_selected_psd_W_Hz=unaligned, mean_slice_model_W_Hz=np.mean([lorentzian(relative, r['amplitude_W_Hz'], 0, r['gamma_HWHM_Hz'], r['floor_W_Hz']) for r in accepted], axis=0))
        summary.update(reference_centre_Hz=fref, centre_min_Hz=float(centres.min()), centre_max_Hz=float(centres.max()), FWHM_mean_Hz=float(2 * gammas.mean()), FWHM_slice_SD_Hz=float(2 * gammas.std(ddof=1)) if len(gammas) > 1 else None, average_fit=avg_fit)
    else:
        summary.update(reference_centre_Hz=None, average_fit=None)
    np.savez_compressed(npz_path, **arrays)
    assess_average_fit(summary)
    json_path.write_text(json.dumps(summary, indent=2))
    return summary


def fit_page(pdf, result):
    rid, raw_id = result['spectrum_run'], result['raw_run']
    with np.load(OUT / 'maps_cache' / f'raw_map_{raw_id}.npz') as data:
        f, v = data['freq'], data['voltage']
    p = v ** 2 / (50 * result['rbw_Hz'])
    fig, axes = plt.subplots(4, 2, figsize=(11.69, 8.27))
    fig.subplots_adjust(top=.83, bottom=.09, left=.075, right=.96, hspace=.75, wspace=.24)
    fig.suptitle(f"Spectrum {result['spectrum_number']} | runs {rid}/{raw_id} | T_MC = {result['T_spectrum_mK']:.2f} mK", x=.075, ha='left', fontsize=14, weight='bold')
    fig.text(.075, .91, 'Each saved time slice: frequency-bin means for fitting; red Lorentzian + floor; narrow spur bins excluded from the fit.', fontsize=8)
    for index, (ax, fit) in enumerate(zip(axes.flat, result['slice_fits'])):
        fb, yb = bin_power(f, p[index])
        mask = spur_mask(fb, yb)
        if fit.get('extra_spur_width_Hz'):
            mask = binary_dilation(mask, iterations=int(np.ceil(fit['extra_spur_width_Hz'] / np.median(np.diff(fb)))))
        if 'centre_Hz' in fit:
            centre = fit['centre_Hz']
            x = np.linspace(*fit['fit_window_Hz'], 500)
            ax.plot(x / 1000, lorentzian(x, fit['amplitude_W_Hz'], centre, fit['gamma_HWHM_Hz'], fit['floor_W_Hz']) / 1e-15, color='#c72c38', lw=1.2)
            ax.set_xlim(max(f[0], centre - 1200) / 1000, min(f[-1], centre + 1200) / 1000)
            subtitle = f"f0={centre:+.0f} Hz | FWHM={fit['FWHM_Hz']:.0f} Hz"
        else:
            ax.set_xlim((-1, 1) if rid in (2934, 2936) else (-6, 6))
            subtitle = fit['reason']
        limits = ax.get_xlim()
        visible = (fb / 1000 >= limits[0]) & (fb / 1000 <= limits[1])
        ax.plot(fb[visible] / 1000, yb[visible] / 1e-15, color='#247394', lw=.5)
        ax.scatter(fb[mask & visible] / 1000, yb[mask & visible] / 1e-15, s=8, color='#d79516', marker='x', zorder=3)
        ax.set_yscale('log')
        ax.set_title(f"Slice {index + 1}, t={fit['saved_time_s']:.2f} s | {'USED' if fit['accepted'] else 'EXCLUDED'}\n{subtitle}", fontsize=8, color='#17344d' if fit['accepted'] else '#9e2633', loc='left')
        ax.set_xlabel('Frequency offset (kHz)', fontsize=7)
        ax.set_ylabel('PSD (fW/Hz)', fontsize=7)
        ax.tick_params(labelsize=6.5)
        ax.grid(alpha=.15)
    fig.text(.075, .018, f"{result['accepted_time_slices']}/{result['total_time_slices']} slices used | PSD = Voltage_fft^2/(50 ohm x stored rbw) | raw bins retained in the aligned mean", fontsize=7)
    pdf.savefig(fig)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--numbers', default='')
    parser.add_argument('--force', action='store_true')
    args = parser.parse_args()
    FOLDER.mkdir(exist_ok=True)
    PDF_FOLDER.mkdir(exist_ok=True)
    atlas = json.loads((OUT / 'atlas_pairing.json').read_text())
    details = {r['run_id']: r for r in json.loads((OUT / 'run_details.json').read_text())}
    selection = set(map(int, args.numbers.split(','))) if args.numbers else None
    results = []
    for pair in atlas['pairs']:
        if selection is not None and pair['spectrum_number'] not in selection:
            continue
        result = calculate(pair, details, args.force)
        results.append(result)
        print('FIT', result['spectrum_number'], result['spectrum_run'], 'accepted', result['accepted_time_slices'], '/', result['total_time_slices'], 'FWHM', result.get('FWHM_mean_Hz'), 'centres', result.get('centre_min_Hz'), result.get('centre_max_Hz'), flush=True)
    suffix = '_pilot' if selection else ''
    fit_pdf = PDF_FOLDER / f'CD11_D7_C1_Lorentzian_timeslice_checks{suffix}.pdf'
    with PdfPages(fit_pdf) as pdf:
        for result in results:
            fit_page(pdf, result)
    (FOLDER / f'fit_results{suffix}.json').write_text(json.dumps(results, indent=2))
    print('FIT PDF', fit_pdf, flush=True)


if __name__ == '__main__':
    main()
