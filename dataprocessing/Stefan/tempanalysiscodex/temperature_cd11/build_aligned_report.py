import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

from align_spectra import FOLDER, PDF_FOLDER, lorentzian, assess_average_fit
from build_atlas import footer, style_table, stamp
from inspect_runs import OUT

PDF_PATH = PDF_FOLDER / 'CD11_D7_C1_frequency_aligned_time_averages.pdf'
plt.rcParams.update({'font.size': 9, 'axes.titlesize': 9, 'axes.labelsize': 8, 'xtick.labelsize': 7.5, 'ytick.labelsize': 7.5})


def cover(pdf, results):
    fig = plt.figure(figsize=(11.69, 8.27))
    fig.text(.07, .91, 'CD11_D7_C1: frequency-aligned time averages', fontsize=18, weight='bold', color='#17344d')
    used = sum(r['accepted_time_slices'] for r in results)
    nmap = sum(r['accepted_time_slices'] > 0 for r in results)
    fig.text(.07, .85, f'16-17 October 2024 | spectra 1-72 | {used}/576 slices used in {nmap}/72 aligned averages', fontsize=11)
    lines = [
        'Time-step audit: all 8 saved steps are present in every main and raw run; 576 slices total.',
        'Saved times (s): 0, 23.86, 47.72, 71.58, 95.44, 119.30, 143.16, 167.02. These are stored setpoints.',
        'PSD is reconstructed from raw Voltage_fft: V^2/(50 ohm x stored rbw). The raw grid is 0.419 Hz.',
        'Fit each slice with a Lorentzian plus constant floor. Narrow spurs and the DC core are excluded from fitting.',
        'Fits use 8-bin means (3.352 Hz) to reduce noise; the aligned averages retain the raw 0.419 Hz grid.',
        'Shift each accepted measured slice by its fitted centre, then take an equal-weight arithmetic time average.',
        'Interpolation uses the common frequency overlap, with no extrapolation and no amplitude normalization.',
        'Spurs and the background remain in the measured averages. Rejected slices are explicitly listed.',
    ]
    for i, text in enumerate(lines):
        fig.text(.07, .78 - .041 * i, text, fontsize=9)
    notes = [
        'Blue: frequency-aligned measured mean. Grey: direct mean of the same accepted slices, before alignment.',
        'Red: mean of the centred slice Lorentzians. Black dotted: Lorentzian fit to the aligned measured mean, when valid.',
        'Right panels show fitted centre frequency versus saved time_param. Numbers identify the included slices.',
        'Reported mean FWHM and SD describe the individual accepted slice fits; the aligned-mean fit is listed separately.',
        'Reliable fits require a resolved peak, a constrained centre and width, and improvement over a flat background.',
        'Spectra without reliable centres show their direct measured mean; no frequency-adjusted mean is claimed.',
        'The companion timeslice-check PDF shows all 576 slice decisions and their Lorentzian fits.',
        'Overlapping shifted drive features can bias an additional fit to the mean; such average fits are omitted.',
    ]
    for i, text in enumerate(notes):
        fig.text(.07, .40 - .041 * i, text, fontsize=8.5, color='0.3')
    footer(fig, 1, 'Method and audit')
    pdf.savefig(fig)
    plt.close(fig)


def average_page(pdf, chunk, page, kind, details):
    fig = plt.figure(figsize=(11.69, 8.27))
    fig.text(.07, .956, f'{kind} spectra | frequency-aligned measured time averages', fontsize=13, weight='bold', color='#17344d')
    for row, result in enumerate(chunk):
        rid, number = result['spectrum_run'], result['spectrum_number']
        n = result['accepted_time_slices']
        bottom = .62 if row == 0 else .19
        ax = fig.add_axes([.07, bottom, .52, .235])
        cx = fig.add_axes([.72, bottom, .225, .235])
        with np.load(FOLDER / f'average_{rid}.npz') as data:
            if n:
                x, y = data['relative_freq_Hz'], data['aligned_mean_psd_W_Hz']
                unaligned, model = data['unaligned_selected_psd_W_Hz'], data['mean_slice_model_W_Hz']
                halfwidth = max(1000, 2.5 * result['FWHM_mean_Hz'])
                visible = np.abs(x) < halfwidth
                ax.plot(x[visible], unaligned[visible] / 1e-15, color='0.65', lw=.7, alpha=.85, label='Before alignment')
                ax.plot(x[visible], y[visible] / 1e-15, color='#247394', lw=.7, label='Aligned measured mean')
                ax.plot(x[visible], model[visible] / 1e-15, color='#c72c38', lw=1.3, label='Mean slice Lorentzians')
                avg_fit = result['average_fit']
                if avg_fit and avg_fit.get('accepted'):
                    ax.plot(x[visible], lorentzian(x[visible], avg_fit['amplitude_W_Hz'], avg_fit['centre_Hz'], avg_fit['gamma_HWHM_Hz'], avg_fit['floor_W_Hz']) / 1e-15, color='black', ls=':', lw=1.1, label='Aligned-mean fit')
                ax.set_xlim(-halfwidth, halfwidth)
                accepted = [fit for fit in result['slice_fits'] if fit['accepted']]
                ts = [fit['saved_time_s'] for fit in accepted]
                centres = [fit['centre_Hz'] for fit in accepted]
                cx.plot(ts, centres, 'o-', color='#247394', ms=3.5, lw=.8)
                for fit in accepted:
                    cx.annotate(str(fit['time_index'] + 1), (fit['saved_time_s'], fit['centre_Hz']), xytext=(3, 4), textcoords='offset points', fontsize=6.5)
                cx.set(xlim=(-6, 174), xlabel='Saved time_param (s)', ylabel='Fitted frequency offset (Hz)')
                cx.ticklabel_format(axis='y', useOffset=False, style='plain')
                cx.locator_params(axis='y', nbins=4)
                cx.grid(alpha=.2)
                cx.set_title(f'Mechanical centres | {n}/8 slices used', loc='left', pad=8)
                sd = result['FWHM_slice_SD_Hz']
                sd_label = f' +/- {sd:.0f} Hz SD' if sd is not None else ' Hz (one slice)'
                note = f"Mean slice FWHM = {result['FWHM_mean_Hz']:.0f}{sd_label} | mean f0 = {result['reference_centre_Hz']:+.0f} Hz | f0 span = {result['centre_max_Hz'] - result['centre_min_Hz']:.0f} Hz"
                if avg_fit and avg_fit.get('accepted'):
                    second = f"Aligned-mean Lorentzian FWHM = {avg_fit['FWHM_Hz']:.0f} Hz | residual centre = {avg_fit['centre_Hz']:+.1f} Hz"
                else:
                    second = 'Aligned-mean Lorentzian fit is not reliable; the measured average is retained.'
                ax.set_xlabel('Frequency relative to each fitted slice centre (Hz)')
            else:
                x, y = data['raw_freq_Hz'], data['unaligned_all_psd_W_Hz']
                ax.plot(x, y / 1e-15, color='0.5', lw=.7, label='Direct measured mean, all 8 slices')
                ax.set(xlim=(-6000, 6000), xlabel='Stored frequency offset (Hz)')
                cx.axis('off')
                cx.text(.5, .55, 'No reliable mechanical\ncentre frequencies', ha='center', va='center', transform=cx.transAxes, color='#9e2633', fontsize=10)
                note = 'No frequency-aligned average: none of the 8 slices has a reliable mechanical Lorentzian fit.'
                second = 'The direct measured average is shown without a frequency adjustment.'
            ax.set_yscale('log')
            ax.set_ylabel('PSD (fW/Hz)')
            ax.grid(alpha=.15)
            ax.legend(fontsize=6.5, loc='upper right', framealpha=.9)
        ax.set_title(f"Spectrum {number} | runs {rid}/{result['raw_run']} | T_MC = {result['T_spectrum_mK']:.2f} mK\n{stamp(details[rid]['start_local'])} | {kind} | {n}/8 slices", loc='left', pad=8)
        fig.text(.07, bottom - .077, note, fontsize=8.5)
        fig.text(.07, bottom - .106, second, fontsize=8, color='0.3')
        rejected = [str(fit['time_index'] + 1) for fit in result['slice_fits'] if not fit['accepted']]
        if rejected:
            fig.text(.07, bottom - .135, 'Excluded slices: ' + ', '.join(rejected) + ' (individual reasons and fits in the companion PDF and CSV).', fontsize=7.7, color='#9e2633')
        result['average_pdf_page'] = page
    footer(fig, page, kind)
    pdf.savefig(fig)
    plt.close(fig)


def index_pages(pdf, results, page):
    for start in range(0, len(results), 24):
        fig = plt.figure(figsize=(11.69, 8.27))
        fig.text(.07, .92, 'Spectrum index and Lorentzian results', fontsize=16, weight='bold', color='#17344d')
        fig.text(.07, .865, 'Slice FWHM values are means +/- the slice-to-slice SD. Average-fit width is a separate fit to the aligned mean.', fontsize=9)
        rows = []
        for r in results[start:start + 24]:
            n, avg = r['accepted_time_slices'], r['average_fit']
            width = f"{r['FWHM_mean_Hz']:.0f} +/- {r['FWHM_slice_SD_Hz']:.0f}" if n > 1 else f"{r['FWHM_mean_Hz']:.0f}" if n else '-'
            rows.append([str(r['spectrum_number']), str(r['spectrum_run']), r['kind'], f"{r['T_spectrum_mK']:.2f}", f'{n}/8', f"{r['reference_centre_Hz']:+.0f}" if n else '-', f"{r['centre_max_Hz'] - r['centre_min_Hz']:.0f}" if n else '-', width, f"{avg['FWHM_Hz']:.0f}" if avg and avg.get('accepted') else '-', str(r['average_pdf_page'])])
        ax = fig.add_axes([.07, .14, .87, .67])
        ax.axis('off')
        table = ax.table(cellText=rows, colLabels=['No.', 'Run', 'Type', 'T (mK)', 'Used', 'f0 (Hz)', 'Span (Hz)', 'Slice FWHM (Hz)', 'Avg FWHM', 'Page'], colWidths=[.045, .065, .085, .08, .07, .09, .09, .21, .115, .05], cellLoc='left', colLoc='left', bbox=[0, 0, 1, 1])
        style_table(table, 7.5)
        footer(fig, page + start // 24, 'Spectrum index')
        pdf.savefig(fig)
        plt.close(fig)


def main():
    atlas = json.loads((OUT / 'atlas_pairing.json').read_text())
    results = [json.loads((FOLDER / f"fit_{p['spectrum_run']}.json").read_text()) for p in atlas['pairs']]
    for result in results:
        assess_average_fit(result)
        (FOLDER / f"fit_{result['spectrum_run']}.json").write_text(json.dumps(result, indent=2))
    details = {r['run_id']: r for r in json.loads((OUT / 'run_details.json').read_text())}
    with PdfPages(PDF_PATH, metadata={'Title': 'CD11_D7_C1 frequency-aligned measured time averages', 'Subject': 'All saved time slices audited; per-slice mechanical Lorentzian centres; raw frequency grid'}) as pdf:
        cover(pdf, results)
        page = 2
        for kind in ('Thermal', 'Driven', 'Cross-cap'):
            group = [r for r in results if r['kind'] == kind]
            for start in range(0, len(group), 2):
                average_page(pdf, group[start:start + 2], page, kind, details)
                page += 1
        index_pages(pdf, results, page)
        print('AVERAGE PDF', PDF_PATH, 'pages', pdf.get_pagecount())
    keys = ['spectrum_number', 'spectrum_run', 'raw_run', 'kind', 'T_spectrum_mK', 'total_time_slices', 'accepted_time_slices', 'reference_centre_Hz', 'centre_min_Hz', 'centre_max_Hz', 'FWHM_mean_Hz', 'FWHM_slice_SD_Hz', 'average_FWHM_Hz', 'average_fit_accepted', 'average_pdf_page']
    with (FOLDER / 'aligned_summary.csv').open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=keys, extrasaction='ignore')
        writer.writeheader()
        for r in results:
            avg = r['average_fit'] or {}
            writer.writerow({**r, 'average_FWHM_Hz': avg.get('FWHM_Hz'), 'average_fit_accepted': avg.get('accepted', False)})
    slice_rows = []
    for r in results:
        for fit in r['slice_fits']:
            slice_rows.append({'spectrum_number': r['spectrum_number'], 'spectrum_run': r['spectrum_run'], 'T_spectrum_mK': r['T_spectrum_mK'], **fit})
    keys = list(dict.fromkeys(key for row in slice_rows for key in row))
    with (FOLDER / 'slice_fits.csv').open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=keys)
        writer.writeheader()
        writer.writerows(slice_rows)
    (FOLDER / 'aligned_report.json').write_text(json.dumps(results, indent=2))
    print('SUMMARY', sum(r['accepted_time_slices'] for r in results), 'accepted slices;', sum(r['accepted_time_slices'] > 0 for r in results), 'aligned spectra')
    print('NO ALIGNED MEAN', [(r['spectrum_number'], r['spectrum_run']) for r in results if not r['accepted_time_slices']])


if __name__ == '__main__':
    main()
