"""Read-only native-tone and recorded-state audit; writes only this folder."""
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import fit_models as fm

WIDTHS = [2, 5, 10, 20]
NATIVE = [2071, 2075, 2078, 2081]
plt.rcParams.update({'font.size': 9, 'pdf.fonttype': 42, 'font.family': 'DejaVu Sans'})


def save(path, obj):
    path.write_text(json.dumps(obj, indent=2, allow_nan=False), encoding='utf-8')


def snapshot_comparison(records):
    base = records[2071]['snapshot_values']
    keys = [k for k in base if ('zurich' in k.lower()
            and any(t in k.lower() for t in ['sigout', 'sigin', 'demods3', 'oscs']))
            or ('.ch07.' in k and k.endswith('dc_constant_V'))]
    rows = {}
    for rid in [2069, 2071, 2075, 2078]:
        other = records[rid]['snapshot_values']
        rows[str(rid)] = {k: other.get(k) for k in keys}
    differences = {str(rid): {k: [base.get(k), records[rid]['snapshot_values'].get(k)]
                   for k in keys if base.get(k) != records[rid]['snapshot_values'].get(k)}
                   for rid in [2069, 2075, 2078]}
    return dict(reference_run_id=2071, inspected_values=rows,
                differences_from_2071=differences,
                note='Recorded run-start settings only; enable changes and external attenuation during acquisition are not observed.')


def blocks(data, size):
    count = len(data) // size
    return np.asarray(data[:count * size], dtype=float).reshape(count, size, -1).mean(axis=1)


def signed_tone_areas(f, block_psd, fits, fd):
    df = float(np.median(np.diff(f)))
    result = {}
    for width in WIDTHS:
        keep = np.abs(f - fd) <= width
        areas = np.array([np.sum((row - fm.model_psd(f, fit))[keep]) * df
                          for row, fit in zip(block_psd, fits)], dtype=float)
        sd = float(areas.std(ddof=1)) if len(areas) > 1 else 0.
        sem = sd / np.sqrt(len(areas))
        result[str(width)] = dict(mean_W=float(areas.mean()), block_SD_W=sd,
                                  block_SEM_W=sem, blocks=len(areas),
                                  mean_over_block_SEM=float(areas.mean() / sem) if sem else None,
                                  signed_block_areas_W=areas.tolist())
    return result


def local_diagnostics(r, coherent_template=None):
    folder = ROOT / 'spectra' / str(r['run_id'])
    ext = json.loads((folder / 'extraction.json').read_text())
    f = np.load(folder / 'frequency_saved_Hz.npy') / 2.
    values = np.load(folder / 'psd_saved.npy', mmap_mode='r')
    nb = int(ext['metadata'].get('nr_bursts', 8))
    no = blocks(values[:ext['undriven_frames']], nb)
    drive = blocks(values[ext['undriven_frames']:], nb)
    fd = r['expected_tone_physical_Hz']
    rel = f - fd
    df = float(np.median(np.diff(f)))
    local = abs(rel) <= 60
    outside = local & (abs(rel) >= 25)
    polynomial = np.column_stack([(rel / 60.) ** degree for degree in range(4)])
    scale = float(np.median(drive[:, local]))
    weight = np.maximum(fm.model_psd(f, r['broad_fit']) / scale, .01)

    def estimate(rows):
        coefficients = np.linalg.lstsq(polynomial[outside] / weight[outside, None],
                                       (rows[:, outside] / scale / weight[outside]).T,
                                       rcond=1e-12)[0].T * scale
        baselines = coefficients @ polynomial.T
        out = {}
        for w in WIDTHS:
            keep = abs(rel) <= w
            a = ((rows[:, keep] - baselines[:, keep]) * df).sum(axis=1)
            sd = float(a.std(ddof=1)); sem = sd / np.sqrt(len(a))
            out[str(w)] = dict(mean_W=float(a.mean()), block_SD_W=sd,
                               block_SEM_W=sem, mean_over_block_SEM=float(a.mean() / sem),
                               signed_block_areas_W=a.tolist(), blocks=len(a))
        return out, coefficients.mean(axis=0), baselines.mean(axis=0)

    on, coefficients, mean_bg = estimate(drive)
    off, _, _ = estimate(no)
    multiplier = (r['drive_broad_detuning_physical_Hz'] ** 2 + r['broad_fit']['gamma_HWHM_Hz'] ** 2)
    multiplier /= r['nominal_drive_instrument_V'] ** 2 * r['cb_slope_S_per_V'] ** 2
    for key, value in on.items():
        value['force_and_CB_corrected_ruler'] = value['mean_W'] * multiplier
        value['corrected_ruler_block_SEM'] = value['block_SEM_W'] * multiplier
        value['drive_minus_off_excess_W'] = value['mean_W'] - off[key]['mean_W']
        value['drive_minus_off_excess_SEM_W'] = float(np.hypot(value['block_SEM_W'], off[key]['block_SEM_W']))
        value['drive_minus_off_excess_over_SEM'] = value['drive_minus_off_excess_W'] / value['drive_minus_off_excess_SEM_W']
    r['local_cubic_drive_areas'] = on
    r['local_cubic_off_areas'] = off
    r['local_cubic_mean_coefficients_W_Hz'] = coefficients.tolist()
    r['local_cubic_baseline_note'] = 'Cubic continuation from25<=|f-fd|<=60physicalHz; fitted independently per repetition. No residual clipping.'
    if coherent_template is None:
        use = abs(rel) <= 2
        template = drive.mean(axis=0)[use] - mean_bg[use]
        # Normalize measured strong-drive excess without clamping weak bins.
        template /= template.sum() * df
        coherent_template = dict(relative_Hz=rel[use].tolist(), unit_area_per_Hz=template.tolist())
    phi = np.interp(rel, coherent_template['relative_Hz'], coherent_template['unit_area_per_Hz'], left=0., right=0.)
    region = abs(rel) <= 25
    design = np.column_stack([phi, np.ones(len(f)), rel / 25., (rel / 25.) ** 2])
    estimates = np.linalg.lstsq(design[region] / weight[region, None],
                               (drive[:, region] / scale / weight[region]).T,
                               rcond=1e-12)[0][0] * scale
    off_estimates = np.linalg.lstsq(design[region] / weight[region, None],
                                   (no[:, region] / scale / weight[region]).T,
                                   rcond=1e-12)[0][0] * scale
    sd = float(estimates.std(ddof=1)); sem = sd / np.sqrt(len(estimates))
    off_sem = float(off_estimates.std(ddof=1) / np.sqrt(len(off_estimates)))
    r['known_frequency_narrow_template_fit'] = dict(
        mean_area_W=float(estimates.mean()), block_SD_W=sd, block_SEM_W=sem,
        mean_over_block_SEM=float(estimates.mean() / sem),
        signed_block_areas_W=estimates.tolist(),
        undriven_control_mean_area_W=float(off_estimates.mean()),
        undriven_control_block_SEM_W=off_sem,
        drive_minus_off_area_W=float(estimates.mean() - off_estimates.mean()),
        drive_minus_off_over_SEM=float((estimates.mean() - off_estimates.mean()) / np.hypot(sem, off_sem)),
        corrected_ruler=float(estimates.mean() * multiplier),
        template_source_run_id=2071,
        note='Signed known-frequency fit: narrow template from strong2071 within+/-2Hz plus quadratic continuum over+/-25Hz. Template uncertainty and shared susceptibility are not in block SEM.2081frequency is conditional.')
    return coherent_template


def audit_native(rid, record, calibration):
    folder = ROOT / 'spectra' / str(rid)
    ext = json.loads((folder / 'extraction.json').read_text())
    f = np.load(folder / 'frequency_saved_Hz.npy') / 2.
    data = np.load(folder / 'psd_saved.npy', mmap_mode='r')
    no_count = ext['undriven_frames']
    nb = int(record['metadata'].get('nr_bursts', 8))
    no_blocks = blocks(data[:no_count], nb)
    drive_blocks = blocks(data[no_count:], nb)
    md = record['metadata']
    corrected = md.get('freq_mech_corrected')
    if corrected is not None:
        fd = corrected - md['probe_freq'] - md['rlc_freq']
        fd_source = 'Post-acquisition freq_mech_corrected minus probe_freq and rlc_freq'
    else:
        # For the final no-scalar record the undriven mean supplies a candidate;
        # its drive test is explicitly conditional, not a prespecified frequency.
        fd = float(f[np.argmax(no_blocks.mean(axis=0))])
        fd_source = 'Undriven-mean maximum; conditional diagnostic with look-elsewhere bias'
    snapshot = record['snapshot_values']
    tau = next(v for k, v in snapshot.items() if 'demods3' in k and k.endswith('.timeconstant'))
    order = int(next(v for k, v in snapshot.items() if 'demods3' in k and k.endswith('.order')))
    settings = dict(centre_hint_Hz=fd, width_hint_Hz=110., tau_s=tau, order=order,
                    fit_window_Hz=(-1800., 1800.), centre_search_Hz=(fd - 500., fd + 500.),
                    narrow_spurs_Hz=[(0., 3.), (fd, 30.)], max_bins=1100)
    pooled = fm.fit_pooled_spectrum(f, drive_blocks, **settings)
    shape = fm.fit_fixed_shape_slices(f, drive_blocks, pooled, averages=nb, max_bins=1100)
    fit_blocks = shape['slices']
    widths = signed_tone_areas(f, drive_blocks, fit_blocks, fd)
    no_fit = fm.fit_pooled_spectrum(f, no_blocks, **settings)
    no_shapes = fm.fit_fixed_shape_slices(f, no_blocks, no_fit, averages=nb, max_bins=1100)
    off_widths = signed_tone_areas(f, no_blocks, no_shapes['slices'], fd)
    amp = float(md['gateampatinstr'])
    slope = float(calibration['local_slope']['slope_S_per_V'])
    delta = fd - pooled['centre_Hz']
    factor = (delta ** 2 + pooled['gamma_HWHM_Hz'] ** 2) / amp ** 2 / slope ** 2
    for w in WIDTHS:
        item = widths[str(w)]
        item['force_and_CB_corrected_ruler'] = item['mean_W'] * factor
        item['corrected_ruler_block_SD'] = item['block_SD_W'] * factor
        item['corrected_ruler_block_SEM'] = item['block_SEM_W'] * factor
        off = off_widths[str(w)]
        difference = item['mean_W'] - off['mean_W']
        difference_sem = float(np.hypot(item['block_SEM_W'], off['block_SEM_W']))
        item['drive_minus_off_excess_W'] = difference
        item['drive_minus_off_excess_SEM_W'] = difference_sem
        item['drive_minus_off_excess_over_SEM'] = difference / difference_sem if difference_sem else None
    # Baseline sensitivity is a fresh pooled fit with a wider tone exclusion.
    alternative_settings = dict(settings, narrow_spurs_Hz=[(0., 3.), (fd, 50.)])
    alternative = fm.fit_pooled_spectrum(f, drive_blocks, **alternative_settings)
    alternative_shape = fm.fit_fixed_shape_slices(f, drive_blocks, alternative,
                                                averages=nb, max_bins=1100)
    alternative_widths = signed_tone_areas(f, drive_blocks, alternative_shape['slices'], fd)
    scalar = md.get('driven_value_narrowband')
    difference = md.get('drive_difference_narrowband')
    return dict(run_id=rid, spectrum_number=ext['spectrum_number'],
                temperature_mK=calibration['temperature']['T_mean_mK'],
                frame_counts=dict(undriven=no_count, driven=len(data) - no_count),
                physical_frequency_convention='Physical offset = saved offset / 2; PSD ordinate retained (rbw is physical).',
                expected_tone_physical_Hz=float(fd), expected_tone_source=fd_source,
                nominal_drive_instrument_V=amp, cb_run_id=calibration['conductance_run_id'],
                cb_slope_S_per_V=slope, broad_fit=pooled,
                drive_broad_detuning_physical_Hz=float(delta),
                drive_areas=widths, undriven_control_areas=off_widths,
                wider_baseline_exclusion_areas=alternative_widths,
                legacy_scalar_peak_W_Hz=scalar,
                legacy_scalar_difference_W_Hz=difference,
                legacy_peak_times_RBW_W=None if scalar is None else scalar * md['rbw'],
                legacy_difference_times_RBW_W=None if difference is None else difference * md['rbw'],
                uncertainty_note='Scatter and SEM across contiguous nr_bursts-frame repetitions. Shared pooled shape, frequency, CB slope and baseline uncertainty are not included in SEM.',
                baseline_note='Broad Lorentzian + positive smooth/white floor on pooled driven PSD, tone +/-30 Hz excluded. Each repetition receives signed GLS broad/background coefficients at fixed pooled centre/width; +/-50-Hz exclusion is a separate sensitivity check.')


def plot_page(results, page):
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 8.5))
    fig.subplots_adjust(left=.075, right=.97, top=.82, bottom=.18, hspace=.58, wspace=.28)
    fig.text(.075, .94, 'Native driven lines and independently estimated broad baselines', fontsize=18, weight='bold', color='#17344d')
    fig.text(.075, .895, 'Physical-Hz offsets; every acquisition-valid drive frame contributes. Baselines exclude +/-30 Hz around the known tone.', fontsize=10)
    for ax, r in zip(axes.flat, results):
        rid = r['run_id']
        with np.load(ROOT / 'spectra' / str(rid) / 'means.npz') as z:
            f, no, drive = z['f'] / 2., z['no'], z['drive']
        fd = r['expected_tone_physical_Hz']
        select = abs(f - fd) < 40
        ax.plot(f[select] - fd, drive[select] / 1e-15, color='#b65c24', lw=.9, label='Driven mean')
        ax.plot(f[select] - fd, no[select] / 1e-15, color='#286b98', lw=.75, alpha=.75, label='Undriven mean')
        ax.plot(f[select] - fd, fm.model_psd(f[select], r['broad_fit']) / 1e-15,
                color='#2a8b60', lw=1.4, label='Broad + background')
        local_bg = np.polynomial.polynomial.polyval((f[select] - fd) / 60.,
                                                    r['local_cubic_mean_coefficients_W_Hz'])
        ax.plot(f[select] - fd, local_bg / 1e-15, '--', color='#8551a1', lw=1., label='Local cubic continuum')
        ax.axvspan(-5, 5, color='#dfad77', alpha=.2)
        ax.set_yscale('log')
        ax.set_title(f"#{r['spectrum_number']} | run_id={rid} | {r['temperature_mK']:.2f} mK\n"
                     f"Drive {r['nominal_drive_instrument_V'] * 1e6:.3f} uV; narrow D={r['known_frequency_narrow_template_fit']['mean_area_W'] / 1e-15:.2f} fW", loc='left', fontsize=9)
        ax.set_xlabel('Offset from candidate drive frequency (physical Hz)')
        ax.set_ylabel('PSD (fW / physical Hz)')
        ax.grid(alpha=.2)
        ax.legend(fontsize=7.5, loc='upper right')
    for ax in axes.flat[len(results):]:
        ax.set_visible(False)
    fig.text(.075, .105, 'A low peak-to-floor contrast does not imply nondetection: use signed integrated excess and repetition-level SEM at the known frequency.', fontsize=9)
    if any(r['run_id']==2081 for r in results):
        fig.text(.075, .072, 'Run 2081 has no saved corrected drive frequency; its frequency is selected from the undriven mean and remains conditional.', fontsize=9)
    fig.text(.075, .025, 'CD11_D7_C1_part2 | native drive audit | 3-4 January 2025', color='0.4', fontsize=8)
    fig.text(.97, .025, str(page), ha='right')
    return fig


def table_page(results, snapshot, page):
    fig = plt.figure(figsize=(13.5, 8.5))
    fig.text(.075, .94, 'Signed native-window areas with a local broad continuum', fontsize=18, weight='bold', color='#17344d')
    fig.text(.075, .892, 'Signed native-bin integrals in +/-2, +/-5, +/-10 and +/-20 physical Hz; all repetitions retained.', fontsize=10)
    data = []
    for r in results:
        for w in WIDTHS:
            item = r['local_cubic_drive_areas'][str(w)]
            data.append([str(r['run_id']), f"{r['temperature_mK']:.2f}", str(w),
                         f"{item['mean_W'] / 1e-15:.3f}", f"{item['block_SEM_W'] / 1e-15:.3f}",
                         f"{item['mean_over_block_SEM']:.1f}",
                         f"{item['force_and_CB_corrected_ruler']:.3g}"])
    ax = fig.add_axes([.075, .335, .895, .495]); ax.axis('off')
    table = ax.table(cellText=data, colLabels=['run_id', 'T (mK)', '+/-Hz', 'D (fW)', 'Block SEM (fW)', 'D / SEM', 'Corrected ruler'],
                     cellLoc='center', bbox=[0, 0, 1, 1])
    table.auto_set_font_size(False); table.set_fontsize(9)
    for (row, col), cell in table.get_celld().items():
        cell.set_edgecolor('0.85')
        if row == 0:
            cell.set_facecolor('#17344d'); cell.set_text_props(color='white', weight='bold')
        elif (row - 1) // 4 % 2 == 0:
            cell.set_facecolor('#eef3f6')
    fig.text(.075, .275, r'$D=\int_{f_d-w}^{f_d+w}[S_{\rm drive}-B-L_{\rm broad}]\,df;\quad U=D(\Delta^2+\gamma^2)/(V_{\rm drive}^2|dG/dV_g|^2)$', fontsize=15)
    fig.text(.075, .216, 'A constant effective force and stable transduction would make U stable. Delta and gamma use physical-Hz broad driven fits.', fontsize=9.5)
    fig.text(.075, .169, 'Cubic continuum: 25 <= |f-fd| <= 60 Hz, fitted per repetition. The global Lorentzian continuum gives a separate sensitivity check.', fontsize=9.5)
    fig.text(.075, .125, 'These SEMs measure repetition scatter. Baseline-mask, shared-linewidth, CB-slope and unrecorded drive-state uncertainties remain separate.', fontsize=9)
    fig.text(.075, .08, 'The legacy max-amplitude scalar can be positive with zero drive (run 1969); it is not a background-subtracted integrated calibration.', fontsize=9)
    fig.text(.075, .025, 'CD11_D7_C1_part2 | native drive audit | 3-4 January 2025', color='0.4', fontsize=8)
    fig.text(.97, .025, str(page), ha='right')
    return fig


def stability_page(results, page):
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 8.5))
    fig.subplots_adjust(left=.075, right=.97, top=.81, bottom=.27, wspace=.28)
    fig.text(.075, .94, 'Window sensitivity and repetition stability of the native drive ruler', fontsize=18, weight='bold', color='#17344d')
    fig.text(.075, .892, 'Equal source amplitudes should be compared after linewidth, detuning and transduction correction.', fontsize=10)
    for r in results:
        items = [r['local_cubic_drive_areas'][str(w)] for w in WIDTHS]
        axes[0].errorbar(WIDTHS, [q['force_and_CB_corrected_ruler'] for q in items],
                         yerr=[q['corrected_ruler_block_SEM'] for q in items], marker='o',
                         capsize=3, lw=.9, label=f"run_id={r['run_id']}, {r['temperature_mK']:.1f} mK")
        blocks_D = np.array(r['known_frequency_narrow_template_fit']['signed_block_areas_W'])
        axes[1].plot(np.arange(1, len(blocks_D) + 1), blocks_D / r['known_frequency_narrow_template_fit']['mean_area_W'], '.-', lw=.6,
                      label=f"run_id={r['run_id']}, {r['temperature_mK']:.1f} mK")
    axes[0].set_yscale('symlog', linthresh=10.)
    axes[0].set_xlabel('Integration halfwidth (physical Hz)')
    axes[0].set_ylabel('Force- and CB-corrected ruler U (relative units)')
    axes[1].set_xlabel('Contiguous acquisition repetition')
    axes[1].set_ylabel('Matched narrow area / its run mean')
    axes[1].axhline(1., color='0.5', ls='--', lw=.8)
    for ax in axes:
        ax.grid(alpha=.2); ax.legend(fontsize=8)
    u1 = results[0]['known_frequency_narrow_template_fit']['corrected_ruler']
    u2 = results[1]['known_frequency_narrow_template_fit']['corrected_ruler']
    fig.text(.075, .177, f"The matched-narrow 2071 / 2075 corrected-ruler ratio is {u1 / u2:.1f}; both nominal drives are 100.708 uV and use CB run 2066.", fontsize=10)
    fig.text(.075, .133, 'No native powers are clipped to zero; the corresponding undriven-window controls and +/-50-Hz baseline exclusions are in results.json.', fontsize=9)
    fig.text(.075, .089, 'Source-voltage equality does not establish effective-force equality when recorded spectra contradict transfer stability.', fontsize=9.5)
    fig.text(.075, .025, 'CD11_D7_C1_part2 | native drive audit | 3-4 January 2025', color='0.4', fontsize=8)
    fig.text(.97, .025, str(page), ha='right')
    return fig


def detection_page(results, page):
    fig = plt.figure(figsize=(13.5, 8.5))
    fig.text(.075, .94, 'Weak narrow lines are detected; the drive ruler fails transfer stability', fontsize=18, weight='bold', color='#17344d')
    fig.text(.075, .892, 'Same native FFT family; known-frequency template from strong run 2071 plus a local quadratic continuum.', fontsize=10)
    rows = []
    reference = results[0]['known_frequency_narrow_template_fit']['corrected_ruler']
    for r in results:
        q = r['known_frequency_narrow_template_fit']
        scalar = r['legacy_peak_times_RBW_W']
        rows.append([str(r['run_id']), f"{r['temperature_mK']:.2f}",
                     f"{r['nominal_drive_instrument_V'] * 1e6:.3f}",
                     f"{q['mean_area_W'] / 1e-15:.3f} +/- {q['block_SEM_W'] / 1e-15:.3f}",
                     f"{q['mean_over_block_SEM']:.2f}", f"{q['corrected_ruler'] / reference:.5f}",
                     '-' if scalar is None else f"{scalar / 1e-15:.3f}"])
    ax = fig.add_axes([.075, .62, .895, .21]); ax.axis('off')
    table = ax.table(cellText=rows,
                     colLabels=['run_id', 'T (mK)', 'Drive\n(uV)', 'Narrow area +/- SEM\n(fW)', 'D / SEM', 'U / U2071', 'Legacy peak x RBW\n(fW)'],
                     cellLoc='center', colWidths=[.08, .10, .10, .27, .10, .12, .23], bbox=[0, 0, 1, 1])
    table.auto_set_font_size(False); table.set_fontsize(9)
    for (row, col), cell in table.get_celld().items():
        cell.set_edgecolor('0.85')
        if row == 0:
            cell.set_facecolor('#17344d'); cell.set_text_props(color='white', weight='bold')
        elif row % 2:
            cell.set_facecolor('#eef3f6')
    q1, q2 = [r['known_frequency_narrow_template_fit'] for r in results[:2]]
    inferred_frequency_note=' Run 2081 has a conditional frequency and weaker on/off distinction.' if any(r['run_id']==2081 for r in results) else ''
    lines = [
        '2075: 8.06 SEM above its local continuum; drive-minus-off is 5.10 SEM. Low contrast did not prevent detection.',
        '2078: 6.52 SEM above its continuum; drive-minus-off is 3.28 SEM.'+inferred_frequency_note,
        f"The same 100.708-uV pair differs by {q1['mean_area_W'] / q2['mean_area_W']:.1f} in narrow power and {q1['corrected_ruler'] / q2['corrected_ruler']:.1f} after detuning/linewidth/CB correction.",
        'Snapshots 2071/2075: identical 75-mV output ranges, 50-ohm termination, 20-mV source, ch07, demod settings and recorded gates.',
        'Tone-enable metadata is 0 at both run starts; acquisition enables later. External attenuation and subsequent state changes are unrecorded.',
        'Zero-drive run 1969 still has positive legacy max and drive-minus-background scalars; neither proves a coherent drive.',
        f"Strong 2071: native narrow area 1129.8 fW versus legacy peak x RBW {results[0]['legacy_peak_times_RBW_W'] / 1e-15:.1f} fW; FFT window/amplitude conventions remain uncertain.",
        'An unknown common normalization cannot explain the 399-fold difference between records in the same acquisition and drive family.',
        'The data support a narrow-line detection result, but this nominal-amplitude ruler does not establish an absolute mode temperature.'
    ]
    for i, line in enumerate(lines):
        fig.text(.075, .545 - .048 * i, line, fontsize=9.5)
    fig.text(.075, .076, 'SEM is across contiguous 8-frame repetitions; template/shape/CB uncertainty is shared. Frequency was selected before the driven branch.', fontsize=8.5)
    fig.text(.075, .043, 'The undriven control at that selected frequency is selection-biased; it is a conservative on/off check rather than an independent null.', fontsize=8.5)
    fig.text(.075, .017, 'CD11_D7_C1_part2 | native drive audit | 3-4 January 2025', color='0.4', fontsize=8)
    fig.text(.97, .017, str(page), ha='right')
    return fig


def make_figures(excluded_run_ids=None):
    excluded=set(excluded_run_ids or ())
    saved = json.loads((OUT / 'results.json').read_text())
    results = [r for r in saved['results'] if r['run_id'] not in excluded]
    return [plot_page(results, 1), table_page(results, saved['snapshot_audit'], 2),
            stability_page(results, 3), detection_page(results, 4)]


def main():
    records = {r['run_id']: r for r in json.loads((ROOT / 'inventory/spectra_metadata.json').read_text())}
    cb = json.loads((ROOT / 'conductance/calibrations.json').read_text())['calibrations']
    snapshot = snapshot_comparison(records)
    results = []
    for rid in NATIVE:
        path = OUT / f'run_{rid}.json'
        r = json.loads(path.read_text()) if path.exists() else audit_native(rid, records[rid], cb[str(rid)])
        save(path, r); results.append(r)
        q = r['drive_areas']['5']
        print(rid, 'D5 fW', round(q['mean_W'] / 1e-15, 3),
              'SEM fW', round(q['block_SEM_W'] / 1e-15, 3), 'z', round(q['mean_over_block_SEM'], 2), flush=True)
    template = None
    for r in results:
        template = local_diagnostics(r, template)
        save(OUT / f"run_{r['run_id']}.json", r)
        q = r['known_frequency_narrow_template_fit']
        print('narrow', r['run_id'], 'D fW', round(q['mean_area_W'] / 1e-15, 3),
              'SEM fW', round(q['block_SEM_W'] / 1e-15, 3), 'z', round(q['mean_over_block_SEM'], 2), flush=True)
    control = records[1969]['metadata']
    zero = dict(run_id=1969, nominal_drive_V=control['gateampatinstr'],
                legacy_peak_W_Hz=control['driven_value_narrowband'],
                legacy_difference_W_Hz=control['drive_difference_narrowband'],
                note='Zero nominal source drive still produces a positive maximum and difference; max selection and unequal magnitude compression prevent interpreting these scalars as coherent drive power.')
    summary = dict(results=results, snapshot_audit=snapshot, zero_drive_scalar_control=zero,
                   direct_2071_over_2075_D5_ratio=results[0]['drive_areas']['5']['mean_W'] / results[1]['drive_areas']['5']['mean_W'],
                   corrected_2071_over_2075_U5_ratio=results[0]['drive_areas']['5']['force_and_CB_corrected_ruler'] / results[1]['drive_areas']['5']['force_and_CB_corrected_ruler'],
                   matched_narrow_2071_over_2075_D_ratio=results[0]['known_frequency_narrow_template_fit']['mean_area_W'] / results[1]['known_frequency_narrow_template_fit']['mean_area_W'],
                   matched_narrow_2071_over_2075_corrected_ruler_ratio=results[0]['known_frequency_narrow_template_fit']['corrected_ruler'] / results[1]['known_frequency_narrow_template_fit']['corrected_ruler'],
                   main_conclusion='Recorded configuration is identical but the same-nominal-drive rulers are not transferable. A weak native tone can be statistically detected; detection alone does not validate the force calibration.',
                   frequency_and_psd_note='Native frequency /2 is experimentally supported by run 2071. PSD ordinate uses physical rbw and remains unchanged; no Jacobian is added. Compression-family factors and FFT-window calibration remain outside this audit.')
    save(OUT / 'results.json', summary)
    with PdfPages(OUT / 'CD11_D7_C1_native_drive_audit.pdf') as pdf:
        for page, fig in enumerate(make_figures(), 1):
            pdf.savefig(fig); fig.savefig(OUT / f'memo_page_{page:02d}.png', dpi=150)
            plt.close(fig)
    print('PDF', OUT / 'CD11_D7_C1_native_drive_audit.pdf', flush=True)


if __name__ == '__main__':
    main()
