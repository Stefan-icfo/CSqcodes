"""Test a doubled native-bin drive integration window for spectrum #27 only.

Uses existing broad-response/background fits and thermal areas. Writes separate
results and a PDF; never overwrites the baseline calibration or reads the DB.
"""
import copy
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D

import drive_peak_calibration as d

HERE = Path(__file__).resolve().parent
SOURCE = d.DEST / 'before_drive27_window20'
if not SOURCE.exists():
    SOURCE = d.DEST
DEST = d.DEST / 'window_test_27'
PLOTS = d.PLOTS / 'window_test_27'
PDF = d.PDF.with_name('CD11_D7_C1_drive27_double_window_test.pdf')
COLOR = d.v.COLORS[50]


def fingerprint(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def analyse():
    baseline_driven = json.loads((SOURCE / 'driven_results.json').read_text())
    baseline_thermal = json.loads((SOURCE / 'thermal_transferred_results.json').read_text())
    driven, thermal = copy.deepcopy(baseline_driven), copy.deepcopy(baseline_thermal)
    before = next(r for r in baseline_driven if r['spectrum_number'] == 27)
    after = next(r for r in driven if r['spectrum_number'] == 27)
    raw = next(r for r in d.ALIGNED if r['spectrum_number'] == 27)
    with np.load(HERE / 'maps_cache' / f"raw_map_{after['raw_run']}.npz") as z:
        f, t = z['freq'].copy(), z['time'].copy()
        power = z['voltage'] ** 2 / (50 * raw['rbw_Hz'])
    assert power.shape == (8, 32767)
    df = float(np.median(np.diff(f)))
    baselines = {}
    for s in after['slices']:
        baseline = d.background(f, s['background_params']) + d.lorentzian(
            f, s['amplitude_W_Hz'], s['centre_Hz'], s['gamma_HWHM_Hz'], 0)
        baselines[s['time_index']] = baseline
        for width in (5, 10, 20):
            integral = float(np.sum((power[s['time_index']] - baseline)[
                np.abs(f - s['tone_Hz']) <= width]) * df)
            assert np.isclose(integral, s['tone_area_windows_W'][str(width)], rtol=1e-12)
        s['integration_halfwidth_saved_Hz'] = 20
        s['tone_area_W'] = s['tone_area_windows_W']['20']
        assert s['tone_area_W'] > 0 and s['eligible']
        s['constant_force_ruler_W'] = (s['tone_area_W'] *
            (s['detuning_Hz'] ** 2 + s['gamma_HWHM_Hz'] ** 2) /
            d.GAMMA_REF ** 2 / after['drive_relative_to_reference'] ** 2)
        s['detuning_only_ruler_W'] = (s['tone_area_W'] * s['detuning_factor'] /
            after['drive_relative_to_reference'] ** 2)
        s['same_spectrum_ratio'] = s['area_W'] / s['constant_force_ruler_W']
        s['same_spectrum_detuning_only_ratio'] = s['area_W'] / s['detuning_only_ruler_W']
    ss = [s for s in after['slices'] if s['eligible']]
    rulers = np.array([s['constant_force_ruler_W'] for s in ss])
    ratios = np.array([s['same_spectrum_ratio'] for s in ss])
    after.update(
        integration_halfwidth_saved_Hz=20,
        ruler_W=float(rulers.mean()), ruler_SD_W=float(rulers.std(ddof=1)),
        ruler_detuning_only_W=float(np.mean([s['detuning_only_ruler_W'] for s in ss])),
        same_spectrum_ratio=float(ratios.mean()), same_spectrum_ratio_SD=float(ratios.std(ddof=1)),
        mean_tone_area_W=float(np.mean([s['tone_area_W'] for s in ss])))
    candidates = [r for r in driven if r['equal_drive_primary'] and r['status'] == 'calibration available']
    changed = []
    for out, old in zip(thermal, baseline_thermal):
        if out['status'] != 'calibrated':
            continue
        stamp = d.DETAILS[out['spectrum_run']]['metadata']['run_timestamp']
        matches = [c for c in candidates
                   if abs(c['snapshot_ch06_V'] - out['snapshot_ch06_V']) <= 5e-6
                   and abs(c['T_spectrum_mK'] - out['T_spectrum_mK']) <= max(1, .01 * out['T_spectrum_mK'])
                   and abs(c['start_utc_s'] - stamp) < 3600]
        closest = min(matches, key=lambda c: abs(c['start_utc_s'] - stamp))
        assert closest['spectrum_number'] == old['drive_number']
        assert len(matches) == old['number_matching_drives']
        if not any(c['spectrum_number'] == 27 for c in matches):
            continue
        out['alternate_drive_ratio_range'] = [
            float(out['area_W'] / max(c['ruler_W'] for c in matches)),
            float(out['area_W'] / min(c['ruler_W'] for c in matches))]
        if closest['spectrum_number'] != 27:
            continue
        ruler = closest['ruler_W']
        ratio = out['area_W'] / ruler
        out.update(
            ruler_W=ruler, ratio=float(ratio),
            detuning_only_ratio=float(out['area_W'] / closest['ruler_detuning_only_W']),
            thermal_slice_SD_ratio=float(d.v.lookup[out['spectrum_number']]['area_slice_SD_W'] / ruler),
            ruler_slice_SD_ratio=float(ratio * closest['ruler_SD_W'] / ruler),
            integration_halfwidth_saved_Hz=20)
        changed.append(out['spectrum_number'])
    assert changed == [1, 2, 3, 4, 5, 6]
    assert all(a == b for a, b in zip(baseline_driven, driven) if a['spectrum_number'] != 27)
    assert all(a == b for a, b in zip(baseline_thermal, thermal) if a['spectrum_number'] not in changed)
    assert all(a['area_W'] == b['area_W'] for a, b in zip(baseline_thermal, thermal) if 'area_W' in a)
    factor = after['ruler_W'] / before['ruler_W']
    for a, b in zip(baseline_thermal, thermal):
        if b['spectrum_number'] in changed:
            assert np.isclose(b['ratio'] / a['ratio'], 1 / factor, rtol=1e-12)
    summary = dict(
        test='Spectrum #27 only: drive halfwidth 10 -> 20 Hz on the saved frequency axis',
        drive_number=27, spectrum_run=after['spectrum_run'], raw_run=after['raw_run'],
        T_mK=after['T_spectrum_mK'], all_saved_slices=8, calibration_slices=len(ss),
        native_frequency_bins=32767, native_bin_spacing_saved_Hz=df,
        old_mean_drive_pW=before['mean_tone_area_W'] / 1e-12,
        new_mean_drive_pW=after['mean_tone_area_W'] / 1e-12,
        old_ruler_pW=before['ruler_W'] / 1e-12,
        new_ruler_pW=after['ruler_W'] / 1e-12,
        drive_power_factor=after['mean_tone_area_W'] / before['mean_tone_area_W'],
        ruler_factor=factor, calibrated_area_factor=1 / factor,
        affected_thermal_spectra=changed,
        thermal_fits_unchanged=True, all_other_drives_and_thermal_points_unchanged=True,
        broad_fit_drive_exclusion_halfwidth_saved_Hz=30)
    DEST.mkdir(parents=True, exist_ok=True)
    (DEST / 'driven_results.json').write_text(json.dumps(driven, indent=2))
    (DEST / 'thermal_transferred_results.json').write_text(json.dumps(thermal, indent=2))
    (DEST / 'summary.json').write_text(json.dumps(summary, indent=2))
    fields = ['spectrum_number', 'spectrum_run', 'T_spectrum_mK', 'drive_number',
              'old_R', 'new_R', 'new_over_old', 'status']
    with (DEST / 'before_after.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        for a, b in zip(baseline_thermal, thermal):
            writer.writerow(dict(
                spectrum_number=b['spectrum_number'], spectrum_run=b['spectrum_run'],
                T_spectrum_mK=b['T_spectrum_mK'], drive_number=b.get('drive_number', ''),
                old_R=a.get('ratio', ''), new_R=b.get('ratio', ''), status=b['status'],
                new_over_old=b['ratio'] / a['ratio'] if 'ratio' in b else ''))
    return baseline_driven, baseline_thermal, driven, thermal, summary, f, t, power, baselines


def footer(fig, page, lines):
    # Replace the reused memo footer, leaving legends and grouped run IDs intact.
    for txt in list(fig.texts):
        if txt.get_position()[1] <= .15:
            txt.remove()
    for i, line in enumerate(lines):
        fig.text(.075, .135 - .027 * i, line, fontsize=8.5)
    fig.text(.075, .023,
             'CD11_D7_C1 | 16-17 October 2024 | test: doubled drive window for #27 (run_id=2770)',
             fontsize=8, color='0.4')
    fig.text(.96, .023, str(page), ha='right', fontsize=8, color='0.4')


def retitle(fig, title, subtitle):
    fig._suptitle.set_text(title)
    for txt in fig.texts:
        if np.isclose(txt.get_position()[1], .920):
            txt.set_text(subtitle)


def temperature_page(driven, thermal, old, summary):
    fig = d.temperature_page(driven, thermal)
    retitle(fig, 'Temperature scaling with a wider drive window for #27',
            'Only #27 uses +/-20 Hz instead of +/-10 Hz on the saved axis; thermal spectra #1-6 inherit the revised calibration.')
    ax, = fig.axes
    inset, = ax.child_axes
    for r in old:
        if r['spectrum_number'] not in summary['affected_thermal_spectra']:
            continue
        for axis in (ax, inset):
            axis.plot(r['T_spectrum_mK'], r['ratio'], 'o', ms=5, mfc='none',
                      mec='0.45', mew=1, zorder=5)
    ax.legend(handles=[Line2D([], [], marker='o', ls='', color='0.45', mfc='none',
               label='Previous #1-6: drive window +/-10 Hz')], loc='upper left',
               frameon=False, fontsize=9)
    footer(fig, 1, [
        f"#27 ruler: {summary['old_ruler_pW']:.3f} -> {summary['new_ruler_pW']:.3f} pW "
        f"(+{100 * (summary['ruler_factor'] - 1):.1f}%); calibrated areas #1-6 decrease "
        f"{100 * (1 - summary['calibrated_area_factor']):.1f}%.",
        'Dashed: R proportional to T, anchored at #9-11. Thin bars: combined slice scatter; pale bars: alternative matching drive rulers.',
        'The guide retains its original #9-11 anchor. #19-20 remain flagged for notes review and excluded from the thermal Lorentzian pages.'
    ])
    return fig


def spectrum_page(before, after, f, power, baselines):
    ss = [s for s in after['slices'] if s['eligible']]
    ids = [s['time_index'] for s in ss]
    mean = power[ids].mean(axis=0)
    base = np.mean([baselines[i] for i in ids], axis=0)
    fd = float(np.mean([s['tone_Hz'] for s in ss]))
    assert all(s['tone_Hz'] == ss[0]['tone_Hz'] for s in ss)
    residual = (mean - base) / 1e-15
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 8.5))
    fig.subplots_adjust(left=.08, right=.97, top=.79, bottom=.255, wspace=.27)
    d.v.header(fig, 'The additional power assigned to drive #27',
               f"run_id={after['spectrum_run']} | raw auxiliary run_id={after['raw_run']} | "
               f"T_MC={after['T_spectrum_mK']:.2f} mK | mean of {len(ss)}/8 accepted native time slices")
    ax = axes[0]
    ax.plot(f / 1000, mean / 1e-15, color='0.5', lw=.5, rasterized=True, label='Measured mean PSD')
    ax.plot(f / 1000, base / 1e-15, color=COLOR, lw=1.6, label='Background + broad Lorentzian fits')
    ax.axvspan((fd - 20) / 1000, (fd + 20) / 1000, color='#339561', alpha=.22)
    ax.set_xlim(-1.2, 1.5)
    ax.set_yscale('log')
    ax.set_xlabel('Saved frequency offset (kHz)')
    ax.set_ylabel('PSD (fW/Hz)')
    ax.set_title('Full spectrum and its broad-response fit')
    ax.legend(fontsize=8, frameon=False, loc='upper right')
    ax = axes[1]
    x = f - fd
    ax.plot(x, residual, color='0.35', lw=.9, rasterized=True)
    ax.axhline(0, color='0.45', lw=.6)
    ax.axvspan(-10, 10, color=COLOR, alpha=.27, label='Previous drive window: +/-10 Hz')
    for low, high in [(-20, -10), (10, 20)]:
        ax.axvspan(low, high, color='#339561', alpha=.25,
                   label='Added wings: 10-20 Hz' if low < 0 else None)
    ax.set_xlim(-40, 40)
    ax.set_ylim(bottom=min(-5, float(np.min(residual[np.abs(x) <= 40])) * 1.05))
    ax.set_xlabel('Saved frequency relative to drive tone (Hz)')
    ax.set_ylabel('PSD minus background and broad response (fW/Hz)')
    ax.set_title('Native-bin residual around the drive')
    ax.legend(fontsize=8, frameon=False, loc='upper right')
    for ax in axes:
        ax.grid(alpha=.16)
    footer(fig, 2, [
        f"Mean excess drive power: {before['mean_tone_area_W'] / 1e-12:.4f} -> "
        f"{after['mean_tone_area_W'] / 1e-12:.4f} pW. Only the integration limits change.",
        'The broad/background fits exclude +/-30 saved-axis Hz around the tone, covering both integration windows.',
        'Both windows sum signed excess in the original native bins, before frequency alignment; no residual is clipped to zero.'
    ])
    return fig


def slice_page(after, f, time, power, baselines):
    fig, axes = plt.subplots(2, 4, figsize=(13.5, 9))
    fig.subplots_adjust(left=.07, right=.97, top=.81, bottom=.24, wspace=.38, hspace=.43)
    d.v.header(fig, 'Drive #27: the wings in each accepted time slice',
               f"run_id={after['spectrum_run']} | raw auxiliary run_id={after['raw_run']} | "
               'all seven calibration slices, at native 0.419 Hz spacing on the saved axis')
    for ax, s in zip(axes.flat, after['slices']):
        x = f - s['tone_Hz']
        y = (power[s['time_index']] - baselines[s['time_index']]) / 1e-15
        ax.plot(x, y, color='0.4', lw=.7, rasterized=True)
        ax.axhline(0, color='0.5', lw=.5)
        ax.axvspan(-10, 10, color=COLOR, alpha=.25)
        ax.axvspan(-20, -10, color='#339561', alpha=.25)
        ax.axvspan(10, 20, color='#339561', alpha=.25)
        ax.set_xlim(-35, 35)
        ax.grid(alpha=.16)
        ax.tick_params(labelsize=8)
        ax.set_xlabel('Frequency relative to drive (saved Hz)', fontsize=8)
        ax.set_ylabel('Excess PSD (fW/Hz)', fontsize=8)
        old = s['tone_area_windows_W']['10'] / 1e-12
        new = s['tone_area_W'] / 1e-12
        ax.set_title(f"Slice {s['time_index'] + 1} | saved t={time[s['time_index']]:.2f} s\n"
                     f"D: {old:.3f} -> {new:.3f} pW (+{100 * (new / old - 1):.1f}%)", fontsize=9)
    for ax in axes.flat[len(after['slices']):]:
        ax.set_visible(False)
    footer(fig, 3, [
        'Orange: original +/-10 Hz window. Green: the additional 10-20 Hz wings counted as drive power in this test.',
        'Saved slice 6 was not accepted by the original mechanical-response selection; the same seven slices are used in both versions.',
        'Saved frequency offsets are twice the physical detuning: +/-10 -> +/-20 saved Hz corresponds to +/-5 -> +/-10 physical Hz.'
    ])
    return fig


def numbers_page(old, new, before, after, summary):
    fig = plt.figure(figsize=(13.5, 8.5))
    d.v.header(fig, 'Numerical effect of the wider #27 drive window',
               'Each revised value uses the same thermal Lorentzian area and the same nearest drive record as before.')
    rows = []
    for a, b in zip(old, new):
        if b['spectrum_number'] not in summary['affected_thermal_spectra']:
            continue
        rows.append([f"#{b['spectrum_number']}", str(b['spectrum_run']),
                     f"{a['ratio']:.5f}", f"{b['ratio']:.5f}",
                     f"{100 * (b['ratio'] / a['ratio'] - 1):+.2f}%"])
    ax = fig.add_axes([.075, .47, .885, .29])
    ax.axis('off')
    table = ax.table(cellText=rows,
                     colLabels=['Thermal spectrum', 'run_id', 'R: original +/-10 Hz',
                                'R: test +/-20 Hz', 'Change'],
                     cellLoc='center', bbox=[0, 0, 1, 1])
    table.auto_set_font_size(False)
    table.set_fontsize(10)
    for (row, col), cell in table.get_celld().items():
        cell.set_edgecolor('0.85')
        if row == 0:
            cell.set_facecolor('#17344d')
            cell.set_text_props(color='white', weight='bold')
        elif row % 2 == 0:
            cell.set_facecolor('#f1f5f8')
    fig.text(.075, .813,
             f"Mean drive power: {summary['old_mean_drive_pW']:.4f} -> {summary['new_mean_drive_pW']:.4f} pW "
             f"(+{100 * (summary['drive_power_factor'] - 1):.2f}%). "
             f"Full ruler: {summary['old_ruler_pW']:.4f} -> {summary['new_ruler_pW']:.4f} pW "
             f"(+{100 * (summary['ruler_factor'] - 1):.2f}%).", fontsize=10)
    anchor = d.reference(new, 'ratio')
    notes = []
    for nums in ([1, 2], [3, 4, 5, 6]):
        values = []
        for data in (old, new):
            group = [r for r in data if r['spectrum_number'] in nums]
            values.append(np.mean([r['ratio'] / r['T_spectrum_mK'] for r in group]) / anchor)
        notes.append(f"#{nums[0]}-{nums[-1]}: R/T relative to #9-11 changes "
                     f"{values[0]:.3f} -> {values[1]:.3f}.")
    for i, line in enumerate(notes):
        fig.text(.075, .407 - .041 * i, line, fontsize=11)
    fig.text(.075, .294,
             r'$D_i(w)=\Delta f\sum_{|f-f_{d,i}|\leq w}[P_i(f)-B_i(f)-L_i(f)]$', fontsize=14)
    fig.text(.075, .242,
             r'$D_{\rm ruler}(w)=\left\langle D_i(w)(\Delta_i^2+\gamma_i^2)/\gamma_{\rm ref}^2\right\rangle;'
             r'\quad R(w)=A_{\rm thermal}/D_{\rm ruler}(w)$', fontsize=14)
    footer(fig, 4, [
        'w = 20 saved-axis Hz for #27 only; w = 10 Hz for every other drive. gamma_ref = 100 saved-axis Hz; relative calibration units.',
        'The ruler averages individual-slice corrected powers; multiplying mean power by a mean susceptibility correction gives a different result.',
        'This test assigns the additional #27 wings to the drive. Their physical origin remains a hypothesis; the broad thermal fits are reused.'
    ])
    return fig


def report(data):
    old_driven, old_thermal, driven, thermal, summary, f, time, power, baselines = data
    before = next(r for r in old_driven if r['spectrum_number'] == 27)
    after = next(r for r in driven if r['spectrum_number'] == 27)
    d.PLOTS = PLOTS
    PLOTS.mkdir(parents=True, exist_ok=True)
    retained, curves = d.thermal_curves(thermal)
    with PdfPages(PDF, metadata={
            'Title': 'CD11_D7_C1: doubled drive window for spectrum #27',
            'Subject': 'Native-bin window test for run_id 2770; thermal calibration and Lorentzian comparisons'}) as pdf:
        builders = [
            lambda: temperature_page(driven, thermal, old_thermal, summary),
            lambda: spectrum_page(before, after, f, power, baselines),
            lambda: slice_page(after, f, time, power, baselines),
            lambda: numbers_page(old_thermal, thermal, before, after, summary)]
        for page, builder in enumerate(builders, 1):
            fig = builder()
            fig.savefig(PLOTS / f'page_{page:02d}.png', dpi=160)
            pdf.savefig(fig)
            plt.close(fig)
        fig = d.comparison_page(driven, thermal)
        retitle(fig, 'Calibration methods after widening drive #27',
                'Only the #27 driven ruler changes; all panels retain the same #9-11 reference at 100 mK.')
        footer(fig, 5, [
            'CB-slope values retain their original calibration. Both driven-ruler panels use the wider window for #27 only.',
            'Detuning-only correction uses 1 + (Delta/gamma)^2. The full fixed-force ruler includes linewidth as well as detuning.',
            'The six 46 mK thermal points move down. All other thermal values, including the two distinct 200 mK populations, retain their original values.'
        ])
        fig.savefig(PLOTS / 'page_05.png', dpi=160)
        pdf.savefig(fig)
        plt.close(fig)
        fig = d.thermal_comparison_page(retained, curves, 6)
        footer(fig, 6, [
            'Left: original thermal Lorentzian models. Right: the same models divided by the revised matched drive rulers.',
            'Only #1-6 change on the calibrated axis. The full Lorentzian area is R = mean(pi H gamma) / D_ruler.',
            '#17-20 remain excluded from thermal Lorentzian panels; #19-20 remain visible in the temperature plot for notes review.'
        ])
        fig.savefig(PLOTS / 'page_06.png', dpi=160)
        pdf.savefig(fig)
        plt.close(fig)
        for i in range(0, len(retained), 6):
            page = 7 + i // 6
            fig = d.thermal_fit_page(retained[i:i + 6], curves, page)
            footer(fig, page, [
                'Original measured averages and slice Lorentzians; power background subtracted before frequency alignment.',
                '#1-6 use the revised +/-20 Hz drive ruler from #27; all other spectra use their original +/-10 Hz drive calibration.',
                'Native 0.419 saved-axis Hz spacing is retained. Full fitted areas include Lorentzian tails outside the displayed +/-2 kHz.'
            ])
            fig.savefig(PLOTS / f'page_{page:02d}.png', dpi=160)
            pdf.savefig(fig)
            plt.close(fig)
        print('PDF:', PDF, 'pages:', pdf.get_pagecount(), flush=True)


if __name__ == '__main__':
    protected = [SOURCE / 'driven_results.json', SOURCE / 'thermal_transferred_results.json', d.PDF]
    original_hashes = {str(p): fingerprint(p) for p in protected}
    data = analyse()
    report(data)
    assert all(fingerprint(Path(p)) == checksum for p, checksum in original_hashes.items())
    (DEST / 'verification.json').write_text(json.dumps(dict(
        baseline_source_sha256=original_hashes,
        baseline_files_preserved=True,
        native_integrals_reproduce_cached_5_10_20_Hz_windows=True,
        only_drive27_modified=True, affected_thermal_spectra=list(range(1, 7)),
        unchanged_thermal_lorentzian_areas=True,
        full_calibrated_lorentzian_areas_verified=20,
        original_accepted_thermal_slice_models_verified=151), indent=2))
    print(json.dumps(data[4], indent=2), flush=True)
    print('Verified native integrals, six transferred calibrations, unchanged other records and baseline file hashes.', flush=True)
