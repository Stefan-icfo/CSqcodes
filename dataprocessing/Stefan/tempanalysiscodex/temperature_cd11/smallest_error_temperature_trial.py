"""One thermal spectrum per temperature: minimize the plotted absolute bar.

Uses the adopted #27-only 20 Hz window and omits 700 mK as in the current memo.
Keeps the complete cached analysis and previous PDFs intact.
"""
import copy
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

import drive_peak_calibration as d

DEST = d.DEST / 'smallest_error_per_temperature'
PLOTS = d.PLOTS / 'smallest_error_per_temperature'
PDF = d.PDF.with_name('CD11_D7_C1_smallest_error_per_temperature.pdf')


def footer(fig, page, lines):
    for txt in list(fig.texts):
        if txt.get_position()[1] <= .15:
            txt.remove()
    for i, line in enumerate(lines):
        fig.text(.075, .135 - .027 * i, line, fontsize=8.5)
    fig.text(.075, .023,
             'CD11_D7_C1 | 16-17 October 2024 | trial: one spectrum per step, shortest plotted error bar',
             fontsize=8, color='0.4')
    fig.text(.96, .023, str(page), ha='right', fontsize=8, color='0.4')


def analyse():
    rows = json.loads((d.DEST / 'thermal_transferred_results.json').read_text())
    candidates = [copy.deepcopy(r) for r in d.presentation_records(rows)
                  if r['status'] == 'calibrated' and not r['review']]
    assert len(candidates) == 18
    for r in candidates:
        r['plotted_sigma_R'] = float(np.hypot(
            r['thermal_slice_SD_ratio'], r['ruler_slice_SD_ratio']))
        r['relative_sigma_R'] = r['plotted_sigma_R'] / r['ratio']
        assert np.isfinite(r['plotted_sigma_R']) and r['plotted_sigma_R'] > 0
    selected, relative_selected = [], []
    for nominal in sorted(set(r['nominal_mK'] for r in candidates)):
        group = sorted([r for r in candidates if r['nominal_mK'] == nominal],
                       key=lambda r: (r['plotted_sigma_R'], r['spectrum_number']))
        for rank, r in enumerate(group, 1):
            r['absolute_error_rank_in_step'] = rank
            r['selected'] = rank == 1
        selected.append(group[0])
        relative_selected.append(min(group, key=lambda r: (r['relative_sigma_R'], r['spectrum_number'])))
    assert [r['spectrum_number'] for r in selected] == [25, 1, 11, 14, 16]
    assert all(r['plotted_sigma_R'] == min(
        c['plotted_sigma_R'] for c in candidates if c['nominal_mK'] == r['nominal_mK'])
        for r in selected)
    x = np.array([r['T_spectrum_mK'] for r in selected])
    y = np.array([r['ratio'] for r in selected])
    e = np.array([r['plotted_sigma_R'] for r in selected])
    weights = 1 / e ** 2
    origin = float(np.sum(weights * x * y) / np.sum(weights * x ** 2))
    matrix = np.column_stack([x, np.ones_like(x)])
    slope, intercept = np.linalg.lstsq(matrix / e[:, None], y / e, rcond=None)[0]
    assert abs(np.sum(weights * x * (y - origin * x))) < 1e-7
    assert np.max(abs(matrix.T @ (weights * (y - matrix @ [slope, intercept])))) < 1e-7
    affine_residual = (y - slope * x - intercept) / e
    origin_residual = (y - origin * x) / e
    summary = dict(
        criterion='Smallest absolute plotted sigma_R in each nominal temperature step',
        sigma_formula='sqrt(thermal_slice_SD_ratio^2 + ruler_slice_SD_ratio^2)',
        selected_spectrum_numbers=[r['spectrum_number'] for r in selected],
        selected_run_ids=[r['spectrum_run'] for r in selected],
        smallest_relative_error_spectrum_numbers=[r['spectrum_number'] for r in relative_selected],
        temperature_mK=x.tolist(), calibrated_area_R=y.tolist(), plotted_sigma_R=e.tolist(),
        linear_through_origin_slope_R_per_mK=origin,
        affine_slope_R_per_mK=float(slope), affine_intercept_R=float(intercept),
        affine_temperature_axis_intercept_mK=float(-intercept / slope),
        origin_standardized_residuals=origin_residual.tolist(),
        affine_standardized_residuals=affine_residual.tolist(),
        origin_weighted_residual_sum_squares=float(np.sum(origin_residual ** 2)),
        affine_weighted_residual_sum_squares=float(np.sum(affine_residual ** 2)),
        maximum_abs_affine_residual_in_plotted_sigma=float(np.max(abs(affine_residual))),
        weighting_note='Inverse squared plotted scatter; descriptive fits, not confidence tests',
        reference_slope_original_9_11_R_per_mK=d.reference(rows, 'ratio'),
        omitted_temperature_mK=700, wider_drive_window_only_for=27)
    retained, curves = d.thermal_curves(selected)
    assert len(retained) == 5
    assert sum(len(curves[r['spectrum_number']]['slices']) for r in retained) == 38
    DEST.mkdir(parents=True, exist_ok=True)
    (DEST / 'selection_results.json').write_text(json.dumps(dict(
        summary=summary, selected=selected, all_candidates=candidates), indent=2))
    columns = ['nominal_mK', 'T_spectrum_mK', 'spectrum_number', 'spectrum_run',
               'drive_number', 'ratio', 'thermal_slice_SD_ratio', 'ruler_slice_SD_ratio',
               'plotted_sigma_R', 'relative_sigma_R', 'absolute_error_rank_in_step', 'selected']
    with (DEST / 'selection_audit.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, extrasaction='ignore')
        writer.writeheader()
        writer.writerows(sorted(candidates, key=lambda r: (r['nominal_mK'], r['absolute_error_rank_in_step'])))
    return candidates, selected, curves, summary


def selected_points(ax, selected, annotate=True):
    for r in selected:
        ax.errorbar(r['T_spectrum_mK'], r['ratio'], yerr=r['plotted_sigma_R'],
                    fmt='o', color=d.v.COLORS[r['nominal_mK']], ms=6, lw=.9, capsize=3)
        if annotate:
            offset,align = {30:((7,-20),'left'),50:((30,-8),'left'),
                            100:((8,-22),'left'),200:((-8,30),'right'),
                            400:((-8,20),'right')}[r['nominal_mK']]
            ax.annotate(f"#{r['spectrum_number']} | run_id={r['spectrum_run']}",
                        (r['T_spectrum_mK'], r['ratio']), xytext=offset,
                        textcoords='offset points', fontsize=9,ha=align)


def temperature_page(selected, summary):
    fig, ax = plt.subplots(figsize=(13.5, 8.5))
    fig.subplots_adjust(left=.095, right=.96, top=.80, bottom=.25)
    d.v.header(fig, 'One spectrum per temperature: shortest plotted error bar',
               'Selected #25, #1, #11, #14 and #16; original calibrated areas and bars; wider drive window for #27 only.')
    selected_points(ax, selected)
    t = np.linspace(0, 450, 300)
    ax.plot(t, summary['affine_slope_R_per_mK'] * t + summary['affine_intercept_R'],
            color='#17344d', lw=1.6, label='Straight line with fitted intercept: R = aT + b')
    ax.plot(t, summary['linear_through_origin_slope_R_per_mK'] * t,
            '--', color='0.5', lw=1.3, label='Proportional scaling: R = aT')
    ax.axhline(0, color='0.6', lw=.6)
    ax.set_xlim(0, 450)
    ax.set_ylim(-.06, 1.0)
    ax.set_xlabel('Measured MC plate temperature (mK)')
    ax.set_ylabel('Drive-calibrated mechanical area R (relative units)')
    ax.grid(alpha=.18)
    ax.legend(loc='upper left', fontsize=10, frameon=False)
    footer(fig, 1, [
        f"Fitted straight line: R = {summary['affine_slope_R_per_mK']:.7f} T "
        f"{summary['affine_intercept_R']:+.5f}, with T in mK. All five residuals are below "
        f"{summary['maximum_abs_affine_residual_in_plotted_sigma']:.2f} plotted sigma.",
        'The selected series is approximately straight; strict R proportional to T is less consistent because the fitted intercept is negative.',
        'Both lines minimize squared residuals divided by plotted scatter squared. These bars describe slice/calibration scatter, not fit confidence intervals.'
    ])
    return fig


def comparison_page(candidates, selected, summary):
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 8.5))
    fig.subplots_adjust(left=.075, right=.97, top=.80, bottom=.25, wspace=.24)
    d.v.header(fig, 'What selecting the smallest bar changes',
               'Left: all 18 displayed thermal spectra versus the five retained points. Right: area divided by temperature.')
    ax = axes[0]
    for r in candidates:
        if r['selected']:
            continue
        ax.plot(r['T_spectrum_mK'], r['ratio'], 'o', color='0.70', ms=5)
    selected_points(ax, selected, annotate=False)
    for r in selected:
        offset,align = {30:((-6,14),'right'),50:((7,-15),'left'),
                        100:((7,-14),'left'),200:((7,-20),'left'),
                        400:((-7,15),'right')}[r['nominal_mK']]
        ax.annotate('#' + str(r['spectrum_number']), (r['T_spectrum_mK'], r['ratio']),
                    xytext=offset, textcoords='offset points', fontsize=9,ha=align)
    t = np.linspace(0, 450, 300)
    ax.plot(t, summary['affine_slope_R_per_mK'] * t + summary['affine_intercept_R'], color='#17344d', lw=1.4)
    ax.set_title('Discarded spectra (gray) and retained spectra (color)')
    ax.set_ylabel('Drive-calibrated area R (relative units)')
    ax.set_ylim(-.04, 1.43)
    ax = axes[1]
    reference = summary['reference_slope_original_9_11_R_per_mK']
    for r in selected:
        scale = r['T_spectrum_mK'] * reference
        ax.errorbar(r['T_spectrum_mK'], r['ratio'] / scale,
                    yerr=r['plotted_sigma_R'] / scale, fmt='o',
                    color=d.v.COLORS[r['nominal_mK']], ms=6, lw=.9, capsize=3)
        offset = (-18, 9) if r['nominal_mK'] == 30 else (7, -18) if r['nominal_mK'] == 50 else (7, 8)
        ax.annotate('#' + str(r['spectrum_number']), (r['T_spectrum_mK'], r['ratio'] / scale),
                    xytext=offset, textcoords='offset points', fontsize=9)
    ax.axhline(1, ls='--', color='0.45', lw=1.2)
    ax.set_title('Original #9-11 reference retained for comparison')
    ax.set_ylabel('R / T relative to the original #9-11 mean')
    ax.set_ylim(0, 1.55)
    for ax in axes:
        ax.set_xlim(0, 450)
        ax.set_xlabel('Measured MC temperature (mK)')
        ax.grid(alpha=.18)
    footer(fig, 2, [
        'The high 200 mK population #12-13 is dropped by the rule; #14 is retained. The 46 mK step retains #1 rather than #3-6.',
        'Selected R/T relative to the original reference: 0.492, 0.587, 0.868, 1.062 and 1.018 at 30, 46, 100, 200 and 400 mK.',
        'The two coldest selected points remain low. The negative-intercept line is a descriptive fit; no new background correction is applied.'
    ])
    return fig


def audit_page(candidates, selected):
    fig = plt.figure(figsize=(13.5, 9))
    d.v.header(fig, 'Selection audit: all candidates and their plotted bars',
               'KEPT marks the smallest absolute sigma_R in each temperature step; rows are ordered by that criterion.')
    data = []
    for r in sorted(candidates, key=lambda r: (r['nominal_mK'], r['absolute_error_rank_in_step'])):
        data.append([f"{r['T_spectrum_mK']:.2f}", f"#{r['spectrum_number']}", str(r['spectrum_run']),
                     f"#{r['drive_number']}", f"{r['ratio']:.5f}", f"{r['plotted_sigma_R']:.5f}",
                     f"{100 * r['relative_sigma_R']:.1f}%", 'KEPT' if r['selected'] else ''])
    ax = fig.add_axes([.075, .32, .885, .49])
    ax.axis('off')
    table = ax.table(cellText=data,
                     colLabels=['MC T (mK)', 'Spectrum', 'run_id', 'Drive ruler',
                                'R', 'Absolute sigma_R', 'sigma_R / R', 'Selection'],
                     cellLoc='center', bbox=[0, 0, 1, 1])
    table.auto_set_font_size(False)
    table.set_fontsize(9)
    ordered = sorted(candidates, key=lambda r: (r['nominal_mK'], r['absolute_error_rank_in_step']))
    for (row, col), cell in table.get_celld().items():
        cell.set_edgecolor('0.85')
        if row == 0:
            cell.set_facecolor('#17344d')
            cell.set_text_props(color='white', weight='bold')
        elif ordered[row - 1]['selected']:
            cell.set_facecolor('#e2eee6')
            cell.set_text_props(weight='bold')
        elif row % 2 == 0:
            cell.set_facecolor('#f1f5f8')
    fig.text(.075, .259,
             r'$\sigma_R=\sqrt{\sigma_{A,\mathrm{slice}}^2/D_{\mathrm{ruler}}^2+'
             r'R^2\sigma_{D,\mathrm{slice}}^2/D_{\mathrm{ruler}}^2}$', fontsize=14)
    fig.text(.075, .210, 'These are the same vertical bars as the full memo: thermal-slice scatter and matched drive-ruler scatter combined.', fontsize=10)
    footer(fig, 3, [
        'At 100 mK #11 has sigma_R = 0.01418; #7 is close at 0.01462. The original plotted bars determine this ranking.',
        'Minimizing relative sigma_R/R instead would select #5 rather than #1 at 46 mK; the other four choices are unchanged.',
        'Absolute bar size depends on signal size: its calibration term is proportional to R. This selection is not an independent goodness-of-fit test.'
    ])
    return fig


def lorentzian_page(selected, curves):
    fig, ax = plt.subplots(figsize=(13.5, 8.5))
    fig.subplots_adjust(left=.09, right=.96, top=.80, bottom=.25)
    d.v.header(fig, 'The five selected Lorentzian spectra',
               'Original accepted-slice fits, aligned to their fitted centers and divided by their original matched drive rulers.')
    for r in selected:
        curve = curves[r['spectrum_number']]
        scale = r['ruler_W'] * 1e-3
        color = d.v.COLORS[r['nominal_mK']]
        ax.plot(curve['x'] / 1000, curve['mean'] / scale, lw=1.7, color=color,
                label=f"{r['T_spectrum_mK']:.2f} mK | #{r['spectrum_number']} | run_id={r['spectrum_run']}")
    ax.set_xlim(-1.5, 1.5)
    ax.set_ylim(bottom=0)
    ax.set_xlabel('Frequency relative to fitted center (kHz, saved axis)')
    ax.set_ylabel(r'Drive-calibrated PSD ($10^{-3}$ Hz$^{-1}$)')
    ax.grid(alpha=.18)
    ax.legend(frameon=False, fontsize=10, loc='upper right')
    footer(fig, 4, [
        'No peak-height normalization. Each mean is built from the original slice Lorentzians after center alignment.',
        'Their full integrals equal the five selected calibrated areas R; tails outside the visible frequency interval are included in R.',
        '#1 uses the adopted +/-20 saved Hz ruler from drive #27. The other four selected spectra use their original +/-10 Hz drive rulers.'
    ])
    return fig


def report(data):
    candidates, selected, curves, summary = data
    PLOTS.mkdir(parents=True, exist_ok=True)
    output = PDF
    try:
        document = PdfPages(output, metadata={
            'Title': 'CD11_D7_C1: one spectrum per temperature, smallest plotted error',
            'Subject': 'Absolute plotted bar selection; 30-400 mK; drive #27 wider window only'})
    except PermissionError:
        output = PDF.with_name(PDF.stem + '_updated.pdf')
        document = PdfPages(output)
    with document as pdf:
        builders = [lambda: temperature_page(selected, summary),
                    lambda: comparison_page(candidates, selected, summary),
                    lambda: audit_page(candidates, selected),
                    lambda: lorentzian_page(selected, curves)]
        for page, builder in enumerate(builders, 1):
            fig = builder()
            fig.savefig(PLOTS / f'page_{page:02d}.png', dpi=160)
            pdf.savefig(fig)
            plt.close(fig)
        fig = d.thermal_fit_page(selected, curves, 5)
        fig._suptitle.set_text('Measured selected spectra and their Lorentzian fits')
        footer(fig, 5, [
            'Five spectra selected by the shortest plotted absolute bar; measured means and all 38 accepted slice Lorentzians are reused.',
            'The full calibrated fitted area equals R at that temperature. Signed background-subtracted data retain the native frequency spacing.',
            'The selection affects this trial PDF only. Complete cached measurements and the full 30-400 mK memo are preserved.'
        ])
        fig.savefig(PLOTS / 'page_05.png', dpi=160)
        pdf.savefig(fig)
        plt.close(fig)
        print('PDF:', output, 'pages:', pdf.get_pagecount(), flush=True)
    return output


if __name__ == '__main__':
    protected = [d.DEST / n for n in ['driven_results.json', 'thermal_transferred_results.json',
                 'thermal_drive_calibrated_areas.csv', 'temperature_summary.json', 'temperature_summary_no700mK.json']]
    protected.append(d.PDF.with_name(d.PDF.stem + '_drive27_window20_no700mK.pdf'))
    hashes = {str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in protected}
    data = analyse()
    output = report(data)
    assert all(hashlib.sha256(Path(p).read_bytes()).hexdigest() == h for p, h in hashes.items())
    (DEST / 'verification.json').write_text(json.dumps(dict(
        original_files_preserved=True, source_sha256=hashes, pdf=str(output),
        selected_spectrum_numbers=data[3]['selected_spectrum_numbers'],
        selection_rule_verified_for_all_18_candidates=True,
        full_lorentzian_areas_verified=5, original_slice_models_verified=38), indent=2))
    print(json.dumps(data[3], indent=2), flush=True)
