"""Sensitivity trial: omit the later 30 mK measurement from the selected fit.

Reuse the preceding shortest-bar selection, calibrated areas and slice models.
Write a separate report; never recalculate or overwrite the parent analysis.
"""
import hashlib
import json
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

import smallest_error_temperature_trial as parent

d = parent.d
DEST = parent.DEST / 'without_30mK'
PLOTS = parent.PLOTS / 'without_30mK'
PDF = parent.PDF.with_name('CD11_D7_C1_smallest_error_fit_without_30mK.pdf')


def fit(rows):
    t = np.array([r['T_spectrum_mK'] for r in rows])
    r = np.array([r['ratio'] for r in rows])
    sigma = np.array([r['plotted_sigma_R'] for r in rows])
    matrix = np.column_stack([t, np.ones_like(t)])
    a, b = np.linalg.lstsq(matrix / sigma[:, None], r / sigma, rcond=None)[0]
    origin = np.sum(t * r / sigma**2) / np.sum(t**2 / sigma**2)
    assert np.max(np.abs(matrix.T @ ((r - matrix @ [a, b]) / sigma**2))) < 1e-7
    assert abs(np.sum(t * (r - origin * t) / sigma**2)) < 1e-7
    affine_residual = (r - a*t - b) / sigma
    origin_residual = (r - origin*t) / sigma
    return dict(
        number_points=len(rows), spectrum_numbers=[q['spectrum_number'] for q in rows],
        run_ids=[q['spectrum_run'] for q in rows], temperature_mK=t.tolist(),
        calibrated_area_R=r.tolist(), plotted_sigma_R=sigma.tolist(),
        affine_slope_R_per_mK=float(a), affine_intercept_R=float(b),
        affine_temperature_axis_intercept_mK=float(-b/a),
        linear_through_origin_slope_R_per_mK=float(origin),
        affine_standardized_residuals=affine_residual.tolist(),
        origin_standardized_residuals=origin_residual.tolist(),
        affine_weighted_residual_sum_squares=float(np.sum(affine_residual**2)),
        origin_weighted_residual_sum_squares=float(np.sum(origin_residual**2)))


def analyse():
    source = json.loads((parent.DEST / 'selection_results.json').read_text())
    selected = source['selected']
    included = [r for r in selected if r['nominal_mK'] != 30]
    omitted, = [r for r in selected if r['nominal_mK'] == 30]
    assert [r['spectrum_number'] for r in included] == [1, 11, 14, 16]
    assert omitted['spectrum_number'] == 25 and omitted['spectrum_run'] == 2938
    for r in selected:
        assert np.isclose(r['plotted_sigma_R'], np.hypot(
            r['thermal_slice_SD_ratio'], r['ruler_slice_SD_ratio']), rtol=1e-12)
    five = fit(selected)
    for key in ['affine_slope_R_per_mK', 'affine_intercept_R',
                'linear_through_origin_slope_R_per_mK']:
        assert np.isclose(five[key], source['summary'][key], rtol=1e-12)
    four = fit(included)
    assert all(d.DETAILS[r['spectrum_run']]['start_local'].startswith('2024-10-16')
               for r in included)
    assert d.DETAILS[omitted['spectrum_run']]['start_local'].startswith('2024-10-17')
    _, curves = d.thermal_curves(included)
    assert set(curves) == {1, 11, 14, 16}
    slice_count = sum(len(c['slices']) for c in curves.values())
    predicted = four['affine_slope_R_per_mK'] * omitted['T_spectrum_mK'] + four['affine_intercept_R']
    summary = dict(
        four_point_fit=four, previous_five_point_fit=five,
        affine_slope_change_percent=100*(four['affine_slope_R_per_mK']/five['affine_slope_R_per_mK']-1),
        excluded_spectrum_number=25, excluded_run_id=2938,
        excluded_point_affine_prediction=float(predicted),
        excluded_point_residual_in_plotted_sigma=float((omitted['ratio']-predicted)/omitted['plotted_sigma_R']),
        included_accepted_slice_models=slice_count,
        rationale='User reports that the 30 mK measurement followed cooldown after the continuous series; timestamps confirm the separate day, not reliability.',
        weighting='1 / plotted_sigma_R**2; combined thermal-slice and drive-ruler scatter, not fit covariance or confidence intervals',
        no_reselection=True, no_new_background_subtraction=True,
        wider_drive_window_only_for=27, omitted_temperature_mK=700)
    return included, omitted, curves, summary


def footer(fig, page, lines):
    parent.footer(fig, page, lines)
    for text in fig.texts:
        if text.get_position() == (.075, .023):
            text.set_text('CD11_D7_C1 | 16-17 October 2024 | sensitivity trial: exclude the later 30 mK point')


def omitted_point(ax, r, label=False):
    ax.errorbar(r['T_spectrum_mK'], r['ratio'], yerr=r['plotted_sigma_R'],
                fmt='o', mfc='white', mec='0.45', ecolor='0.65', ms=7, capsize=3,
                label='30 mK #25: excluded from fit' if label else None)


def fit_lines(ax, summary, t, origin=True):
    four, five = summary['four_point_fit'], summary['previous_five_point_fit']
    ax.plot(t, four['affine_slope_R_per_mK']*t+four['affine_intercept_R'],
            color='#17344d', lw=1.7, label='Four points: R = aT + b')
    ax.plot(t, five['affine_slope_R_per_mK']*t+five['affine_intercept_R'],
            color='#997a55', ls=':', lw=1.6, label='Previous five points: R = aT + b')
    if origin:
        ax.plot(t, four['linear_through_origin_slope_R_per_mK']*t,
                color='0.45', ls='--', lw=1.3, label='Four points: proportional R = aT')


def temperature_page(included, omitted, summary):
    fig, ax = plt.subplots(figsize=(13.5, 8.5))
    fig.subplots_adjust(left=.095, right=.96, top=.80, bottom=.25)
    d.v.header(fig, 'Temperature fit without the later 30 mK point',
               'Keep the same shortest-bar spectra #1, #11, #14 and #16; exclude #25 (run_id=2938) from fitting.')
    parent.selected_points(ax, included)
    omitted_point(ax, omitted, label=True)
    ax.annotate('#25 | excluded', (omitted['T_spectrum_mK'], omitted['ratio']),
                xytext=(5, -22), textcoords='offset points', fontsize=9, color='0.45')
    fit_lines(ax, summary, np.linspace(0, 450, 301))
    ax.axhline(0, color='0.65', lw=.6)
    ax.set(xlim=(0, 450), ylim=(-.075, 1.0),
           xlabel='Measured MC plate temperature (mK)',
           ylabel='Drive-calibrated mechanical area R (relative units)')
    ax.grid(alpha=.18)
    ax.legend(frameon=False, loc='upper left', fontsize=10)
    s = summary['four_point_fit']
    footer(fig, 1, [
        f"Four-point line: R = {s['affine_slope_R_per_mK']:.7f} T {s['affine_intercept_R']:+.5f}, with T in mK; slope changes by +{summary['affine_slope_change_percent']:.2f}%.",
        'The remaining series is approximately straight, with a negative fitted intercept. Removing 30 mK does not remove that offset.',
        'Weights are inverse squared plotted scatter. Bars combine thermal-slice and matched-drive scatter; these are descriptive fits.'
    ])
    return fig


def diagnostic_page(included, omitted, summary):
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 8.5))
    fig.subplots_adjust(left=.085, right=.96, top=.80, bottom=.25, wspace=.36)
    d.v.header(fig, 'Low-temperature detail and fit residuals',
               'The omitted point is shown for reference. The fit uses only the four measurements from 16 October.')
    ax = axes[0]
    parent.selected_points(ax, included, annotate=False)
    omitted_point(ax, omitted)
    for r, offset in [(omitted, (7, -20)), (included[0], (7, 8)), (included[1], (7, -18))]:
        ax.annotate('#' + str(r['spectrum_number']), (r['T_spectrum_mK'], r['ratio']),
                    xytext=offset, textcoords='offset points', fontsize=9)
    fit_lines(ax, summary, np.linspace(15, 140, 300))
    ax.set(xlim=(15, 140), ylim=(-.02, .255), title='The two fitted low-temperature points',
           xlabel='MC plate temperature (mK)', ylabel='Calibrated area R')
    ax.legend(frameon=False, fontsize=8.5, loc='upper left')
    ax.grid(alpha=.18)
    ax = axes[1]
    s = summary['four_point_fit']
    y = np.arange(len(included))
    ax.plot(s['affine_standardized_residuals'], y+.07, 'o', color='#17344d', label='Free intercept')
    ax.plot(s['origin_standardized_residuals'], y-.07, 's', color='0.45', label='Through origin')
    ax.axvline(0, color='0.5', lw=.8)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{r['T_spectrum_mK']:.1f} mK | #{r['spectrum_number']}" for r in included])
    ax.set(xlim=(-1.65, 1.0), ylim=(-.5, 3.5), title='Residuals of the four included points',
           xlabel=r'$(R-R_{\mathrm{model}})/\sigma_R$')
    ax.grid(axis='x', alpha=.18)
    ax.legend(frameon=False, fontsize=9, loc='lower right')
    footer(fig, 2, [
        f"Four-point squared standardized residual sums: free intercept {s['affine_weighted_residual_sum_squares']:.3f}; through origin {s['origin_weighted_residual_sum_squares']:.3f}.",
        f"The omitted #25 sits {summary['excluded_point_residual_in_plotted_sigma']:.2f} of its plotted scatter above the four-point line extrapolated to 30.33 mK.",
        'The 46 mK point remains below proportional scaling. A straight line with an intercept has an extra parameter; no confidence test is inferred.'
    ])
    return fig


def table_style(table):
    table.auto_set_font_size(False)
    table.set_fontsize(10)
    for (row, col), cell in table.get_celld().items():
        cell.set_edgecolor('0.85')
        if row == 0:
            cell.set_facecolor('#17344d')
            cell.set_text_props(color='white', weight='bold')
        elif row % 2 == 0:
            cell.set_facecolor('#f1f5f8')


def numbers_page(included, omitted, summary):
    fig = plt.figure(figsize=(13.5, 9))
    d.v.header(fig, 'Fit comparison and measurement chronology',
               'The selection and calibration are inherited from the preceding trial; only inclusion of 30 mK changes.')
    ax = fig.add_axes([.075, .60, .885, .21])
    ax.axis('off')
    rows = []
    for label, key in [('With 30 mK', 'previous_five_point_fit'), ('Without 30 mK', 'four_point_fit')]:
        s = summary[key]
        for model in ['affine', 'origin']:
            rows.append([label, str(s['number_points']), 'aT + b' if model == 'affine' else 'aT',
                         f"{s['affine_slope_R_per_mK'] if model == 'affine' else s['linear_through_origin_slope_R_per_mK']:.7f}",
                         f"{s['affine_intercept_R']:+.5f}" if model == 'affine' else '0 (fixed)',
                         f"{s[model+'_weighted_residual_sum_squares']:.4f}"])
    table_style(ax.table(cellText=rows, colLabels=['Series', 'Points', 'Model R', 'a (per mK)', 'b', 'Residual sum'],
                         bbox=[0, 0, 1, 1], cellLoc='center'))
    fig.text(.075, .552, 'Residual sum = sum[(R - model) / sigma_R]^2. Compare fit shape and coefficients; sums for different point sets are not a significance test.', fontsize=9)
    ax = fig.add_axes([.075, .30, .885, .21])
    ax.axis('off')
    records = included + [omitted]
    rows = [[f"#{r['spectrum_number']}", str(r['spectrum_run']),
             d.DETAILS[r['spectrum_run']]['start_local'][:19].replace('T', ' '),
             f"{r['T_spectrum_mK']:.2f}", f"{r['ratio']:.5f}", f"{r['plotted_sigma_R']:.5f}",
             'Excluded' if r['nominal_mK'] == 30 else 'Included'] for r in records]
    table_style(ax.table(cellText=rows, colLabels=['Spectrum', 'run_id', 'Start (Europe/Paris)', 'T (mK)', 'R', 'sigma_R', 'Four-point fit'],
                         colWidths=[.10, .09, .25, .12, .12, .12, .20], bbox=[0, 0, 1, 1], cellLoc='center'))
    fig.text(.075, .246, r'$R=A_{\mathrm{thermal}}/D_{\mathrm{ruler}},\qquad w=1/\sigma_R^2,\qquad \sigma_R=\sqrt{\sigma_{A,\mathrm{slice}}^2/D_{\mathrm{ruler}}^2+R^2\sigma_{D,\mathrm{slice}}^2/D_{\mathrm{ruler}}^2}$', fontsize=13)
    footer(fig, 3, [
        'Reason for this trial: the user reports a later cooldown to 30 mK after the continuous temperature series, and considers that point less reliable.',
        'The timestamps confirm separate-day acquisition; they do not establish a fault. #25 remains in the saved data and the preceding five-point PDF.',
        '#27 alone keeps its wider +/-20 saved Hz drive window; other rulers keep +/-10 Hz. Background subtraction and all individual fits are unchanged.'
    ])
    return fig


def lorentzian_page(included, curves):
    fig = parent.lorentzian_page(included, curves)
    fig._suptitle.set_text('The four Lorentzian spectra used in this fit')
    footer(fig, 4, [
        'Frequency-aligned original slice Lorentzians, divided by their matched drive rulers. No peak-height normalization.',
        'Their full integrals equal the four calibrated areas R, including tails outside the displayed range. The excluded 30 mK curve is omitted.',
        '#1 uses the adopted +/-20 saved Hz ruler from drive #27; #11, #14 and #16 use their original +/-10 Hz drive rulers.'
    ])
    return fig


def measured_page(included, curves, summary):
    fig = d.thermal_fit_page(included, curves, 5)
    fig._suptitle.set_text('Measured spectra and original Lorentzian fits')
    positions = [[.09, .59, .39, .22], [.57, .59, .39, .22],
                 [.09, .26, .39, .22], [.57, .26, .39, .22]]
    for ax, position in zip(fig.axes[:4], positions):
        ax.set_position(position)
    footer(fig, 5, [
        f"Four included spectra: measured means and all {summary['included_accepted_slice_models']} accepted slice Lorentzians are reused from the original analysis.",
        'Signed background-subtracted data retain native frequency spacing; full fitted model integrals equal the temperature-plot areas.',
        'Only the temperature trend is refitted in this trial. No new slice selection, drive calibration or spectral fit is performed.'
    ])
    return fig


def report(data):
    included, omitted, curves, summary = data
    DEST.mkdir(parents=True, exist_ok=True)
    PLOTS.mkdir(parents=True, exist_ok=True)
    output = PDF
    try:
        document = PdfPages(output, metadata={'Title': 'CD11_D7_C1: selected temperature fit without 30 mK'})
    except PermissionError:
        output = PDF.with_name(PDF.stem + '_updated.pdf')
        document = PdfPages(output)
    with document as pdf:
        builders = [lambda: temperature_page(included, omitted, summary),
                    lambda: diagnostic_page(included, omitted, summary),
                    lambda: numbers_page(included, omitted, summary),
                    lambda: lorentzian_page(included, curves),
                    lambda: measured_page(included, curves, summary)]
        for page, builder in enumerate(builders, 1):
            fig = builder()
            fig.savefig(PLOTS / f'page_{page:02d}.png', dpi=160)
            pdf.savefig(fig)
            plt.close(fig)
        assert pdf.get_pagecount() == 5
    (DEST / 'fit_comparison.json').write_text(json.dumps(dict(
        summary=summary, included=included, excluded=omitted), indent=2))
    return output


if __name__ == '__main__':
    protected = [d.DEST / n for n in ['driven_results.json', 'thermal_transferred_results.json',
                 'thermal_drive_calibrated_areas.csv', 'temperature_summary.json', 'temperature_summary_no700mK.json']]
    protected += [parent.DEST / 'selection_results.json', parent.DEST / 'selection_audit.csv', parent.PDF,
                  d.PDF.with_name(d.PDF.stem + '_drive27_window20_no700mK.pdf')]
    hashes = {str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in protected}
    data = analyse()
    output = report(data)
    assert all(hashlib.sha256(Path(p).read_bytes()).hexdigest() == h for p, h in hashes.items())
    (DEST / 'verification.json').write_text(json.dumps(dict(
        original_files_preserved=True, source_sha256=hashes, pdf=str(output), pdf_pages=5,
        original_five_point_coefficients_reproduced=True,
        fit_normal_equations_verified=True, chronology_verified=True,
        full_calibrated_lorentzian_areas_verified=4,
        original_slice_models_verified=data[3]['included_accepted_slice_models']), indent=2))
    print('PDF:', output, flush=True)
    print(json.dumps(data[3], indent=2), flush=True)
