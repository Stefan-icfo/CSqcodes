"""Copy the v4 working-temperature CB panel, omitting recorded drive-on points."""
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if (p / 'dataprocessing').is_dir() and (p / 'output').is_dir())
DATA = HERE.parent / 'temperature_cd11_mar23_30_v4'
OUT = ROOT / 'output/pdf/temp analysis March23-30 v4'


def main():
    rows = json.loads((DATA / 'spectra/area_analysis_summary.json').read_text(encoding='utf-8'))
    audit = json.loads((DATA / 'temperature/scaling/scaling_audit.json').read_text(encoding='utf-8'))
    working = [r for r in rows if r.get('present')
               and r.get('T_for_plot_mK') is not None and r['T_for_plot_mK'] >= 45
               and r.get('CB_scaled_area_W_V2_S2') is not None]
    gray = [r for r in working if r.get('coherent_drive_enabled_recorded') != 1]
    candidates = [p for p in audit['protocols'] if p.get('provisional_CB_groups')]
    protocol = max(candidates, key=lambda p: len(p['run_ids']))
    anchor = min([g for g in protocol['provisional_CB_groups']
                  if g['C_mean_nW_V2_S2'] > 0], key=lambda g: abs(g['T_mean_mK'] - 100))
    slope = anchor['C_mean_nW_V2_S2'] / anchor['T_mean_mK']
    all_T = np.array([r['T_for_plot_mK'] for r in working])
    all_C = np.array([r['CB_scaled_area_W_V2_S2'] * 1e9 for r in working])
    xmax = max(200., float(all_T.max()) * 1.06)
    ymin, ymax = min(0., float(all_C.min())), max(0., float(all_C.max()))
    span = ymax - ymin or 1.
    limits = (ymin - .05 * span, 2.5e4)
    fig, ax = plt.subplots(figsize=(8.2, 5.1))
    fig.subplots_adjust(left=.12, right=.975, bottom=.20, top=.89)
    ax.scatter([r['T_for_plot_mK'] for r in gray],
               [r['CB_scaled_area_W_V2_S2'] * 1e9 for r in gray],
               s=20, facecolors='none', edgecolors='0.45', marker='o',
               label='Provisional calibrated records')
    xx = np.linspace(0, xmax, 200)
    ax.plot(xx, slope * xx, color='0.5', ls='--', lw=1.3,
            label=r'Guide: $C_G\propto T$')
    ax.set(xlim=(0, xmax), ylim=limits,
           xlabel='Recorded MC point (mK)', ylabel=r'$C_G$ (nW Vg$^2$/S$^2$)',
           title=r'Working-temperature detail: $T\geq45$ mK')
    ax.spines[['top', 'right']].set_visible(False)
    ax.grid(alpha=.16)
    ax.legend(fontsize=8, loc='upper left')
    ax.ticklabel_format(style='sci', axis='y', scilimits=(-2, 2), useMathText=True)
    fig.text(.12, .070, 'Recorded drive-on points omitted; gray points and reference guide unchanged.', fontsize=8)
    fig.text(.12, .035, f'Proportional guide anchored at {anchor["T_mean_mK"]:.2f} mK; it is not a fit.', fontsize=8)
    OUT.mkdir(parents=True, exist_ok=True)
    base = OUT / 'CD11_D7_C1_v4_CB_slope_temperature_gray_only'
    fig.savefig(base.with_suffix('.png'), dpi=200)
    fig.savefig(base.with_suffix('.pdf'), metadata={'Title': 'V4 CB-slope temperature detail, gray points only'})
    plt.close(fig)
    info = {'gray_points': len(gray), 'omitted_drive_on_points': len(working) - len(gray),
            'retained_run_ids': [r['run_id'] for r in gray],
            'omitted_run_ids': [r['run_id'] for r in working if r.get('coherent_drive_enabled_recorded') == 1],
            'same_original_axis_limits': False, 'same_original_x_axis_limits': True,
            'xlim_mK': [0, xmax], 'ylim_nW_V2_S2': list(limits),
            'upper_y_axis_cutoff_displayed_times_1e4': 2.5,
            'guide_anchor_temperature_mK': anchor['T_mean_mK'],
            'guide_anchor_C_nW_V2_S2': anchor['C_mean_nW_V2_S2'],
            'analysis_values_unchanged': True}
    base.with_suffix('.json').write_text(json.dumps(info, indent=2), encoding='utf-8')
    print(json.dumps({'png': str(base.with_suffix('.png')), 'pdf': str(base.with_suffix('.pdf')),
                      'gray_points': len(gray), 'omitted_drive_on_points': len(working)-len(gray)}, indent=2))


if __name__ == '__main__':
    main()
