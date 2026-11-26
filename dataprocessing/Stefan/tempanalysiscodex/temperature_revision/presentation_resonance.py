"""Export a measured undriven resonance for slides, without altering source data."""
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import least_squares

ROOT = next(p for p in Path(__file__).resolve().parents if (p / 'dataprocessing').is_dir())
BASE = ROOT / 'dataprocessing/Stefan/tempanalysiscodex/temperature_cd11_160'
OUT = ROOT / 'output/pdf/presentation resonance'
OUT.mkdir(parents=True, exist_ok=True)
STEM = 'thermomechanical_resonance_run2075_140mK'


def model(f, p):
    height, centre, gamma, background = p
    return background + height / (1 + ((f - centre) / gamma)**2)


def main():
    row = next(r for r in json.loads((BASE / 'spectra/analysis_summary.json').read_text())
               if r['run_id'] == 2075)
    source = BASE / 'spectra/2075/means.npz'
    with np.load(source) as data:
        f = data['f'].copy() * row['frequency_scale_physical_per_saved']
        power = data['no'].copy() * 1e15
    initial_centre = row['pooled_fit']['centre_Hz']
    keep = abs(f - initial_centre) < 800
    fx, py = f[keep], power[keep]
    # Fit all original frequency bins in the local window, without clipping,
    # mirroring, alignment of individual traces, or selecting high-signal slices.
    fitted = least_squares(lambda p: model(fx - initial_centre, p) - py,
                          [9.4, 0, 120, 4],
                          bounds=([0, -150, 1, 0], [np.inf, 150, 1000, np.inf]),
                          x_scale='jac')
    assert fitted.success
    p = fitted.x
    centre = initial_centre + p[1]
    # Average adjacent PSD bins only for display; retain every native bin in CSV.
    block = 24
    edges = range(0, len(fx), block)
    display_f = np.array([fx[i:i+block].mean() for i in edges]) - centre
    display_y = np.array([py[i:i+block].mean() for i in edges])
    np.savetxt(OUT / (STEM + '_native_data.csv'),
               np.column_stack([f-centre, power]), delimiter=',',
               header='physical_frequency_detuning_Hz,measured_undriven_PSD_fW_per_Hz', comments='')
    np.savetxt(OUT / (STEM + '_display_data.csv'),
               np.column_stack([display_f, display_y]), delimiter=',',
               header='physical_frequency_detuning_Hz,measured_undriven_PSD_fW_per_Hz', comments='')

    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 15,
                         'axes.labelsize': 16, 'axes.spines.top': False,
                         'axes.spines.right': False, 'axes.linewidth': .9,
                         'pdf.fonttype': 42, 'svg.fonttype': 'none'})
    fig, ax = plt.subplots(figsize=(9, 6.1))
    fig.subplots_adjust(left=.13, right=.97, bottom=.20, top=.84)
    fig.text(.13, .94, 'Thermomechanical resonance', fontsize=22,
             weight='bold', color='#173c55', va='top')
    fig.text(.13, .872, '160 MHz mode  |  MC plate: 140 mK',
             fontsize=14, color='#536575')
    ax.plot(display_f, display_y, 'o', ms=3.5, color='#287fa9',
            alpha=.8, markeredgewidth=0, label='Measured spectrum', zorder=3)
    smooth = np.linspace(-800, 800, 1601)
    ax.plot(smooth, model(smooth + p[1], p), color='#dc7139',
            lw=2.4, label='Lorentzian + background', zorder=4)
    ax.axhline(p[3], color='#97a2aa', lw=1, ls=(0, (4, 4)), zorder=1)
    ax.set(xlim=(-800, 800), ylim=(0, 14.5),
           xlabel='Frequency relative to resonance (Hz)',
           ylabel='Measured PSD (fW/Hz)', xticks=[-800, -400, 0, 400, 800])
    ax.tick_params(direction='out', length=5, pad=7)
    ax.grid(axis='y', color='#e8edf0', lw=.7, zorder=0)
    ax.legend(loc='upper right', frameon=False, fontsize=12, handlelength=2)
    fig.text(.13, .063, 'Run 2075  |  320 undriven frames averaged  |  detector background retained',
             fontsize=10.5, color='#59646d')
    fig.savefig(OUT / (STEM + '.png'), dpi=300, facecolor='white')
    fig.savefig(OUT / (STEM + '.pdf'), facecolor='white',
                metadata={'Title': 'Measured thermomechanical resonance: run 2075',
                          'Subject': 'Undriven spectrum at MC plate temperature 140 mK; background retained'})
    fig.savefig(OUT / (STEM + '.svg'), facecolor='white')
    plt.close(fig)
    provenance = {
        'run_id': 2075, 'spectrum_number': row['spectrum_number'],
        'source': str(source.relative_to(ROOT)),
        'source_sha256': hashlib.sha256(source.read_bytes()).hexdigest(),
        'temperature_MC_plate_mK': row['T_mean_mK'],
        'undriven_frames': row['undriven_frames'],
        'measurement': 'Undriven time-mean PSD; driven branch not used',
        'frequency_scale_physical_per_saved': row['frequency_scale_physical_per_saved'],
        'frequency_convention': row['frequency_convention'],
        'model': 'B + H / (1 + ((f-f0)/gamma)^2)',
        'background_subtraction': 'None: measured PSD and fitted detector background retained',
        'fit': {'height_fW_per_Hz': p[0], 'centre_physical_offset_Hz': centre,
                'gamma_HWHM_Hz': p[2], 'FWHM_Hz': 2*p[2],
                'background_fW_per_Hz': p[3],
                'residual_RMS_relative_to_peak_height': float(np.sqrt(np.mean(fitted.fun**2))/p[0]),
                'fit_window_physical_offset_Hz': [float(fx.min()), float(fx.max())],
                'fit_bins': len(fx)},
        'display': {'adjacent_PSD_bins_averaged': block,
                    'bin_width_Hz': float(np.median(np.diff(f))*block),
                    'last_bin_may_have_fewer_points': True,
                    'individual_traces_aligned': False,
                    'symmetric_reflection_or_synthetic_measurements': False},
        'purpose': 'Presentation illustration, not a replacement temperature-area analysis',
    }
    (OUT / (STEM + '_provenance.json')).write_text(json.dumps(provenance, indent=2), encoding='utf-8')
    print(json.dumps(provenance['fit'], indent=2))
    print(OUT)


if __name__ == '__main__':
    main()
