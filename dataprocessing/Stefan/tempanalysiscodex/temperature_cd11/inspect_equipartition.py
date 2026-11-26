import json
from pathlib import Path
import numpy as np

BASE = Path(__file__).resolve().parent
runs = json.loads((BASE / 'run_details.json').read_text())
fits = json.loads((BASE / 'aligned_spectra' / 'aligned_report.json').read_text())
print('DETAIL KEYS', list(runs[0]))
for r in runs:
    if r['run_id'] in (2752, 2754, 2770, 2804, 2839, 2864, 2890, 2944, 2970):
        print('DETAIL', r['run_id'], r.get('experiment'), 'META', r.get('metadata'))
        print('SETTINGS', {k:v for k,v in r.get('settings',{}).items() if 'sigouts' in k or ('demods3' in k and any(q in k for q in ('rate','timeconstant','order')))})
print('THERMAL FITS: number run T n CB gate Gfrac area_W floor_W_Hz FWHM')
for r in fits:
    if r['kind'] != 'Thermal':
        continue
    good = [s for s in r['slice_fits'] if s['accepted']]
    area = np.mean([np.pi*s['amplitude_W_Hz']*s['gamma_HWHM_Hz'] for s in good]) if good else np.nan
    floor = np.mean([s['floor_W_Hz'] for s in good]) if good else np.nan
    print(r['spectrum_number'], r['spectrum_run'], round(r['T_spectrum_mK'],2), len(good), r['conductance_run'],r['snapshot_ch06_V'],round(r['G_fraction'],3), f'{area:.5g}',f'{floor:.4g}',round(r.get('FWHM_mean_Hz',0)))
