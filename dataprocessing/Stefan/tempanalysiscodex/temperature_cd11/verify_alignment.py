import json
import numpy as np
from inspect_runs import OUT
from align_spectra import FOLDER

results = json.loads((FOLDER / 'aligned_report.json').read_text())
audit = json.loads((OUT / 'time_steps_audit.json').read_text())
assert len(results) == audit['spectra'] == 72
assert sum(r['total_time_slices'] for r in results) == audit['total_saved_time_slices'] == 576
assert [r['spectrum_number'] for r in results] == list(range(1, 73))
accepted = []
for r in results:
    with np.load(FOLDER / f"average_{r['spectrum_run']}.npz") as avg:
        ids = [v['time_index'] for v in r['slice_fits'] if v['accepted']]
        assert ids == avg['accepted_indices'].tolist()
        assert len(r['slice_fits']) == len(avg['times_s']) == 8
        if not ids:
            assert 'aligned_mean_psd_W_Hz' not in avg
            continue
        assert np.array_equal(avg['aligned_mean_psd_W_Hz'], avg['shifted_psd_W_Hz'].mean(axis=0))
        relative = avg['relative_freq_Hz']
        assert np.allclose(np.diff(relative), r['raw_df_Hz'])
        with np.load(OUT / 'maps_cache' / f"raw_map_{r['raw_run']}.npz") as raw:
            f, v = raw['freq'], raw['voltage']
        for k, fit in enumerate(v for v in r['slice_fits'] if v['accepted']):
            sample_freq = relative + fit['centre_Hz']
            assert sample_freq.min() >= f.min() and sample_freq.max() <= f.max()
            expected = np.interp(sample_freq, f, v[fit['time_index']] ** 2 / (50 * r['rbw_Hz']))
            assert np.array_equal(expected, avg['shifted_psd_W_Hz'][k])
            accepted.append((r['spectrum_number'], fit['time_index'] + 1, fit))
print('Verified all time slices, numbering, native grid, interpolation bounds and exact measured arithmetic averages.')
print('Accepted', len(accepted), '/576 slices in', sum(r['accepted_time_slices'] > 0 for r in results), '/72 spectra.')
print('Partial averages:', [(r['spectrum_number'], r['accepted_time_slices']) for r in results if 0 < r['accepted_time_slices'] < 8])
print('No aligned mean:', [r['spectrum_number'] for r in results if not r['accepted_time_slices']])
print('Largest residuals:', [(n, i, round(f['residual_RMS_fraction'], 2)) for n, i, f in sorted(accepted, key=lambda v: v[2]['residual_RMS_fraction'], reverse=True)[:15]])
