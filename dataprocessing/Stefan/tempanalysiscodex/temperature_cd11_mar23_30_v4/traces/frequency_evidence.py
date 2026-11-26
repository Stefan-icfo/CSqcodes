"""Read-only comparison of saved maps and physical-time mechanical PSDs."""
import json
from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter1d, median_filter

OUT = Path(__file__).resolve().parent
ROOT = OUT.parent


def snapshot_carrier(record, channel=3):
    values = record['snapshot_values']
    cfg = {k.rsplit('.', 1)[-1]:v for k,v in values.items() if f'demods{channel}.parameters.' in k}
    oscselect = cfg.get('oscselect')
    oscillator = next((v for k,v in values.items()
                       if f'zurich_oscs{oscselect}.parameters.freq' in k), None)
    return oscillator, cfg.get('freq')


def load_comparison(map_id, trace_id):
    spectra = json.loads((ROOT/'inventory/spectra_metadata.json').read_text())
    spec = next(r for r in spectra if r['run_id'] == map_id)
    trace = json.loads((OUT/'records'/f'{trace_id}.json').read_text())
    map_info = json.loads((ROOT/'spectra'/str(map_id)/'area_analysis.json').read_text())
    a = np.load(ROOT/'spectra'/str(map_id)/'area_arrays.npz')
    saved_f, residual = a['f_Hz'], a['background_subtracted_mean']
    # area_arrays coordinates are offsets (means.npz coordinates are absolute).
    if abs(float(np.median(saved_f))) > 1e6:
        saved_f = saved_f-map_info['frequency_anchor_Hz']
    c = np.load(OUT/'curves'/f'{trace_id}.npz')
    tf, tp = c['f_Hz'], c['PSD_V2_Hz']-c['PSD_floor_V2_Hz']
    tcarrier = trace['derived_demod_carrier_Hz']
    probe = trace['metadata'].get('probe_freq')
    map_carrier, map_cached = snapshot_carrier(spec)
    map_probe = spec['metadata'].get('probe_freq')
    if any(v is None for v in [tcarrier, probe, map_carrier, map_probe]):
        raise ValueError('missing carrier/probe provenance')
    reference = float(probe+tcarrier)
    tf = tf+probe+tcarrier-reference
    # Positive curves here are only shape diagnostics, never primary integrals.
    tdf = float(np.median(np.diff(tf)))
    tp = gaussian_filter1d(median_filter(tp, 7), max(1., 35/tdf))
    tp = np.maximum(tp, 0.)
    centre = trace['PSD_peak_smoothed_Hz']
    grid = np.arange(centre-4000., centre+4000., 10.)
    target = np.interp(grid, tf, tp)
    target /= max(np.trapz(target, grid), 1e-30)
    alternatives = []
    curves = {'trace_f_offset_Hz':tf, 'trace_shape':tp,
              'comparison_grid_offset_Hz':grid,'trace_normalized_shape':target}
    for alpha in [.5, 1.]:
        mf = map_probe+map_carrier+alpha*saved_f-reference
        mp = gaussian_filter1d(median_filter(residual, 3), .7)
        mp = np.maximum(mp, 0.)
        fitted = np.interp(grid, mf, mp, left=0.,right=0.)
        fitted /= max(np.trapz(fitted, grid), 1e-30)
        mismatch = float(np.sqrt(np.trapz((fitted-target)**2, grid)/max(np.trapz(target**2,grid), 1e-30)))
        alternatives.append({'alpha':alpha,'relative_profile_L2_error':mismatch,
                             'map_smoothed_peak_absolute_Hz':float(mf[np.argmax(mp)]+reference)})
        curves[f'map_alpha{str(alpha).replace(".","p")}_f_offset_Hz'] = mf
        curves[f'map_alpha{str(alpha).replace(".","p")}_shape'] = mp
        curves[f'map_alpha{str(alpha).replace(".","p")}_normalized_shape'] = fitted
    gate_delta = float(spec['snapshot_ch06_V']-trace['snapshot_ch06_V'])
    gap = float(spec['run_timestamp']-trace['run_timestamp'])
    info = dict(map_run_id=map_id,trace_run_id=trace_id,
                map_T_snapshot_mK=next((float(v)*1000 for k,v in spec['snapshot_values'].items()
                                      if k.endswith('Triton.parameters.MC')),None),
                trace_T_snapshot_mK=trace['temperature_snapshot_mK'],
                start_time_gap_s=gap,gate_delta_uV=1e6*gate_delta,
                saved_map_df_Hz=map_info['saved_df_Hz'],
                trace_fs_Hz=trace['saved_fs_Hz'],
                trace_carrier_Hz=tcarrier,trace_probe_Hz=probe,
                map_selected_oscillator_Hz=map_carrier,map_cached_demod_frequency_Hz=map_cached,
                map_probe_Hz=map_probe,map_saved_anchor_Hz=map_info['frequency_anchor_Hz'],
                trace_smoothed_peak_absolute_Hz=reference+centre,
                reference_absolute_Hz=reference, alternatives=alternatives,
                caveats=['Comparison uses separate acquisitions and fixed absolute carrier coordinates, with no fitted frequency shift.',
                         'Positive residuals are used only to compare shapes; scientific thermal integrals remain signed.',
                         'Magnitude averaging/compression differs from native quadrature PSD, and drift/gate changes can alter shape.',
                         'This evidence must be interpreted by acquisition family, never applied as a universal factor.'])
    return info,curves


def build():
    spectra = json.loads((ROOT/'inventory/spectra_metadata.json').read_text())
    traces = json.loads((ROOT/'inventory/quadrature_trace_metadata.json').read_text())
    candidates = []
    for s in spectra:
        if not (ROOT/'spectra'/str(s['run_id'])/'area_analysis.json').exists():continue
        if s.get('snapshot_ch06_V') is None:continue
        for t in traces:
            if not (OUT/'curves'/f"{t['run_id']}.npz").exists():continue
            if t.get('snapshot_ch06_V') is None:continue
            gap = abs(s['run_timestamp']-t['run_timestamp'])
            gate = abs(s['snapshot_ch06_V']-t['snapshot_ch06_V'])
            if gap<1200 and gate<1e-7:candidates.append((gap,s['run_id'],t['run_id']))
    selected = []
    used_maps = set()
    for gap,s,t in sorted(candidates):
        if s in used_maps:continue
        selected.append((s,t));used_maps.add(s)
        if len(selected)>=6:break
    for pair in [(1,60),(336,333),(336,335)]:
        if pair not in selected:selected.append(pair)
    comparisons=[]
    for s,t in selected:
        try:
            info,curves=load_comparison(s,t);comparisons.append(info)
            np.savez_compressed(OUT/f'frequency_map{s}_trace{t}.npz',**curves)
        except (FileNotFoundError,ValueError,KeyError) as e:
            comparisons.append(dict(map_run_id=s,trace_run_id=t,status='unavailable',reason=str(e)))
    result=dict(status='complete for available cached matches',comparisons=comparisons,
                conversion='f_physical = recorded_probe + selected_demod_oscillator + alpha*(saved_f - saved_axis_anchor)',
                note='Carrier disagreement and genuine time/gate changes are retained. Profile scores are evidence, not calibration proof.')
    (OUT/'frequency_evidence.json').write_text(json.dumps(result,indent=2,allow_nan=False),encoding='utf-8')
    return result


if __name__=='__main__':
    for q in build()['comparisons']:
        print(q.get('map_run_id'),q.get('trace_run_id'),q.get('gate_delta_uV'),q.get('alternatives',q.get('reason')))
