"""Complete trace index and transparent descriptive quality diagnostics."""
from collections import Counter, defaultdict
import json
from pathlib import Path
import numpy as np

OUT=Path(__file__).resolve().parent
ROOT=OUT.parent


def read_records():
    records=[]
    for p in (OUT/'records').glob('*.json'):
        try:records.append(json.loads(p.read_text()))
        except json.JSONDecodeError:pass # A worker may still be writing this run.
    return sorted(records,key=lambda q:q['run_id'])


def distribution(values):
    a=np.array([v for v in values if v is not None and np.isfinite(v)],float)
    if not len(a):return dict(n=0,median=None,quartiles=None,range=None)
    return dict(n=len(a),median=float(np.median(a)),quartiles=[float(v) for v in np.quantile(a,[.25,.75])],
                range=[float(a.min()),float(a.max())])


def window_diagnostic(fits):
    valid=[q['gamma_equivalent_Hz'] for q in fits if q.get('resolved')]
    med=None if not valid else float(np.median(valid))
    ratio=None if len(valid)<2 else float(max(valid)/min(valid))
    stable=bool(len(valid)==3 and ratio<1.5)
    return dict(resolved_window_count=len(valid),all_window_count=len(fits),median_gamma_Hz=med,
                max_min_rate_ratio=ratio,window_stable=stable,
                note='Window stability is a diagnostic, not an independent uncertainty or damping validation.')


def direct_diagnostic(fit):
    valid=[q for q in fit.get('window_fits',[]) if q.get('resolved')]
    g=[q['gamma_amplitude_Hz'] for q in valid]
    ratio=None if len(g)<2 else float(max(g)/min(g))
    return dict(burst_index=fit['burst_index'],direction=fit.get('direction'),resolved=fit['resolved'],
                gamma_amplitude_Hz=fit.get('gamma_amplitude_Hz'),resolved_window_count=len(valid),
                max_min_rate_ratio=ratio,
                window_stable=bool(len(valid)==3 and ratio<1.5),
                note='Apparent settled-complex-distance envelope. Trigger latency, detuning, nonlinear chirp, and initial-maximum selection can bias it.')


def trace_integral_and_drive_ratio(record):
    rid=record['run_id']
    curves=OUT/'curves'/f'{rid}.npz'
    if not curves.exists():return None
    a=np.load(curves);f=a['f_Hz'];p=a['PSD_V2_Hz'];median_background=a['PSD_floor_V2_Hz']
    df=float(np.median(np.diff(f)))
    centre=record['PSD_peak_smoothed_Hz']
    cfg=record['mechanical_demod'];tc=cfg['timeconstant'];order=cfg['order']
    transfer=(1+(2*np.pi*tc*f)**2)**(-order)
    side=(abs(f)>4000)&(abs(f)<min(10000.,.45*record['saved_fs_Hz']))
    background=np.full_like(f,float(np.mean(p[side])))
    corrected_background=float(np.mean(p[side]/transfer[side]))*transfer
    # Three windows retain every signed residual bin, with no model extrapolation.
    items=[]
    for halfwidth in [1800.,3000.,5000.]:
        mask=(abs(f-centre)<halfwidth)&(abs(f)>5.)
        signed=float(np.sum((p-background)[mask])*df)
        items.append(dict(halfwidth_Hz=halfwidth,area_V2=signed,
                          demod_background_area_V2=float(np.sum((p-corrected_background)[mask])*df),
                          legacy_median_floor_area_V2=float(np.sum((p-median_background)[mask])*df),
                          excluded_DC_halfwidth_Hz=5.,bins=int(mask.sum())))
    result=dict(primary_halfwidth_Hz=3000.,signed_area_V2=items[1]['area_V2'],window_alternatives=items,
                demod_background_signed_area_V2=items[1]['demod_background_area_V2'],
                legacy_median_floor_signed_area_V2=items[1]['legacy_median_floor_area_V2'],
                sideband_mean_V2_Hz=float(background[0]),sideband_median_V2_Hz=float(median_background[0]),
                background_method='Sideband MEAN, compared with RC/order-shaped sideband MEAN. Historical median floor retained only as an alternative: finite-average Welch PSD median is downward biased.',
                note='Native complex mechanical field PSD; signed saved-grid integral, DC notch omitted. Flat background is compared with snapshot-order/timeconstant-shaped background; interpolation/aliasing may invalidate that transfer alternative. This is a trace diagnostic independent of map areas.')
    if record['family']!='ringupdown':return result
    off=set(record['undriven_burst_indices']);on=[b for i,b in enumerate(record['bursts']) if i not in off]
    no=[b for i,b in enumerate(record['bursts']) if i in off]
    if not on or not no:return result
    off_abs=float(np.mean([b['coherent_mean_abs_V'] for b in no]))
    Don=float(np.mean([b['coherent_mean_abs_V']**2 for b in on]))
    D=float(Don-np.mean([b['coherent_mean_abs_V']**2 for b in no]))
    lower=float(np.mean([max(b['coherent_mean_abs_V']-off_abs,0.)**2 for b in on]))
    upper=float(np.mean([(b['coherent_mean_abs_V']+off_abs)**2 for b in on]))
    result['coherent_drive_power_difference_V2']=D
    result['coherent_ON_mean_square_V2']=Don
    result['exact_complex_ON_minus_OFF_power_bounds_V2']=[lower,upper]
    result['drive_state_validated']=record['drive_state_validated']
    denominator=Don;exact=False
    pilot=OUT/f'raw_{rid}.npz'
    if pilot.exists():
        a=np.load(pilot);means=[]
        for burst in record['bursts']:
            i,j=burst['first_index'],burst['last_index'];bt=a['burst_t'][i:j]
            mask=(bt>.05)&(bt<.95);z=a['x'][i:j]+1j*a['y'][i:j]
            means.append(z[mask].mean())
        no_mean=np.mean([z for i,z in enumerate(means) if i in off])
        denominator=float(np.mean([abs(z-no_mean)**2 for i,z in enumerate(means) if i not in off]))
        exact=True
    result['drive_denominator_V2']=denominator
    result['drive_denominator_exact_complex_difference']=exact
    result['A_over_D_unadjusted']=None if denominator<=0 else items[1]['area_V2']/denominator
    result['A_over_D_demod_background_alternative']=None if denominator<=0 else items[1]['demod_background_area_V2']/denominator
    result['A_over_D_complex_phase_bounds']=None if lower<=0 else sorted([items[1]['area_V2']/upper,items[1]['area_V2']/lower])
    result['ratio_interpretation']='Gain-cancelling native off/on diagnostic only. Exact squared complex ON-minus-OFF mean is used for cached raw pilots; otherwise settled ON power is bounded by the missing OFF phase. Drive amplitude is not established by gate_amp_at_instr (wrong amplitude index in source). Unknown nonlinear/coherent susceptibility and detuning prevent force or temperature calibration.'
    return result


def build():
    expected=[]
    for name in ['ringupdown_metadata.json','quadrature_trace_metadata.json']:
        expected+=json.loads((ROOT/'inventory'/name).read_text())
    cached={r['run_id']:r for r in read_records()}
    spectra=json.loads((ROOT/'inventory/spectra_metadata.json').read_text())
    spectra=[s for s in spectra if (ROOT/'spectra'/str(s['run_id'])/'area_analysis.json').exists()]
    temp_file=ROOT/'temperature/per_run_temperatures.json'
    temps={} if not temp_file.exists() else {r['run_id']:r for r in json.loads(temp_file.read_text())}
    rows=[]
    for e in sorted(expected,key=lambda q:q['run_id']):
        r=cached.get(e['run_id'])
        if r is None:
            rows.append(dict(run_id=e['run_id'],family=e['family'],status='pending',
                             populated=e['saved_data_present'],start_local=e['start_local']))
            continue
        T=temps.get(r['run_id'],{})
        row={k:r.get(k) for k in ['run_id','family','experiment','start_local','status','mechanical_demod_channel',
                                  'mechanical_demod','temperature_snapshot_mK','snapshot_ch06_V','saved_samples',
                                  'saved_fs_Hz','saved_over_demod_rate','exact_time_grids_verified',
                                  'PSD_parseval_ratio','PSD_peak_smoothed_Hz','PSD_peak_over_floor',
                                  'field_exponential_fit','field_asymmetric_fit','asymmetric_PSD_fit',
                                  'raw_energy_connected_fit','energy_raw_zero_ratio','energy_mean_V2']}
        row['populated']=r['saved_data_present'];row['flags']=r['flags'].copy()
        row['T_for_plot_mK']=T.get('T_for_plot_mK',r['temperature_snapshot_mK'])
        row['temperature_source']=T.get('temperature_source','Recorded Triton.MC point reading in snapshot')
        row['temperature_confirmed_by_exact_log']=T.get('temperature_confirmed_by_exact_log',False)
        row['bursts']=r.get('bursts',[])
        row['undriven_burst_indices']=r.get('undriven_burst_indices',[])
        row['drive_state_validated']=r.get('drive_state_validated',False) if r['family']=='ringupdown' else False
        row['state_evidence']=r.get('state_evidence')
        if r['status']=='analysed':
            coherent=float(np.mean([r['bursts'][i]['coherent_mean_abs_V']**2
                                    for i in r['undriven_burst_indices']]))
            variance=max(r['energy_mean_V2']-coherent,1e-30)
            row['settled_coherent_to_fluctuation_power_ratio']=coherent/variance
            if r['family']=='ringupdown':
                row['state_class']='ring validated OFF' if r['drive_state_validated'] else 'ring source-assumed OFF'
            elif coherent/variance>.1:
                row['state_class']='stationary strongly coherent/displaced; possible drive'
                row['flags'].append('Strong settled coherent displacement. These fluctuations and raw energy correlations are not zero-mean thermal-OFF evidence.')
            elif coherent/variance>.001:
                row['state_class']='stationary weak displacement; drive not verified'
            else:row['state_class']='stationary low coherent mean; intended undriven'
        if r['family']=='quadrature_trace':
            row['flags'].append('Intended stationary/undriven source; source does not toggle drive and per-tone enable snapshot is unavailable. Hardware OFF is not independently verified.')
        row['band_energy_diagnostics']=[dict(gaussian_sigma_Hz=q['gaussian_sigma_Hz'],
                zero_ratio=q['zero_ratio'],mean_energy_V2=q['mean_energy_V2'],
                **window_diagnostic(q['window_fits'])) for q in r.get('band_energy_fits',[])]
        row['direct_envelope_diagnostics']=[direct_diagnostic(q) for q in r.get('direct_envelope_fits',[])]
        if r['status']=='analysed':
            row['native_integral_diagnostic']=trace_integral_and_drive_ratio(r)
            matches=[s for s in spectra if s.get('snapshot_ch06_V') is not None and
                     abs(s['snapshot_ch06_V']-r['snapshot_ch06_V'])<1e-7 and
                     abs(s['run_timestamp']-r['run_timestamp'])<1200]
            matches.sort(key=lambda s:abs(s['run_timestamp']-r['run_timestamp']))
            row['matched_map_run_ids_same_gate_within_20min']=[s['run_id'] for s in matches[:3]]
        rows.append(row)
    groups=defaultdict(list)
    for r in rows:
        if r['status']!='analysed':continue
        t=r['T_for_plot_mK'];cfg=r['mechanical_demod']
        key=(r['family'],r['state_class'],r['mechanical_demod_channel'],cfg['rate'],cfg['order'],cfg['timeconstant'],
             None if t is None else round(t/5)*5.)
        groups[key].append(r)
    summaries=[]
    for (fam,state,dm,rate,order,tc,t),rs in groups.items():
        band={width:[] for width in [600.,1800.]};direct=[]
        for r in rs:
            for b in r['band_energy_diagnostics']:band[b['gaussian_sigma_Hz']].append(b)
            direct += [q for q in r['direct_envelope_diagnostics'] if q.get('resolved')]
        summaries.append(dict(family=fam,state_class=state,mechanical_demod_channel=dm,snapshot_rate_Hz=rate,
                demod_filter_order=order,demod_filter_timeconstant_s=tc,
                T_bin_centre_mK=t,T_recorded_distribution=distribution([r['T_for_plot_mK'] for r in rs]),
                count=len(rs),run_ids=[r['run_id'] for r in rs],
                field_exponential_resolved=sum(r['field_exponential_fit']['resolved'] for r in rs),
                field_exponential_gamma_Hz=distribution([r['field_exponential_fit']['gamma_equivalent_Hz'] for r in rs if r['field_exponential_fit']['resolved']]),
                field_asym_resolved=sum(r['field_asymmetric_fit']['resolved'] for r in rs),
                field_asym_gamma_Hz=distribution([r['field_asymmetric_fit']['gamma_HWHM_Hz'] for r in rs if r['field_asymmetric_fit']['resolved']]),
                energy_bands={str(int(w)):dict(resolved_count=sum(b['resolved_window_count']>0 for b in bs),
                      stable_count=sum(b['window_stable'] for b in bs),
                      gamma_Hz=distribution([b['median_gamma_Hz'] for b in bs])) for w,bs in band.items()},
                direct_resolved_bursts=len(direct),direct_stable_bursts=sum(q['window_stable'] for q in direct),
                direct_gamma_Hz=distribution([q['gamma_amplitude_Hz'] for q in direct]),
                energy_zero_ratio=distribution([r['energy_raw_zero_ratio'] for r in rs]),
                A_over_D_unadjusted=distribution([r.get('native_integral_diagnostic',{}).get('A_over_D_unadjusted') for r in rs])))
    counts=dict(expected=len(expected),expected_populated=sum(e['saved_data_present'] for e in expected),
                cached=len(cached),statuses=dict(Counter(r['status'] for r in rows)),
                families=dict(Counter(e['family'] for e in expected)))
    analysed=[r for r in rows if r['status']=='analysed']
    counts['field_exponential_resolved']=sum(r['field_exponential_fit']['resolved'] for r in analysed)
    counts['field_asymmetric_resolved']=sum(r['field_asymmetric_fit']['resolved'] for r in analysed)
    counts['direct_resolved_bursts']=sum(q['resolved'] for r in analysed for q in r['direct_envelope_diagnostics'])
    counts['direct_stable_bursts']=sum(q['window_stable'] for r in analysed for q in r['direct_envelope_diagnostics'])
    counts['observed_state_classes']=dict(Counter(r['state_class'] for r in analysed))
    result=dict(status='complete' if all(r['status']!='pending' for r in rows) else 'partial; extraction in progress',
                counts=counts,records=rows,groups=summaries,
                definitions=dict(Gamma_field='1/(2*pi*tau_field): descriptive field-decoherence HWHM.',
                  Gamma_energy='1/(4*pi*tau_energy): damping-equivalent HWHM only if fitted connected E correlation isolates mechanical energy relaxation.',
                  Gamma_direct='1/(2*pi*tau_amplitude): apparent complex-distance envelope HWHM.',
                  asymmetric='Empirical/quasistatic shell convolution; Gamma is a component linewidth, not proved intrinsic dissipation.',
                  energy='E=x^2+y^2 formed from raw mechanical quadratures, including coherent mean; band filter is explicitly separate. Raw C_E retained before baseline subtraction.',
                  field='Per-burst mean-subtracted complex mechanical field; phase rotation/dephasing retained.',
                  population='Every indexed trace remains present. Unresolved/boundary/window-dependent estimates are flagged; summary medians of resolved descriptive fits are not selection-free temperature evidence.',
                  uncertainty='Temperature-bin summaries show medians and interquartile ranges, not standard errors of independent trials. Neighbouring acquisitions may be correlated.',
                  ratio='Native signed off-spectrum integral divided by coherent on/off plateau power; no CB slope and no unvalidated nonlinear susceptibility correction.'),
                caveats=['Acquisition magnitude compression affects the maps but not native x/y traces; direct ordinate/area equivalence is not assumed.',
                         'Field decorrelation includes frequency noise and phase changes. Raw or band-filtered energy fits include detection-noise correlations and filtering.',
                         'A narrow filter sets its own ACF timescale; bandwidth and fit-window alternatives are retained.',
                         'DAQ grid interpolation and snapshots with inconsistent carrier/rate are flagged per record.',
                         'Direct transient maximum selection can fit noise or chirp. Require source/proxy state, resolved excess and window stability before interpreting any envelope rate.',
                         'Neither the empirical line shape nor uncalibrated driven plateau establishes absolute mode temperature.'])
    (OUT/'summary.json').write_text(json.dumps(result,indent=2,allow_nan=False),encoding='utf-8')
    return result


if __name__=='__main__':
    result=build();print(result['status']);print(json.dumps(result['counts'],indent=2))
