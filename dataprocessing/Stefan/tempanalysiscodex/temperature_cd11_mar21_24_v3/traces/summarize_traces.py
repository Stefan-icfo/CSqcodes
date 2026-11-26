"""Summarize existing v3 trace caches; never re-extract or refit per-run data."""
import collections
import json
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT=Path(__file__).resolve().parent
ROOT=OUT.parent


def dump(path,value):
    path.write_text(json.dumps(value,indent=2,allow_nan=False),encoding='utf-8')


def val(record,suffix):
    result=[v for k,v in record['snapshot_values'].items() if k.endswith(suffix)]
    return result[0] if len(result)==1 else None


def stats(values):
    a=np.asarray(values,dtype=float)
    return {'n':len(a),'mean':float(a.mean()),'SD_between_runs':float(a.std(ddof=1)) if len(a)>1 else None,
            'median':float(np.median(a)),'min':float(a.min()),'max':float(a.max())}


def tag(row):
    return '10mV_label' if '_10mV_' in row['experiment'] else '75mV_label' if '_75mV_' in row['experiment'] else row['experiment']


def cfg(record):
    md=record['metadata']
    return {**{f'ch{i:02d}_V':val(record,f'.ch{i:02d}.parameters.dc_constant_V') for i in range(1,8)},
            'RF_frequency_Hz':md.get('freq_rf_',md.get('probe_freq',val(record,'.zurich_oscs0.parameters.freq'))),
            'drive_frequency_Hz':md.get('center_freq',val(record,'.zurich_oscs1.parameters.freq')),
            'RF_instrument_amplitude_V':val(record,'.zurich_sigouts0_amplitudes0.parameters.value'),
            'demod3_frequency_Hz':val(record,'.zurich_demods3.parameters.freq'),
            'demod3_rate_Hz':val(record,'.zurich_demods3.parameters.rate'),
            'demod3_timeconstant_s':val(record,'.zurich_demods3.parameters.timeconstant'),
            'demod3_order':val(record,'.zurich_demods3.parameters.order'),
            'demod3_oscselect':val(record,'.zurich_demods3.parameters.oscselect'),
            'demod3_enabled':val(record,'.zurich_demods3.parameters.enable'),
            'MC_snapshot_mK':val(record,'.Triton.parameters.MC')*1000 if val(record,'.Triton.parameters.MC') is not None else None}


def drive_cfg(record):
    return {'gate_amp_at_instr_metadata_V':record['metadata'].get('gate_amp_at_instr'),
            'gate_drive_output_snapshot_on':val(record,'.zurich_sigouts1.parameters.on'),
            'gate_drive_osc1_snapshot_enable':val(record,'.zurich_sigouts1_enables1.parameters.value'),
            'gate_drive_osc1_snapshot_amplitude_V':val(record,'.zurich_sigouts1_amplitudes1.parameters.value'),
            'gate_drive_output_snapshot_range_V':val(record,'.zurich_sigouts1.parameters.range')}


def observed_tail(row):
    data=np.load(OUT/f'processed_{row["run_id"]}.npz');t=data['lag_s'];e=data['energy_connected']
    early=e[(t>=.0003)&(t<=.002)];late=e[(t>=.005)&(t<=.008)]
    on=row['on_burst_statistics']
    return {'early_0p3_to_2ms_mean':float(early.mean()),'late_5_to_8ms_mean':float(late.mean()),
            'early_minus_late_mean':float(early.mean()-late.mean()),'late_lag_scatter':float(late.std()),
            'third_to_first_coherent_amplitude_ratio':float(on[1]['coherent_amplitude_at_expected_drive_V']/on[0]['coherent_amplitude_at_expected_drive_V'])}


def main():
    results=json.loads((OUT/'results.json').read_text())
    assert len(results)==28 and {r['run_id'] for r in results}==set(range(1268,1296))
    inv=json.loads((ROOT/'inventory/detailed_inventory.json').read_text())['runs'];metadata={r['run_id']:r for r in inv}
    groups=[];tail={r['run_id']:observed_tail(r) for r in results}
    for label in sorted({tag(r) for r in results}):
        rows=[r for r in results if tag(r)==label]
        energy=[r['connected_energy_exp'] for r in rows]
        direct_good=[r['run_id'] for r in rows if any(not fit['flags'] for fit in r['direct_ringdown_windows'])]
        groups.append({'group':label,'run_ids':[r['run_id'] for r in rows],'run_count':len(rows),
                       'T_MC_snapshot_mK':stats([r['temperature_mK_snapshot'] for r in rows]),
                       'field_exp_gamma_Hz':stats([r['field_exp']['gamma_Hz'] for r in rows]),
                       'raw_energy_exp_gamma_Hz':stats([e['gamma_Hz'] for e in energy]),
                       'raw_energy_tail_amplitude':stats([e['amplitude'] for e in energy]),
                       'raw_energy_flagged_runs':sum(bool(e['flags']) for e in energy),
                       'observed_energy_tail':{key:stats([tail[r['run_id']][key] for r in rows]) for key in ('early_0p3_to_2ms_mean','late_5_to_8ms_mean','early_minus_late_mean','late_lag_scatter')},
                       'rate_summary_caveat':'Rate statistics include weak or boundary-limited fits and are descriptive; they are not intrinsic damping estimates. Extrapolated fitted energy amplitude can be degenerate with its offset.',
                       'asymmetric_component_gamma_Hz':stats([r['asymmetric_field_acf']['gamma_component_Hz'] for r in rows]),
                       'asymmetric_beta_Hz':stats([r['asymmetric_field_acf']['beta_Hz'] for r in rows]),
                       'asymmetric_parameter_bound_count':sum('Parameter bound active.' in r['asymmetric_field_acf']['flags'] for r in rows),
                       'band_energy_1500Hz_gamma_Hz':stats([r['band_energy_exp']['1500']['gamma_Hz'] for r in rows]),
                       'band_energy_5000Hz_gamma_Hz':stats([r['band_energy_exp']['5000']['gamma_Hz'] for r in rows]),
                       'direct_good_run_ids':direct_good,'direct_good_count':len(direct_good),
                       'direct_window_rate_ratio':stats([r['direct_window_rate_ratio'] for r in rows]),
                       'first_nominal_on_coherent_amplitude_V':stats([r['on_burst_statistics'][0]['coherent_amplitude_at_expected_drive_V'] for r in rows]),
                       'third_nominal_on_coherent_amplitude_V':stats([r['on_burst_statistics'][1]['coherent_amplitude_at_expected_drive_V'] for r in rows]),
                       'third_burst_unresolved_drive_count':sum('Nominal ON burst has no large coherent drive; ringup inference is unresolved.' in r['direct_ringup'][1]['flags'] for r in rows),
                       'third_burst_coherent_amplitude_below_10percent_of_first_run_ids':[r['run_id'] for r in rows if tail[r['run_id']]['third_to_first_coherent_amplitude_ratio']<.1],
                       'third_burst_flag_caveat':'The unresolved-drive flag compares coherent amplitude with total stationary RMS, not the uncertainty of a coherent tone. It does not by itself mean the drive is absent.',
                       'configuration':cfg(metadata[rows[0]['run_id']]),
                       'gate_drive_snapshot_states':[{'configuration':json.loads(configuration),'count':count} for configuration,count in collections.Counter(json.dumps(drive_cfg(metadata[r['run_id']]),sort_keys=True) for r in rows).items()],
                       'nominal_drive_label_caveat':'Group labels are experiment names. Metadata gate amplitude is zero and snapshots show 75 mV even for the 10 mV label. Neither establishes the executed force.'})
    # Compare the latest same-temperature/same-configuration spectrum with
    # physical-Hz PSDs obtained directly from measured time increments.
    reference=metadata[1266];refcfg=cfg(reference);mean=np.load(ROOT/'spectra/1266/means.npz');mapf=mean['f'];mapy=mean['no']
    anchor=reference['metadata'].get('freq_mech_corrected',reference['metadata']['center_freq']);relative=mapf-anchor
    configuration_checks=[]
    for r in results:
        current=cfg(metadata[r['run_id']]);differences={k:{'spectrum':refcfg[k],'trace':current[k]} for k in refcfg if refcfg[k]!=current[k]}
        configuration_checks.append({'trace_run_id':r['run_id'],'spectrum_run_id':1266,'exact_source_gate_demod_temperature_match':not differences,
                                     'differences':differences,'start_gap_min':(metadata[r['run_id']]['run_timestamp']-reference['run_timestamp'])/60,
                                     'scope':'Actual DC gates, metadata RF/drive frequencies, readout RF amplitude, demod3 and recorded MC. Gate-drive output enable is a distinct protocol state.',
                                     'gate_drive_snapshot_spectrum':drive_cfg(reference),'gate_drive_snapshot_trace':drive_cfg(metadata[r['run_id']]),
                                     'gate_drive_snapshot_differences':{k:{'spectrum':drive_cfg(reference)[k],'trace':drive_cfg(metadata[r['run_id']])[k]} for k in drive_cfg(reference) if drive_cfg(reference)[k]!=drive_cfg(metadata[r['run_id']])[k]}})
    comparisons=[];profiles=[]
    for group in groups:
        arrays=[np.load(OUT/f'processed_{rid}.npz') for rid in group['run_ids']]
        f=arrays[0]['PSD_frequency_Hz'];p=np.mean([np.interp(f,a['PSD_frequency_Hz'],a['PSD_V2_Hz']) for a in arrays],axis=0)
        candidates=[]
        for alpha in (.5,1.):
            x=alpha*relative;use=(np.abs(x)<4000);xx=x[use];yy=mapy[use];rr=np.interp(xx,f,p)
            # A constant offset and free gain accommodate independent PSD
            # magnitude-compression and electronics background conventions.
            scale=max(float(rr.max()),1e-300);matrix=np.c_[rr/scale,np.ones(len(rr))]
            coefficients=np.linalg.lstsq(matrix,yy,rcond=None)[0];prediction=matrix@coefficients
            rss=float(np.sum((yy-prediction)**2));tss=float(np.sum((yy-yy.mean())**2))
            pearson=float(np.corrcoef(yy,rr)[0,1]);candidates.append({'alpha':alpha,'fit_points':len(xx),
                'Pearson_shape_correlation':pearson,'shape_R2_with_free_gain_floor':1-rss/tss,
                'free_gain_scale':float(coefficients[0]/scale),'free_floor_W_Hz':float(coefficients[1]),
                'comparison_window_physical_Hz':[-4000,4000]})
        comparison={'trace_group':group['group'],'trace_run_ids':group['run_ids'],'reference_spectrum_run_id':1266,
                    'reference_spectrum_number':next(r['spectrum_number'] for r in json.loads((ROOT/'spectra/extraction_summary.json').read_text()) if r['run_id']==1266),
                    'reference_temperature_mK_snapshot':refcfg['MC_snapshot_mK'],'configuration_all_exact':all(c['exact_source_gate_demod_temperature_match'] for c in configuration_checks if c['trace_run_id'] in group['run_ids']),
                    'candidate_profiles':candidates,'preferred_shape_alpha':max(candidates,key=lambda c:c['shape_R2_with_free_gain_floor'])['alpha'],
                    'calibration_limit':'Shape comparison permits free gain/background and uses different acquisition times. It is independent axis evidence, not an absolute displacement or mode-temperature calibration.'}
        comparisons.append(comparison);profiles.append((group['group'],f,p))
        np.savez(OUT/f'group_{group["group"]}_curves.npz',PSD_frequency_Hz=f,PSD_V2_Hz=p,
                 lag_s=arrays[0]['lag_s'],mean_abs_field_g1=np.mean([abs(a['field_g1']) for a in arrays],axis=0),
                 mean_energy_connected=np.mean([a['energy_connected'] for a in arrays],axis=0))
    temperature_counts=collections.Counter(r['temperature_mK_snapshot'] for r in results)
    field_rates=[r['field_exp']['gamma_Hz'] for r in results];fmode=166393000.
    index=[{'run_id':r['run_id'],'MC_snapshot_mK':r['temperature_mK_snapshot'],'field_exp_gamma_Hz':r['field_exp']['gamma_Hz'],
            'asymmetric_component_gamma_Hz':r['asymmetric_field_acf']['gamma_component_Hz'],'asymmetric_beta_Hz':r['asymmetric_field_acf']['beta_Hz'],
            'energy_exp_gamma_Hz_provisional':r['connected_energy_exp']['gamma_Hz'],'energy_flags':r['connected_energy_exp']['flags'],
            'observed_energy_tail':tail[r['run_id']],
            'direct_window_gamma_range_Hz':[min(d['gamma_Hz'] for d in r['direct_ringdown_windows']),max(d['gamma_Hz'] for d in r['direct_ringdown_windows'])],
            'direct_valid':any(not d['flags'] for d in r['direct_ringdown_windows']),
            'overview_png':str(OUT/f'overview_{r["run_id"]}.png'),'overview_pdf':str(OUT/f'overview_{r["run_id"]}.pdf'),
            'direct_png':str(OUT/f'direct_{r["run_id"]}.png')} for r in results]
    selected=[1268,1270,1277,1286,1290,1295]
    summary={'database_scope':'Only CD11_D7_C1_part3.db, March 21-24, 2025; summaries use cached trace arrays only.',
             'run_count':28,'run_ids':[r['run_id'] for r in results],
             'temperature_readings':[{'T_MC_snapshot_mK':float(T),'count':n} for T,n in temperature_counts.items()],
             'temperature_limit':'All 28 snapshots read 35.6766 mK. There is no independent March minute-grid log and no temperature-series ringdown comparison.',
             'sampling_Hz':stats([r['sampling_Hz'] for r in results]),
             'samples_per_quadrature':stats([r['samples_per_quadrature'] for r in results]),
             'undriven_definition':'Middle saved burst, .05-.95s; separate x/y/burst-time streams verified, no correlation across triggered boundaries.',
             'groups':groups,'records':index,'frequency_coordinate_comparison':comparisons,
             'configuration_match_checks_to_spectrum1266':configuration_checks,
             'decay_Q_limits':{'frequency_reference_Hz':fmode,'formula':'Q_equivalent=f_mode/(2*Gamma_Hz)',
                               'field_exp_equivalent_Q_range':[fmode/(2*max(field_rates)),fmode/(2*min(field_rates))],
                               'field_exp_Q_caveat':'Descriptive field coherence Q only; frequency wandering/asymmetric dephasing can dominate it.',
                               'intrinsic_energy_Q_established':False,'direct_ringdown_Q_established':False,
                               'raw_energy_flagged_records':sum(bool(r['connected_energy_exp']['flags']) for r in results),
                               'raw_energy_tail_amplitude':stats([r['connected_energy_exp']['amplitude'] for r in results]),
                               'observed_energy_early_minus_late_mean':stats([tail[r['run_id']]['early_minus_late_mean'] for r in results]),
                               'observed_energy_late_scatter':stats([tail[r['run_id']]['late_lag_scatter'] for r in results]),
                               'energy_fit_amplitude_caveat':'Fit amplitude is extrapolated to zero lag and can be degenerate with a fitted offset or a 100 ms boundary time constant. Use measured tail diagnostics, not this amplitude alone.',
                               'direct_clean_records':sum(any(not d['flags'] for d in r['direct_ringdown_windows']) for r in results),
                               'limitation':'Raw connected energy tails are small and noisy, often hit fit bounds; filtered energy depends on bandwidth. No firm intrinsic damping or intrinsic Q is established.'},
             'conclusions':['Field correlation decays faster than any single intrinsic-damping interpretation would justify; asymmetric broadening and frequency wandering remain relevant.',
                            'All raw energy/direct rates remain descriptive. Do not present a low noisy energy rate as a precise mechanical quality factor.',
                            'Third nominal ON bursts can be measured OFF; experiment labels and stored zero gate amplitude do not prove physical force calibration.',
                            'Use exact configuration and measured time sampling when comparing FFT axis candidates; saved spectral absolute frequency requires the +1kHz carrier correction.'],
             'selected_overview_paths':[str(OUT/f'overview_{rid}.png') for rid in selected],
             'selected_direct_paths':[str(OUT/f'direct_{rid}.png') for rid in (1268,1286)],
             'checks':{'all28_records_accounted':True,'all_separate_xy_coordinates_verified':all(r['checks']['separate_xy_burst_time_coordinates_equal'] for r in results),
                       'all_recorded_temperature_equal':len(temperature_counts)==1,
                       'all_figures_present':all((OUT/f'overview_{r["run_id"]}.png').exists() and (OUT/f'direct_{r["run_id"]}.png').exists() for r in results),
                       'PSD_variance_ratio':stats([r['checks']['PSD_variance_ratio'] for r in results])}}
    dump(OUT/'summary.json',summary)
    plot_comparison(summary,relative,mapy,profiles)
    plot_energy_detail(results)
    contact_sheet(results)
    print('GROUPS',[(g['group'],g['run_count'],g['field_exp_gamma_Hz'],g['raw_energy_flagged_runs'],g['direct_good_count']) for g in groups])
    print('AXIS',comparisons)
    print('Q_LIMITS',summary['decay_Q_limits'])


def plot_comparison(summary,relative,mapy,profiles):
    fig,axes=plt.subplots(1,2,figsize=(12,4.8))
    for ax,(label,f,p),comparison in zip(axes,profiles,summary['frequency_coordinate_comparison']):
        select=np.abs(f)<5000;floor=np.median(p[(abs(f)>7000)&(abs(f)<14000)]);height=max(p[select])-floor
        ax.plot(f,(p-floor)/height,lw=1,color='#294f68',label=f'Raw off PSD group {label}')
        for alpha,color in ((.5,'#b07239'),(1.,'#648365')):
            x=alpha*relative;selectmap=abs(x)<5000;mfloor=np.median(mapy[abs(x)>6000]);mh=max(mapy[selectmap])-mfloor
            ax.plot(x,(mapy-mfloor)/mh,lw=1.2,color=color,label=f'run_id=1266, alpha={alpha:g}')
        label_text='10 mV name, runs 1268-1285' if label=='10mV_label' else '75 mV name, runs 1286-1295'
        ax.set(xlim=(-4000,4000),xlabel='Physical demod offset candidate (Hz)',ylabel='Profile after constant background/gain normalization',title=label_text+' | MC=35.6766 mK')
        ax.grid(alpha=.15);ax.legend(fontsize=7)
    fig.text(.07,.025,'Same recorded gates/source/demod configuration checked explicitly; raw trace frequency follows measured dt. Different acquisition times and profile drift limit calibration.',fontsize=8)
    fig.subplots_adjust(left=.07,right=.98,bottom=.18,top=.89,wspace=.28);fig.savefig(OUT/'frequency_axis_comparison.png',dpi=160);fig.savefig(OUT/'frequency_axis_comparison.pdf');plt.close(fig)


def plot_energy_detail(results):
    chosen=[r for r in results if r['run_id'] in (1268,1286)]
    fig,axes=plt.subplots(1,2,figsize=(12,4.8))
    for ax,row in zip(axes,chosen):
        data=np.load(OUT/f'processed_{row["run_id"]}.npz');t=data['lag_s'];energy=data['energy_connected'];q=row['connected_energy_exp']
        ax.plot(t*1000,energy,lw=.8,color='#294f68',label='Raw connected energy ACF')
        ax.plot(t*1000,q['amplitude']*np.exp(-t/(q['tau_ms']/1000))+q['offset'],ls='--',lw=1.2,color='#b07239',label=f'Provisional exp: Gamma={q["gamma_Hz"]:.1f} Hz')
        ax.axhline(0,lw=.6,color='#888888');ax.set(xlim=(.1,8),ylim=(-.015,.035),xlabel='Lag (ms)',ylabel='Connected energy ACF, normalized at zero lag',title=f'run_id={row["run_id"]} | MC={row["temperature_mK_snapshot"]:.4f} mK')
        ax.grid(alpha=.15);ax.legend(fontsize=8)
    fig.text(.07,.025,'Small connected tails are comparable to correlation scatter. Fit windows, finite acquisition, drift and filtering prevent an intrinsic damping/Q claim.',fontsize=8)
    fig.subplots_adjust(left=.07,right=.98,bottom=.18,top=.89,wspace=.28);fig.savefig(OUT/'energy_tail_detail.png',dpi=160);fig.savefig(OUT/'energy_tail_detail.pdf');plt.close(fig)


def contact_sheet(results):
    fig,axes=plt.subplots(7,4,figsize=(20,21))
    for ax,r in zip(axes.flat,results):
        ax.imshow(plt.imread(OUT/f'overview_{r["run_id"]}.png'));ax.set_title(f'run_id={r["run_id"]}',fontsize=9,pad=1);ax.axis('off')
    fig.subplots_adjust(left=.01,right=.99,bottom=.01,top=.985,wspace=.03,hspace=.10);fig.savefig(OUT/'contact_sheet.png',dpi=110);plt.close(fig)


if __name__=='__main__':
    main()
