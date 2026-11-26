"""March asymmetric spectra: signed data integrals are the primary power estimate."""
import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
import csv
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter1d

from integrals import make_estimator,measure,validation
from asymmetric_model import fit_asymmetric,band_fraction,spectrum

VERSION='signed_sideband_integrals_crossfit_v1'


def read(path):
    return json.loads(Path(path).read_text(encoding='utf-8'))


def write(path,obj):
    Path(path).write_text(json.dumps(obj,indent=2,allow_nan=False),encoding='utf-8')


def windows(f,y,factor=1.):
    df=float(np.median(np.diff(f)));span=float(np.ptp(f))
    smooth=gaussian_filter1d(np.asarray(y,float),max(.7,80./df))
    peak=float(f[np.argmax(smooth)])
    left=peak-f[0];right=f[-1]-peak
    # Conservative, broad intervals; no height/SNR threshold or Lorentzian width.
    lw=min(.55*span*factor,.88*left)
    rw=min(.20*span*factor,.75*right)
    guard_left=min(.025*span,.04*left)
    guard_right=min(.025*span,.05*right)
    lo,hi=peak-lw,peak+rw
    if lw<5*df:lo=float(f[0])
    if rw<5*df:hi=float(f[-1])
    bands=[(float(f[0]),float(lo-guard_left)),(float(hi+guard_right),float(f[-1]))]
    return (float(lo),float(hi)),bands,peak


def estimator(f,interval,bands,degree):
    bracketed=interval[0]>f[0] and interval[1]<f[-1]
    return make_estimator(f,interval,bands,degree=degree,require_bracketing=bracketed)


def analyze_one(folder_string,item):
    folder=Path(folder_string);rid=item['run_id'];dest=folder/'spectra'/str(rid)
    cached=dest/'area_analysis.json'
    if cached.exists() and read(cached).get('analysis_version')==VERSION:return read(cached)
    e=read(dest/'extraction.json');q=np.load(dest/'means.npz');m=e['metadata']
    anchor=m.get('center_freq',m.get('freq_mech_corrected'))
    if anchor is None:raise ValueError(f'Frequency anchor unavailable for {rid}')
    f=q['f']-anchor;y=np.load(dest/'psd_saved.npy',mmap_mode='r')
    no=e['undriven_frames'];y=y[:no]
    if no<2:raise ValueError(f'Not enough saved frames in spectrum {rid}')
    signed=np.full(no,np.nan);cross=[]
    # Use independent frames to locate the window; all frames enter signed power.
    for parity in (0,1):
        held=np.arange(no)[np.arange(no)%2==parity];train=np.arange(no)[np.arange(no)%2!=parity]
        interval,bands,peak=windows(f,np.asarray(y[train]).mean(axis=0))
        est=estimator(f,interval,bands,degree=0)
        measured,arrays=measure(est,np.asarray(y[held]))
        signed[held]=arrays['frame_integrals']
        cross.append({'held_parity':parity,'training_frames':len(train),'held_frames':len(held),
                      'peak_saved_offset_Hz':peak,'signal_interval_Hz':list(interval),
                      'background_sidebands_Hz':bands,'held_mean_area_W_savedaxis':measured['mean_area']})
    assert np.all(np.isfinite(signed))
    mean=np.asarray(y.mean(axis=0,dtype=np.float64));interval,bands,peak=windows(f,mean)
    est=estimator(f,interval,bands,degree=0);pooled,arr=measure(est,y)
    blocks=np.array([signed[i:i+40].mean() for i in range(0,no,40)])
    sem=float(np.std(blocks,ddof=1)/np.sqrt(len(blocks))) if len(blocks)>1 else float(np.std(signed,ddof=1)/np.sqrt(no))
    alternatives=[]
    for factor,degree in [(0.8,0),(1.1,0),(1.,1),(1.,2)]:
        win,sides,pk=windows(f,mean,factor)
        alt,_=measure(estimator(f,win,sides,degree=degree),y)
        alternatives.append({'window_factor':factor,'background_degree':degree,'area_W_savedaxis':alt['mean_area'],
                             'signal_interval_Hz':list(win),'sidebands_Hz':sides,'minimum_background':alt['minimum_fitted_background']})
    model=None;model_error=None
    try:
        model=fit_asymmetric(f,arr['background_subtracted_mean'],centre_hint_Hz=peak,
                             gamma_hint_Hz=max(np.median(np.diff(f)),300.),
                             gamma_bounds_Hz=(max(1.,.35*np.median(np.diff(f))),.3*np.ptp(f)),
                             beta_bounds_Hz=(-.45*np.ptp(f),.45*np.ptp(f)))
        fraction=band_fraction(interval[0],interval[1],model['f0_Hz'],model['beta_Hz'],model['gamma_HWHM_Hz'])
        model['primary_window_fraction']=fraction
        model['model_area_in_primary_window']=model['area']*fraction
        model['full_area_over_direct_area']=model['area']/float(signed.mean()) if signed.mean()!=0 else None
        model['primary_window_tail_corrected_data_area']=float(signed.mean()/fraction) if fraction>0 else None
    except Exception as exc:model_error=str(exc)
    sigma=max(1.,80./np.median(np.diff(f)));smoothed=gaussian_filter1d(mean,sigma)
    drift_peak=np.array([f[np.argmax(gaussian_filter1d(np.asarray(row),sigma))] for row in y])
    flags=[]
    band_edge=interval[0]<=f[0] or interval[1]>=f[-1] or any(c['signal_interval_Hz'][0]<=f[0] or c['signal_interval_Hz'][1]>=f[-1] for c in cross)
    if band_edge:flags.append('Peak at saved-band edge: only one-sided-background finite integral available; exclude from primary scaling')
    if m.get('self_sigout1_amp1_enabled_param')==1:
        flags.append('Mechanical gate output recorded enabled: coherent drive/thermal contamination; exclude from primary thermal scaling')
    if pooled['minimum_fitted_background']<0:flags.append('Background model becomes negative')
    if model and model['primary_window_fraction']<.9:flags.append('Model indicates over 10% area outside direct-integration window')
    if model and model['measured_band_fraction']<.9:flags.append('Model indicates over 10% area outside saved frequency band')
    if any('bound' in x for x in (model or {}).get('flags',[])):flags.append('Asymmetric model has a fit-bound flag')
    np.savez_compressed(dest/'area_arrays.npz',**arr,signed_crossfit_integrals_W=signed,
                        crossfit_block_mean_W=blocks,slice_peak_saved_offset_Hz=drift_peak)
    out={'analysis_version':VERSION,'spectrum_number':item['spectrum_number'],'run_id':rid,'present':True,
         'start_local':e['start_local'],'end_local':e.get('end_local'),'undriven_frames':no,
         'saved_frequency_bins':len(f),'frequency_anchor_Hz':anchor,'saved_df_Hz':float(np.median(np.diff(f))),
         'frequency_scale_primary':1.,'frequency_scale_status':'Saved-offset axis pending independent raw-trace comparison. A physical scale factor alpha multiplies areas, beta and widths.',
         'primary_area_W_savedaxis':float(signed.mean()),'area_block_SEM_W_savedaxis':sem,
         'area_slice_SD_W_savedaxis':float(np.std(signed,ddof=1)),
         'negative_signed_slices':int(sum(signed<0)),'crossfits':cross,'pooled_data_integral':pooled,
         'band_edge_integral':bool(band_edge),
         'background_and_window_alternatives':alternatives,'asymmetric_model':model,'model_error':model_error,
         'coherent_drive_enabled_recorded':m.get('self_sigout1_amp1_enabled_param'),
         'saved_peak_offset_Hz':peak,'recorded_mode_frequency_Hz':anchor,
         'all_saved_frames_used':True,'method':'Signed measured-bin integral; constant background from off-peak sidebands; independently located broad window; no single-Lorentzian area.',
         'quality_flags':flags}
    write(cached,out)
    return out


def assemble(folder,results):
    inv=read(folder/'inventory/inventory_summary.json');cal=read(folder/'conductance/calibrations.json')['calibrations']
    temps={r['run_id']:r for r in read(folder/'temperature/per_run_temperatures.json')}
    by_id={r['run_id']:r for r in results};rows=[]
    for item in inv['spectra']:
        rid=item['run_id'];t=temps[rid]
        if not item['present']:
            rows.append({'run_id':rid,'spectrum_number':item['spectrum_number'],'present':False,
                         'T_for_plot_mK':t['T_for_plot_mK'],'start_local':item['start_local']});continue
        r=by_id[rid];c=cal[str(rid)];s=c.get('local_slope') or {};invs=s.get('inverse_slope_squared_primary_V2_per_S2')
        A=r['primary_area_W_savedaxis'];C=A*invs if invs is not None else None
        r.update(T_for_plot_mK=t['T_for_plot_mK'],temperature_source=t['temperature_source'],
                 T_snapshot_MC_mK=t['T_snapshot_MC_mK'],T_saved_MC_mK=t['T_saved_MC_mK'],
                 T_named_mK=t['T_named_mK'],T_min_mK=t['T_min_mK'],T_max_mK=t['T_max_mK'],
                 temperature_flags=t['flags'],conductance_run_id=c['conductance_run_id'],
                 CB_scaled_area_W_V2_S2=C,CB_scaled_SEM_W_V2_S2=r['area_block_SEM_W_savedaxis']*invs if invs is not None else None,
                 CB_calibration_fresh_by_configuration=c['calibration_match_eligible'])
        r['temperature_matches_CB_start']=False
        tc=temps.get(c['conductance_run_id'])
        if tc and t['T_start_mK'] is not None and tc['T_start_mK'] is not None:
            r['temperature_matches_CB_start']=abs(t['T_start_mK']-tc['T_start_mK'])<=max(3.,.03*t['T_start_mK'])
        r['primary_thermal_eligible']=r['coherent_drive_enabled_recorded']!=1 and C is not None and not r.get('band_edge_integral',False)
        r['strict_fresh_CB_eligible']=bool(r['primary_thermal_eligible'] and c['calibration_match_eligible'] and r['temperature_matches_CB_start'])
        if invs is not None:
            r['CB_slope_model_range']=sorted([A*s['inverse_slope_squared_min_V2_per_S2'],A*s['inverse_slope_squared_max_V2_per_S2']])
            alternatives=[A]+[v['area_W_savedaxis'] for v in r['background_and_window_alternatives']]
            r['CB_background_window_range']=[min(alternatives)*invs,max(alternatives)*invs]
        else:r['CB_slope_model_range']=r['CB_background_window_range']=None
        complex_d=c.get('ordinary_complex_voltage_derivative')
        r['ordinary_voltage_slope_corrected_area']=A/complex_d['abs_complex_derivative_V_per_V']**2 if complex_d and complex_d['valid'] and complex_d['abs_complex_derivative_V_per_V']>0 else None
        write(folder/'spectra'/str(rid)/'area_analysis.json',r);rows.append(r)
    write(folder/'spectra/area_analysis_summary.json',rows)
    keys=['spectrum_number','run_id','present','start_local','T_for_plot_mK','temperature_source','T_snapshot_MC_mK','T_saved_MC_mK','T_named_mK',
          'undriven_frames','saved_frequency_bins','primary_area_W_savedaxis','area_block_SEM_W_savedaxis',
          'conductance_run_id','CB_scaled_area_W_V2_S2','CB_scaled_SEM_W_V2_S2','ordinary_voltage_slope_corrected_area',
          'CB_calibration_fresh_by_configuration','temperature_matches_CB_start','coherent_drive_enabled_recorded','strict_fresh_CB_eligible','primary_thermal_eligible']
    with (folder/'thermal_area_summary.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=keys,extrasaction='ignore');w.writeheader();w.writerows(rows)
    write(folder/'area_validation.json',{'synthetic_integral_check':validation(),
          'maps':sum(r['present'] for r in rows),'all_frames_used':True,
          'frames':sum(r.get('undriven_frames',0) for r in rows),
          'no_single_Lorentzian_thermal_area':True})
    print('ASSEMBLED',folder.name,'populated',sum(r['present'] for r in rows),
          'strict fresh',sum(r.get('strict_fresh_CB_eligible',False) for r in rows),
          'recorded drive-on',sum(r.get('coherent_drive_enabled_recorded')==1 for r in rows),flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('folder',type=Path);p.add_argument('--workers',type=int,default=2)
    p.add_argument('--refresh-links-only',action='store_true');args=p.parse_args();folder=args.folder.resolve()
    items=read(folder/'inventory/inventory_summary.json')['spectra'];results=[]
    if args.refresh_links_only:
        results=[read(folder/'spectra'/str(r['run_id'])/'area_analysis.json') for r in items if r['present']]
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            fs={pool.submit(analyze_one,str(folder),item):item['run_id'] for item in items if item['present']}
            for future in as_completed(fs):
                r=future.result();results.append(r)
                print('INTEGRATED',r['run_id'],'frames',r['undriven_frames'],'A(pW)',round(r['primary_area_W_savedaxis']*1e12,4),
                      'beta',round(r['asymmetric_model']['beta_Hz'],1) if r['asymmetric_model'] else None,flush=True)
    assemble(folder,results)


if __name__=='__main__':main()
