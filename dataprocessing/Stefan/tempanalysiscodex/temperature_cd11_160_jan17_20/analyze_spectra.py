"""All-frame thermal fits for the independent17-20 January2025 series."""
import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
import csv
import json
from pathlib import Path
import time

import numpy as np
from local_fits import pooled_fit,ProjectedShape,background,lorentzian

ROOT=Path(__file__).resolve().parent
VERSION='local_quadratic_savedaxis1500_allframes_v1'


def read(path):return json.loads(Path(path).read_text(encoding='utf-8'))


def write(path,obj):Path(path).write_text(json.dumps(obj,indent=2,allow_nan=False),encoding='utf-8')


def analyze_one(record):
    rid=record['run_id'];folder=ROOT/'spectra'/str(rid);destination=folder/'analysis.json'
    if destination.exists() and read(destination).get('analysis_version')==VERSION:
        return read(destination)
    start=time.monotonic();e=read(folder/'extraction.json');q=np.load(folder/'means.npz')
    anchor=e['metadata']['freq_rf_']+e['metadata']['rlc_freq'];f=q['f']-anchor
    y=np.asarray(np.load(folder/'psd_saved.npy'),float)
    assert len(y)==e['undriven_frames'] and e['driven_frames']==0
    pooled=pooled_fit(f,y);estimator=ProjectedShape(f,pooled)
    signed=np.full(len(y),np.nan);centres=np.full(len(y),np.nan);widths=np.full(len(y),np.nan)
    crossfits=[]
    for first in range(0,len(y),40):
        ids=np.arange(first,min(first+40,len(y)))
        for parity in (0,1):
            held=ids[ids%2==parity];train=ids[ids%2!=parity]
            trained=estimator.fit(y[train].mean(axis=0))
            signed[held]=estimator.fixed_areas(y[held],trained)
            centres[held]=trained['centre_Hz'];widths[held]=trained['gamma_HWHM_Hz']
            crossfits.append({'block_start':first,'held_parity':parity,'training_frames':len(train),
                              'centre_Hz':trained['centre_Hz'],'gamma_HWHM_Hz':trained['gamma_HWHM_Hz'],
                              'mean_signed_area_W':float(signed[held].mean()),'flags':trained['quality_flags']})
    assert np.all(np.isfinite(signed))
    blocks=np.array([signed[i:i+40].mean() for i in range(0,len(y),40)])
    primary=float(signed.mean());sem=float(np.std(blocks,ddof=1)/np.sqrt(len(blocks)))
    free=[]
    for row in y:free.append(estimator.fit(row))
    shifted=np.array([np.interp(f+centres[i]-pooled['centre_Hz'],f,row,left=np.nan,right=np.nan) for i,row in enumerate(y)])
    mean_shifted=np.nanmean(shifted,axis=0);common=np.all(np.isfinite(shifted),axis=0)
    shiftedfit=pooled_fit(f[common],mean_shifted[common],hint=pooled['centre_Hz'])
    alternatives=[]
    for halfwidth,degree in ((1000.,2),(2000.,2),(1500.,1),(1000.,0)):
        a=pooled_fit(f,y,hint=pooled['centre_Hz'],halfwidth=halfwidth,degree=degree)
        a['method']=f'background degree{degree}, +/-{halfwidth:g}savedHz';alternatives.append(a)
    use=(f>=pooled['centre_Hz']-5*pooled['gamma_HWHM_Hz'])&(f<=pooled['centre_Hz']+5*pooled['gamma_HWHM_Hz'])
    df=np.gradient(f);fraction=float(np.sum(lorentzian(f[use],pooled)*df[use])/pooled['area_W'])
    direct=float(np.sum((q['no'][use]-background(f[use],pooled))*df[use])/fraction)
    np.savez_compressed(folder/'thermal_fits.npz',f_saved_offset_Hz=f,mean_W_Hz=q['no'],shifted_mean_W_Hz=mean_shifted,
                        signed_slice_area_W=signed,independent_centres_Hz=centres,independent_widths_Hz=widths,
                        block_mean_area_W=blocks,free_slice_area_W=np.array([r['area_W'] for r in free]),
                        free_slice_gamma_Hz=np.array([r['gamma_HWHM_Hz'] for r in free]),
                        free_slice_centre_Hz=np.array([r['centre_Hz'] for r in free]))
    write(folder/'slice_fits.json',free)
    flags=['No MC plate temperature is assigned without its dated log.',
           'Saved absolute-frequency convention differs from the earlier series; physical frequency scaling remains conditional.',
           'Saved time increment is8 times nominal4.772s; heatmaps use frame index.',
           'Mechanical drive is disabled; no same-run driven amplitude calibration.']
    if '10mvsource' in record['experiment'].lower():flags.append('10mV-source name disagrees with recorded20mV source setting; retain as review point.')
    out={'analysis_version':VERSION,'spectrum_number':e['spectrum_number'],'run_id':rid,
         'present':True,'start_local':e['start_local'],'end_local':e['end_local'],
         'undriven_frames':len(y),'saved_frequency_bins':len(f),'frequency_anchor_Hz':float(anchor),
         'frequency_scale_primary':1.,'frequency_scale_status':'Saved-axis reporting; physical factor1 is not independently calibrated. Factor0.5 scales all areas/linewidths by0.5 and doublesQ.',
         'pooled_fit':pooled,'primary_area_W_savedaxis':primary,'area_block_SEM_W_savedaxis':sem,
         'area_slice_SD_W_savedaxis':float(np.std(signed,ddof=1)),
         'free_slice_mean_area_W_savedaxis':float(np.mean([r['area_W'] for r in free])),
         'free_slice_area_SD_W_savedaxis':float(np.std([r['area_W'] for r in free],ddof=1)),
         'negative_signed_slices':int(np.sum(signed<0)),
         'free_fit_bound_or_limit_slices':sum(bool(r['quality_flags']) for r in free),
         'shifted_fit':shiftedfit,'background_alternatives':alternatives,
         'window_area_W_savedaxis':direct,'window_retained_Lorentzian_fraction':fraction,
         'crossfits':crossfits,'Q_spectral_if_frequency_factor1':float((anchor+pooled['centre_Hz'])/(2*pooled['gamma_HWHM_Hz'])),
         'Q_spectral_if_frequency_factor0p5':float((anchor+.5*pooled['centre_Hz'])/pooled['gamma_HWHM_Hz']),
         'stored_area_under_lorentzian':e['metadata'].get('area_under_lorentzian'),
         'stored_area_under_lorentzian_scaled_by_slope':e['metadata'].get('area_under_lorentzian_scaled_by_slope'),
         'stored_slope':e['metadata'].get('slope'),
         'drive_enabled_recorded':e['metadata'].get('self_sigout1_amp1_enabled_param'),
         'quality_flags':flags,'analysis_seconds':round(time.monotonic()-start,3)}
    write(destination,out)
    return out


def assemble(results):
    by_id={r['run_id']:r for r in results};inv=read(ROOT/'inventory/inventory_summary.json')
    cal=read(ROOT/'conductance/calibrations.json')['calibrations']
    temps={r['run_id']:r for r in read(ROOT/'temperature/per_run_temperatures.json')}
    rows=[]
    for s in inv['spectra']:
        rid=s['run_id']
        if not s['present']:
            rows.append({'spectrum_number':s['spectrum_number'],'run_id':rid,'present':False,
                         'start_local':s['start_local'],'status':'empty','T_mean_mK':temps[rid]['T_mean_mK']});continue
        r=by_id[rid];c=cal[str(rid)];t=temps[rid];slope=c['local_slope']
        A=r['primary_area_W_savedaxis'];inv_slope=slope.get('inverse_slope_squared_primary_V2_per_S2') if slope else None
        r.update(T_mean_mK=t['T_mean_mK'],T_start_mK=t['T_start_mK'],T_min_mK=t['T_min_mK'],T_max_mK=t['T_max_mK'],
                 temperature_status=t['temperature_status'],conductance_run_id=c['conductance_run_id'],
                 temperature_statistic=t.get('acquisition_stats',{}).get('temperature_statistic'),
                 temperature_flags=t.get('acquisition_stats',{}).get('flags',[]),
                 plate_stable_with_20min_lookback=t.get('acquisition_stats',{}).get('plate_stable_with_20min_lookback',False),
                 valid_temperature_acquisition_endpoint=t['valid_completion_endpoint'],
                 CB_scaled_area_W_V2_S2=A*inv_slope if inv_slope else None,
                 CB_scaled_SEM_W_V2_S2=r['area_block_SEM_W_savedaxis']*inv_slope if inv_slope else None,
                 calibration_match_eligible=c['calibration_match_eligible'],
                 normalization_eligible_with_temperature=c.get('normalization_eligible_with_temperature',False),
                 source_amplitude_ambiguity=('10mvsource' in s['experiment'].lower()))
        if inv_slope:
            areas=[A]+[p['area_W'] for p in r['background_alternatives'] if p['background_degree']==2]
            r['CB_slope_model_range']=[A*slope['inverse_slope_squared_min_V2_per_S2'],A*slope['inverse_slope_squared_max_V2_per_S2']]
            r['CB_background_model_range']=[min(areas)*inv_slope,max(areas)*inv_slope]
        if t['T_mean_mK'] is not None:r['quality_flags']=[f for f in r['quality_flags'] if f!='No MC plate temperature is assigned without its dated log.']
        write(ROOT/'spectra'/str(rid)/'analysis.json',r);rows.append(r)
    write(ROOT/'spectra/analysis_summary.json',rows)
    populated=[r for r in rows if r['present']]
    fieldnames=['spectrum_number','run_id','present','start_local','T_mean_mK','T_min_mK','T_max_mK',
                'temperature_statistic','temperature_flags','plate_stable_with_20min_lookback','valid_temperature_acquisition_endpoint',
                'undriven_frames','conductance_run_id','primary_area_W_savedaxis','area_block_SEM_W_savedaxis',
                'CB_scaled_area_W_V2_S2','CB_scaled_SEM_W_V2_S2','Q_spectral_if_frequency_factor1',
                'Q_spectral_if_frequency_factor0p5','source_amplitude_ambiguity']
    with (ROOT/'thermal_area_summary.csv').open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=fieldnames,extrasaction='ignore');writer.writeheader();writer.writerows(rows)
    summary={'database':inv['database'],'date_range':'2025-01-17 through2025-01-20',
             'candidate_maps':len(rows),'populated_maps':len(populated),'empty_maps':len(rows)-len(populated),
             'total_frames_fitted':sum(r['undriven_frames'] for r in populated),
             'area_range_pW_savedaxis':[min(r['primary_area_W_savedaxis'] for r in populated)*1e12,max(r['primary_area_W_savedaxis'] for r in populated)*1e12],
             'HWHM_range_saved_Hz':[min(r['pooled_fit']['gamma_HWHM_Hz'] for r in populated),max(r['pooled_fit']['gamma_HWHM_Hz'] for r in populated)],
             'CB_scaled_range_nW_V2_S2':[min(r['CB_scaled_area_W_V2_S2'] for r in populated if r['CB_scaled_area_W_V2_S2'] is not None)*1e9,max(r['CB_scaled_area_W_V2_S2'] for r in populated if r['CB_scaled_area_W_V2_S2'] is not None)*1e9],
             'temperature_assigned_maps':sum(r['T_mean_mK'] is not None for r in populated),
             'same_run_driven_calibrations':0,'ringupdown_runs_in_date_window':len(inv['ringupdown']),
             'source_amplitude_review_run_ids':[r['run_id'] for r in populated if r['source_amplitude_ambiguity']],
             'no_temperature_or_SNR_exclusions':True,'physical_frequency_scale_independently_validated':False,
             'all_saved_bins_retained_for_maps':True,'all_valid_undriven_slices_fit_and_average':True}
    write(ROOT/'analysis_overview.json',summary)
    print(json.dumps(summary,indent=2),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--workers',type=int,default=3)
    parser.add_argument('--refresh-links-only',action='store_true');args=parser.parse_args()
    records=read(ROOT/'inventory/inventory_summary.json')['spectra']
    if args.refresh_links_only:
        results=[read(ROOT/'spectra'/str(r['run_id'])/'analysis.json') for r in records if r['present']]
    else:
        results=[]
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            futures={pool.submit(analyze_one,r):r['run_id'] for r in records if r['present']}
            for future in as_completed(futures):
                r=future.result();results.append(r)
                print('FITTED',r['run_id'],'frames',r['undriven_frames'],'gamma',round(r['pooled_fit']['gamma_HWHM_Hz'],2),
                      'area_pW',round(r['primary_area_W_savedaxis']*1e12,4),'seconds',r['analysis_seconds'],flush=True)
    assemble(results)


if __name__=='__main__':main()
