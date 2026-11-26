"""Read-only final audit of March caches; no database access or cache mutation."""
import json
from pathlib import Path

import numpy as np

ROOT=Path(__file__).resolve().parent.parent
DEST=Path(__file__).resolve().parent/'final_numerical_audit.json'
CHANNELS=(1,2,3,4,5,7)


def read(path):
    return json.loads(path.read_text(encoding='utf-8'))


def snapshot(record,ch):
    values=[v for k,v in record.get('snapshot_values',{}).items() if k.endswith(f'.ch{ch:02d}.parameters.dc_constant_V')]
    return values[0] if len(values)==1 else None


def measured(record,ch):
    value=record.get('metadata',{}).get(f'qdac_ch{ch:02d}_dc_constant_V')
    return value if value is not None else snapshot(record,ch)


def outer_match(a,b,prefer_metadata):
    get=measured if prefer_metadata else snapshot
    return all(get(a,ch) is None or get(b,ch) is None or abs(get(a,ch)-get(b,ch))<=5e-6 for ch in CHANNELS)


def source_frequency(record):
    for key in ('freq_rf_','probe_freq'):
        value=record.get('metadata',{}).get(key)
        if value is not None:return value,'numeric_metadata'
    values=[v for k,v in record.get('snapshot_values',{}).items() if k.endswith('.zurich_oscs0.parameters.freq')]
    return (values[0],'snapshot') if len(values)==1 else (None,'unavailable')


def dataset(name):
    folder=ROOT/name;inventory=read(folder/'inventory/detailed_inventory.json')['runs'];md={r['run_id']:r for r in inventory}
    cal=read(folder/'conductance/calibrations.json')['calibrations'];rows=[r for r in read(folder/'spectra/area_analysis_summary.json') if r['present']]
    scaling=read(folder/'temperature/scaling/scaling_audit.json');discrepancies=[];missing=[];flips=[];frequency_review=[]
    for rid,c in cal.items():
        r=md[int(rid)];cb=md.get(c.get('conductance_run_id'))
        for source,record in [('spectrum',r),('preceding_CB',cb)]:
            if record is None:continue
            for ch in CHANNELS:
                value=record.get('metadata',{}).get(f'qdac_ch{ch:02d}_dc_constant_V');snap=snapshot(record,ch)
                if value is None:missing.append({'spectrum_run_id':int(rid),'source':source,'run_id':record['run_id'],'channel':ch})
                elif snap is not None and abs(value-snap)>5e-6:discrepancies.append({'spectrum_run_id':int(rid),'source':source,'run_id':record['run_id'],'channel':ch,'metadata_V':value,'snapshot_V':snap})
        if cb and cb.get('saved_data_present'):
            old=outer_match(r,cb,False);new=outer_match(r,cb,True)
            if old!=new:flips.append({'run_id':int(rid),'CB_run_id':cb['run_id'],'snapshot_match':old,'metadata_preferred_match':new})
            if c.get('calibration_match_eligible'):
                fs,source_s=source_frequency(r);fc,source_c=source_frequency(cb)
                if fs is None or fc is None or abs(fs-fc)>1:
                    frequency_review.append({'run_id':int(rid),'CB_run_id':cb['run_id'],'spectrum_source_Hz':fs,
                                             'spectrum_frequency_source':source_s,'CB_source_Hz':fc,'CB_frequency_source':source_c})
    errors=[];instability=[];negative=[];range_errors=[];frame_sum=0;min_backgrounds=[]
    for row in rows:
        rid=row['run_id'];arrays=np.load(folder/f'spectra/{rid}/area_arrays.npz');signed=arrays['signed_crossfit_integrals_W'];extraction=read(folder/f'spectra/{rid}/extraction.json')
        frames=row['undriven_frames'];frame_sum+=frames
        A=row['primary_area_W_savedaxis'];P=row['pooled_data_integral']['mean_area'];df=np.median(np.diff(arrays['f_Hz']))
        weighted=sum(q['held_frames']*q['held_mean_area_W_savedaxis'] for q in row['crossfits'])/frames
        pooled=float(np.sum((arrays['mean_psd']-arrays['background_psd'])[arrays['signal_mask']]*df))
        checks={'all_frames_accounted':frames==len(signed)==extraction['undriven_frames'],
                'primary_matches_signed_array':bool(np.isclose(A,signed.mean(),rtol=1e-10,atol=1e-25)),
                'primary_matches_held_weighted_mean':bool(np.isclose(A,weighted,rtol=1e-10,atol=1e-25)),
                'pooled_integral_matches_background_and_window':bool(np.isclose(P,pooled,rtol=1e-10,atol=1e-25)),
                'signal_and_sideband_masks_disjoint':not bool(np.any(arrays['signal_mask']&arrays['sideband_mask'])),
                'negative_frame_count_preserved':int(np.sum(signed<0))==row['negative_signed_slices']}
        c=cal[str(rid)];inverse=(c.get('local_slope') or {}).get('inverse_slope_squared_primary_V2_per_S2')
        if inverse is not None:checks['CB_scale_formula_matches']=bool(np.isclose(A*inverse,row['CB_scaled_area_W_V2_S2'],rtol=1e-10,atol=1e-25))
        if not all(checks.values()):errors.append({'run_id':rid,'checks':checks})
        relative=abs(A-P)/max(abs(A),1e-30);symmetric=abs(A-P)/max(abs(A),abs(P),1e-30);sign_flip=bool(A*P<0)
        if relative>=.5 or sign_flip:
            instability.append({'run_id':rid,'spectrum_number':row['spectrum_number'],'primary_pW':A*1e12,'pooled_pW':P*1e12,
                                'relative_to_primary':relative,'symmetric_relative_contrast':symmetric,'sign_flip':sign_flip,
                                'strict_fresh_CB_eligible':row['strict_fresh_CB_eligible'],'band_edge_integral':row.get('band_edge_integral',False),
                                'held_windows_Hz':[v['signal_interval_Hz'] for v in row['crossfits']],
                                'pooled_window_Hz':row['pooled_data_integral']['signal_interval_Hz']})
        if A<0:negative.append(rid)
        if row.get('CB_slope_model_range') and row['CB_slope_model_range'][0]>row['CB_slope_model_range'][1]:range_errors.append(rid)
        min_backgrounds.append(row['pooled_data_integral']['minimum_fitted_background'])
    protocol_spread=[]
    for protocol in scaling['protocols']:
        settings={f'ch{ch:02d}':float(np.ptp([measured(md[rid],ch) for rid in protocol['run_ids']]))*1e6 for ch in CHANNELS}
        if max(settings.values())>5:
            protocol_spread.append({'protocol_number':protocol['protocol_number'],'run_ids':protocol['run_ids'],'outer_gate_spread_uV':settings})
    return {'folder':str(folder),'candidate_count':len(cal),'populated_maps':len(rows),'all_undriven_frames':frame_sum,
            'strict_records':len(scaling['primary_records']),'fresh_CB_records':sum(c.get('calibration_match_eligible',False) for c in cal.values()),
            'outer_gate_snapshot_metadata_discrepancies_above_5uV':discrepancies,
            'missing_outer_gate_metadata_count_in_matched_pairs':len(missing),
            'missing_outer_gate_metadata':[{'source':source,'run_id':rid,'channels':sorted({q['channel'] for q in missing if q['source']==source and q['run_id']==rid})}
                                         for source,rid in sorted({(q['source'],q['run_id']) for q in missing})],
            'outer_match_status_changes_with_metadata_preference':flips,
            'metadata_preference_affects_current_eligibility':bool(flips),'metadata_preference_affects_current_protocol_grouping':bool(discrepancies),
            'fresh_CB_excitation_frequency_review':frequency_review,
            'fresh_CB_scope_limit':'Fresh eligibility matches DC outer gates, source amplitude and age, not full excitation-frequency transfer. CB snapshots at 1.25 MHz versus spectra source metadata near 165.143 MHz may be intentional direct conductance versus mixing configurations; no exclusion is inferred from a snapshot alone.',
            'integral_check_errors':errors,'negative_primary_run_ids':negative,'unsorted_CB_slope_range_run_ids':range_errors,
            'minimum_primary_background':min(min_backgrounds),
            'primary_pooled_instability_records':instability,'primary_pooled_instability_count':len(instability),
            'primary_pooled_sign_flip_count':sum(r['sign_flip'] for r in instability),
            'primary_pooled_symmetric_contrast_ge_0p5_count':sum(r['symmetric_relative_contrast']>=.5 for r in instability),
            'protocols_with_outer_gate_spread_above_5uV':protocol_spread,
            'checks_pass':not errors and not range_errors}


def main():
    results=[dataset(name) for name in ('temperature_cd11_mar21_24_v3','temperature_cd11_mar23_30_v4')]
    out={'scope':'Read-only saved-cache numerical audit. No database opened and no root scripts or existing summaries modified.',
         'datasets':results,
         'signed_area_rule':'Negative frame/bin/mean integrals are retained; no positive-area or SNR exclusions.',
         'instability_definition':'Flag if abs(A_primary-A_pooled)/abs(A_primary)>=0.5 or signs differ. Also report symmetric contrast normalized by max(abs(A_primary),abs(A_pooled)).',
         'instability_interpretation':'Code-consistent crossfit windows may differ substantially from pooled plotting/model windows in weak records. This is estimation/window instability, not an arithmetic failure.',
         'origin_semantics':'No artificial (0,0) observation. Proportional-T fit constrains intercept to zero; affine-T fit has a free intercept. Display guides use separately anchored C/T and are not fitted laws.',
         'shared_calibration_limit':'Protocol group SEM and equal-weight group fit intervals omit shared CB derivative, gain, background and acquisition-history uncertainty.',
         'all_checks_pass':all(r['checks_pass'] for r in results)}
    DEST.write_text(json.dumps(out,indent=2,allow_nan=False),encoding='utf-8')
    print(json.dumps({r['folder']: {k:v for k,v in r.items() if k in ('populated_maps','all_undriven_frames','strict_records','checks_pass','primary_pooled_instability_count','primary_pooled_sign_flip_count','primary_pooled_symmetric_contrast_ge_0p5_count','protocols_with_outer_gate_spread_above_5uV','outer_gate_snapshot_metadata_discrepancies_above_5uV','missing_outer_gate_metadata')} for r in results},indent=2))


if __name__=='__main__':main()
