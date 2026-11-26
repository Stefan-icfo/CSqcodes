"""Configuration-separated temperature checks for asymmetric March spectra."""
import argparse
import collections
import importlib.util
import json
from pathlib import Path

import numpy as np

HERE=Path(__file__).resolve().parent


def read(path):return json.loads(Path(path).read_text(encoding='utf-8'))


def groups(rows,key):
    by=collections.defaultdict(list)
    for r in rows:
        T=r.get('T_for_plot_mK');value=r.get(key)
        if T is None or value is None:continue
        by[float(5.*round(T/5.))].append(r)
    out=[]
    for step,rr in sorted(by.items()):
        T=np.array([r['T_for_plot_mK'] for r in rr]);C=np.array([r[key] for r in rr])
        out.append({'temperature_group_mK':step,'T_mean_mK':float(T.mean()),
                    'C_mean_nW_V2_S2':float(C.mean()),'C_group_SEM':float(np.std(C,ddof=1)/np.sqrt(len(C))) if len(C)>1 else None,
                    'run_count':len(rr),'run_ids':[r['run_id'] for r in rr],
                    'CB_calibration_count':len(set(r['conductance_run_id'] for r in rr if r.get('conductance_run_id') is not None)),
                    'value_key':key,'units':'pW saved-axis area' if key=='area_pW' else 'nW Vg^2/S^2 saved-axis proxy',
                    'temperature_rule':'Five-mK grouping for display/statistics only; fit uses actual group-mean recorded point temperatures.'})
    return out


def fits(gg,helper):
    if len(gg)<3 or min(g['T_mean_mK'] for g in gg)<=0 or max(g['T_mean_mK'] for g in gg)/min(g['T_mean_mK'] for g in gg)<1.5:
        return {'status':'Not estimated: fewer than three temperature groups or less than 1.5x temperature span',
                'n_temperature_groups':len(gg)}
    output=helper.fit_models(gg)
    for model in output.values():
        model['interpretation']='Descriptive within recorded acquisition protocol; shared gain, temperature history and CB ageing remain uncalibrated.'
    return output


def signature(r,md):
    m=md['metadata']
    outer=tuple(round(float(m.get(f'qdac_ch{i:02d}_dc_constant_V',0.)),4) for i in (1,2,3,4,5,7))
    def demod(parameter):
        vals=[v for k,v in md.get('snapshot_values',{}).items() if 'demods3' in k and k.endswith('.'+parameter)]
        return float(vals[0]) if len(vals)==1 and isinstance(vals[0],(int,float)) else None
    return (round(float(m.get('center_freq',r['frequency_anchor_Hz'])),1),
            round(float(m.get('rlc_freq',0.)),1),r['saved_frequency_bins'],
            round(float(m.get('rbw',0.)),6),round(float(m.get('filter_bw',0.)),1),
            round(float(m.get('self_sigouts_sigouts0_amplitudes_amplitudes0_value',0.)),5),outer,
            demod('rate'),demod('timeconstant'),demod('order'))


def main(folder):
    folder=Path(folder);dest=folder/'temperature/scaling';dest.mkdir(parents=True,exist_ok=True)
    source=HERE.parent/'temperature_cd11_160_jan17_20/temperature_scaling.py'
    spec=importlib.util.spec_from_file_location('march_ols_helpers',source)
    helper=importlib.util.module_from_spec(spec);spec.loader.exec_module(helper)
    records=read(folder/'spectra/area_analysis_summary.json');metadata={r['run_id']:r for r in read(folder/'inventory/spectra_metadata.json')}
    rows=[]
    for r in records:
        if not r['present']:continue
        row=dict(r);row['area_pW']=r['primary_area_W_savedaxis']*1e12
        row['C_nW_V2_S2']=r['CB_scaled_area_W_V2_S2']*1e9 if r['CB_scaled_area_W_V2_S2'] is not None else None
        rows.append(row)
    all_thermal=[r for r in rows if r['coherent_drive_enabled_recorded']!=1 and not r.get('band_edge_integral',False)]
    strict=[r for r in rows if r['strict_fresh_CB_eligible']]
    sg=groups(strict,'C_nW_V2_S2')
    grouped=collections.defaultdict(list)
    for r in all_thermal:grouped[signature(r,metadata[r['run_id']])].append(r)
    protocols=[]
    for i,(key,rr) in enumerate(grouped.items(),1):
        cg=groups(rr,'C_nW_V2_S2');raw=groups(rr,'area_pW')
        fresh=[r for r in rr if r['CB_calibration_fresh_by_configuration']]
        fresh_groups=groups(fresh,'C_nW_V2_S2')
        protocols.append({'protocol_number':i,'mode_anchor_Hz':key[0],'recorded_mix_Hz':key[1],
                          'saved_bins':key[2],'recorded_RBW_Hz':key[3],'recorded_filter_bw_Hz':key[4],
                          'recorded_source_peak_V':key[5],'outer_gate_signature_V':list(key[6]),
                          'snapshot_demod3_rate_Hz':key[7],'snapshot_demod3_timeconstant_s':key[8],
                          'snapshot_demod3_order':key[9],
                          'run_ids':[r['run_id'] for r in rr],'spectrum_numbers':[r['spectrum_number'] for r in rr],
                          'T_point_range_mK':[min(r['T_for_plot_mK'] for r in rr),max(r['T_for_plot_mK'] for r in rr)],
                          'raw_area_groups':raw,'raw_area_fits':fits(raw,helper),
                          'provisional_CB_groups':cg,'provisional_CB_fits':fits(cg,helper),
                          'fresh_configuration_CB_groups':fresh_groups,'fresh_configuration_CB_fits':fits(fresh_groups,helper),
                          'note':'Snapshot demod settings are retained as separate acquisition candidates, not treated as independently validated post-tuning settings. Changes of gate ch06 remain recorded; CB derivative correction does not prove fixed RF gain or gate-to-motion coupling.'})
    result={'database':read(folder/'inventory/inventory_summary.json')['database'],
            'all_records':rows,'thermal_configuration_records':all_thermal,
            'primary_records':strict,'primary_groups':sg,'primary_fits':fits(sg,helper),
            'primary_selection_note':'Fresh preceding measured CB, recorded source and outer-gate match, consistent saved MC starting point, gate output disabled, measured line contained in saved band. No positive-area/SNR cut.',
            'same_temperature_note':'A snapshot MC value can be cached; a discrepancy is a recorded-point inconsistency, not proof that the CB scan was physically at a different temperature. Exact MC log needed to validate acquisition histories.',
            'protocols':protocols,'all_provisional_CB_groups':groups(all_thermal,'C_nW_V2_S2'),
            'coherent_drive_review_run_ids':[r['run_id'] for r in rows if r['coherent_drive_enabled_recorded']==1],
            'band_edge_review_run_ids':[r['run_id'] for r in rows if r.get('band_edge_integral',False)],
            'CB_unresolved_run_ids':[r['run_id'] for r in rows if r['C_nW_V2_S2'] is None],
            'absolute_mode_temperature_established':False,
            'global_temperature_exponent_reported':False,
            'interpretation':'Measured asymmetric areas and configuration-separated temperature trends; insufficient verified full-temperature calibration for one absolute thermometer or one global exponent. '
                             'The asymmetric model is a secondary shape/tail check, not a replacement for the signed measured integral.'}
    (dest/'scaling_audit.json').write_text(json.dumps(result,indent=2,allow_nan=False),encoding='utf-8')
    for p in protocols:
        f=p['raw_area_fits'];c=p['provisional_CB_fits']
        print('PROTOCOL',p['protocol_number'],len(p['run_ids']),'T',np.round(p['T_point_range_mK'],1).tolist(),
              'A exponent',f.get('power_law',{}).get('parameters',{}).get('exponent'),
              'C exponent',c.get('power_law',{}).get('parameters',{}).get('exponent'),flush=True)
    print('STRICT',len(strict),'groups',len(sg),'fit',result['primary_fits'].get('status','estimated'),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('folder',type=Path);main(p.parse_args().folder)
