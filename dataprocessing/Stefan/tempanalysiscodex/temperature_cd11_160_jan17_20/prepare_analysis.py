"""Validate the second January series and measure its local CB calibrations.

Only read-only SQLite connections are used. Temperature linkage is optional,
and unknown temperatures are never imputed from dates or electronics sensors.
"""
import argparse
import csv
import hashlib
import importlib.util
import json
from pathlib import Path
import sqlite3

import numpy as np

ROOT=Path(__file__).resolve().parent


def read(path):
    return json.loads(Path(path).read_text(encoding='utf-8'))


def write(path,obj):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(obj,indent=2,allow_nan=False),encoding='utf-8')


def module(path,name):
    spec=importlib.util.spec_from_file_location(name,path)
    mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
    return mod


def quote(name):
    return '"'+name.replace('"','""')+'"'


def snapshot_value(record,suffix):
    found=[v for k,v in record['snapshot_values'].items() if k.endswith(suffix)]
    return found[0] if len(found)==1 else None


def temperature_link(csv_path=None):
    manifest=read(ROOT/'inventory/detailed_inventory.json')
    out=ROOT/'temperature';out.mkdir(exist_ok=True)
    if csv_path:
        helper=module(ROOT/'temperature/log_helpers.py','second_set_temperature_helpers')
        log=helper.load(csv_path)
        write(out/'log_audit.json',log.audit)
        np.savez_compressed(out/'samples.npz',times_utc_s=log.times,temperature_mK=log.temps)
    else:
        log=None
    rows=[]
    for r in manifest['runs']:
        duration=(r['completed_timestamp']-r['run_timestamp']) if r['completed_timestamp'] else None
        valid=duration is not None and 0<=duration<6*3600
        row={'run_id':r['run_id'],'start_local':r['start_local'],'end_local':r['end_local'],
             'valid_completion_endpoint':valid,'T_start_mK':None,'T_mean_mK':None,
             'T_min_mK':None,'T_max_mK':None,'temperature_status':'MC log not supplied'}
        if log is not None:
            stats=log.acquisition(r['run_timestamp'],r['completed_timestamp'] if valid else None)
            row.update(T_start_mK=log.at(r['run_timestamp']),T_mean_mK=stats['T_mean_mK'],
                       T_min_mK=stats['T_min_mK'],T_max_mK=stats['T_max_mK'],
                       temperature_status='matched MC log' if stats['T_mean_mK'] is not None else 'MC log coverage missing',
                       acquisition_stats=stats)
        rows.append(row)
    write(out/'per_run_temperatures.json',rows)
    write(out/'status.json',{'temperature_csv':str(Path(csv_path).resolve()) if csv_path else None,
                            'temperature_available':bool(log is not None),
                            'rule':'Actual MC-plate sample times; no use of Zurich FPGA/electronics temperatures.',
                            'target_dates':'2025-01-17 through2025-01-20, Europe/Paris',
                            'primary_temperature':'Full valid acquisition-interval mean; range and settling flags retained. No per-burst wall-clock timestamps are available.'})
    return {r['run_id']:r for r in rows}


def calibrate(temperatures):
    shared=ROOT/'conductance/slope_models.py'
    helper=module(shared,'second_set_conductance_helpers')
    records=read(ROOT/'inventory/detailed_inventory.json')['runs']
    by_id={r['run_id']:r for r in records}
    spectra=read(ROOT/'inventory/inventory_summary.json')['spectra']
    out=ROOT/'conductance';out.mkdir(exist_ok=True)
    curves={};info={};cal={}
    database=read(ROOT/'inventory/inventory_summary.json')['database']
    with sqlite3.connect(Path(database).as_uri()+'?mode=ro',uri=True) as conn:
        conn.execute('PRAGMA query_only=ON')
        for s in spectra:
            rid=s['run_id'];r=by_id[rid];cbid=s['preceding_conductance_run_id']
            cb=by_id[cbid] if cbid is not None else None
            metadata_gate=r['metadata'].get('qdac_ch06_dc_constant_V')
            snapshot_gate=snapshot_value(r,'.ch06.parameters.dc_constant_V')
            gate=metadata_gate if metadata_gate is not None else snapshot_gate
            base={'run_id':rid,'spectrum_number':s['spectrum_number'],'conductance_run_id':cbid,
                  'gate_V_used':gate,'metadata_ch06_V':metadata_gate,'snapshot_ch06_V':snapshot_gate,
                  'present':s['present'],'same_temperature_confirmed':False,'flags':[]}
            if cb is None or not cb['saved_data_present']:
                base.update(status='missing populated preceding CB',local_slope=None,calibration_match_eligible=False)
                cal[str(rid)]=base;continue
            if cbid not in curves:
                table=quote(cb['result_table_name']);cols=[x['name'] for x in cb['table_columns']]
                gc=next(x for x in cols if x.endswith('_dc_constant_V'))
                raw=np.asarray(conn.execute(f'SELECT {quote(gc)},G FROM {table} WHERE G IS NOT NULL ORDER BY id').fetchall(),float)
                raw=raw[np.all(np.isfinite(raw),axis=1)]
                if len(raw)<10:raise ValueError(f'Insufficient measured points in CB{cbid}')
                order=np.argsort(raw[:,0]);x,y=raw[order,0],raw[order,1]
                if len(np.unique(x))!=len(x):raise ValueError(f'Repeated gates in CB{cbid}; inspect before averaging')
                curves[cbid]={'gate':x,'G':y}
                np.savez_compressed(out/f'cb_{cbid}.npz',gate=x,G=y)
                info[str(cbid)]={'run_id':cbid,'start_local':cb['start_local'],'points':len(x),
                                'gate_at_peak_V':float(x[np.argmax(y)]),'G_peak_S':float(y.max()),
                                'stored_slope_S_per_V':cb['metadata'].get('slope')}
            local=helper.calibrate_at_gate(curves[cbid],gate)
            age=r['run_timestamp']-cb['run_timestamp']
            same_outer=True
            for i in (1,2,3,4,5):
                a=snapshot_value(r,f'.ch{i:02d}.parameters.dc_constant_V')
                b=snapshot_value(cb,f'.ch{i:02d}.parameters.dc_constant_V')
                if a is not None and b is not None and abs(a-b)>5e-6:same_outer=False
            source=r['metadata'].get('self_sigouts_sigouts0_amplitudes_amplitudes0_value')
            cbsource=cb['metadata'].get('self_sigouts_sigouts0_amplitudes_amplitudes0_value',cb['metadata'].get('source_amplitude_instrumentlevel_GVg'))
            matched_source=source is not None and cbsource is not None and abs(source/cbsource-1)<.01
            ts=temperatures[rid];tc=temperatures[cbid]
            if ts['T_start_mK'] is not None and tc['T_start_mK'] is not None:
                base['same_temperature_confirmed']=abs(ts['T_start_mK']-tc['T_start_mK'])<=max(3.,.03*ts['T_start_mK'])
            flags=[]
            if not base['same_temperature_confirmed']:
                flags.append('CB/spectrum temperature mismatch' if ts['T_start_mK'] is not None and tc['T_start_mK'] is not None
                             else 'Same-temperature match awaits MC plate log coverage')
            if '10mvsource' in r['experiment'].lower():flags.append('Experiment says10mV source; stored source/snapshot say20mV. Actual measurement amplitude is ambiguous.')
            if metadata_gate is not None and snapshot_gate is not None and abs(metadata_gate-snapshot_gate)>1e-6:
                flags.append('Post-tuning metadata and snapshot gates differ; primary uses metadata')
            flags.append('CB probe at1.25MHz and mechanical RF readout near162.8MHz; RF gain/attenuation frequency dependence remains uncalibrated')
            eligible=age>=0 and age<3600 and same_outer and matched_source and local['status']=='ok'
            base.update(status='fresh preceding CB' if eligible else 'provisional CB calibration',
                        CB_age_s=float(age),same_outer_gates=same_outer,recorded_source_matched=matched_source,
                        source_amplitude_instrument_peak_V=source,CB_source_amplitude_instrument_peak_V=cbsource,
                        source_attenuation_dB=cb['metadata'].get('attn_dB_source'),
                        local_slope=local,calibration_match_eligible=bool(eligible),
                        normalization_eligible_with_temperature=bool(eligible and base['same_temperature_confirmed']),
                        flags=flags,stored_spectrum_slope=r['metadata'].get('slope'))
            cal[str(rid)]=base
    write(out/'calibrations.json',{'calibrations':cal,'conductance_scans':info,
                                 'slope_method':'Measured local cubic within+/-100uV, with linear/cubic50/100/200uV sensitivity.',
                                 'formula':'C_G=A_background_subtracted/abs(dG/dVg)^2',
                                 'shared_helper':str(shared),'shared_helper_sha256':hashlib.sha256(shared.read_bytes()).hexdigest()})
    print('CALIBRATIONS',len(cal),'CB curves',len(curves),'fresh',sum(c['calibration_match_eligible'] for c in cal.values()),flush=True)


def validate():
    inv=read(ROOT/'inventory/inventory_summary.json')
    meta={r['run_id']:r for r in read(ROOT/'inventory/spectra_metadata.json')}
    extraction=read(ROOT/'spectra/extraction_summary.json');checks=[]
    with sqlite3.connect(Path(inv['database']).as_uri()+'?mode=ro',uri=True) as conn:
        conn.execute('PRAGMA query_only=ON')
        for r in extraction:
            if not r['present']:continue
            rid=r['run_id'];folder=ROOT/'spectra'/str(rid);q=np.load(folder/'means.npz')
            f=q['f'];y=np.load(folder/'psd_saved.npy',mmap_mode='r');partner=meta.get(r['partner_run_id'])
            assert y.shape==(r['frames_verified'],len(f))
            assert r['frames_verified']==meta[rid]['metadata']['nr_reps_nodrive']*meta[rid]['metadata']['nr_bursts']
            assert len(f)==1310 and r['driven_frames']==0
            check={'run_id':rid,'frames':len(y),'bins':len(f),'saved_rows_verified':r['saved_rows_verified'],
                   'all_saved_frames_retained':True,'expected_frames_match':True,'partner_id':r['partner_run_id'],
                   'partner_relative_error':None,'partner_saved_bins':None,'partner_frequency_crop_verified':False}
            if partner and partner['saved_data_present']:
                table=quote(partner['result_table_name'])
                a=np.asarray(conn.execute(f'SELECT freq_param,avg_avg_psd_nodrive FROM {table} WHERE avg_avg_psd_nodrive IS NOT NULL ORDER BY id').fetchall(),float)
                idx=np.searchsorted(f,a[:,0]);assert np.all(idx<len(f))
                assert np.allclose(f[idx],a[:,0],rtol=0,atol=1e-6)
                delta=float(np.max(abs(q['no'][idx]-a[:,1]))/np.max(a[:,1]))
                assert delta<1e-6,(rid,delta)
                check.update(partner_relative_error=delta,partner_saved_bins=len(a),partner_frequency_crop_verified=True)
            checks.append(check)
    write(ROOT/'validation.json',{'query_only':True,'database':inv['database'],'runs':checks,
                                 'populated_maps':len(checks),'empty_maps':sum(not r['present'] for r in extraction),
                                 'saved_frames':sum(r['frames'] for r in checks),'saved_rows':sum(r['saved_rows_verified'] for r in checks),
                                 'all_saved_frames_and_bins_used':True,
                                 'max_partner_relative_error':max((r['partner_relative_error'] for r in checks if r['partner_relative_error'] is not None),default=None)})
    print('VALIDATION',len(checks),'maps',sum(c['frames'] for c in checks),'frames',flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--temperature-csv',type=Path)
    args=parser.parse_args()
    temperatures=temperature_link(args.temperature_csv)
    calibrate(temperatures)
    validate()


if __name__=='__main__':main()
