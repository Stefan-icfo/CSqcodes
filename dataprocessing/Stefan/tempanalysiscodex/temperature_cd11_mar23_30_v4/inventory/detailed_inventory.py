"""Compact snapshots and inexpensive table endpoint/schema audits."""
from collections import Counter
import io
import json
from pathlib import Path
import re
import sqlite3
import time

import numpy as np

from probe_inventory import DB,OUT,qname,local


def decode(value):
    if isinstance(value,(bytes,bytearray,memoryview)):
        value=np.load(io.BytesIO(value),allow_pickle=False)
    return np.asarray(value)


def compact(value):
    if isinstance(value,(bytes,bytearray,memoryview)):
        try:
            a=decode(value);f=a.ravel()
            return dict(storage='npy_BLOB',stored_bytes=len(value),shape=list(a.shape),dtype=str(a.dtype),
                first=f[:3].tolist(),last=f[-3:].tolist(),min=float(np.nanmin(a)) if a.size else None,max=float(np.nanmax(a)) if a.size else None)
        except Exception as ex:
            return dict(storage='unknown_BLOB',stored_bytes=len(value),error=str(ex))
    if isinstance(value,float) and not np.isfinite(value):
        return None
    return value


def flatten(obj,path=''):
    if isinstance(obj,dict):
        if 'value' in obj and not isinstance(obj['value'],(dict,list)):
            yield path,obj['value']
        for k,v in obj.items():
            if k!='value':
                yield from flatten(v,path+'.'+k if path else k)
    elif isinstance(obj,list):
        for i,v in enumerate(obj):
            yield from flatten(v,path+'.'+str(i))


def useful(k):
    low=k.lower()
    if re.search(r'(?:ch0[1-9]|ch1[0-2])\.parameters\.(?:dc_constant_v|ramp_ch|output_range)$',low):
        return True
    if 'oscs' in low and low.endswith('.freq'):
        return True
    if 'demods' in low and re.search(r'\.(?:rate|timeconstant|order|freq|oscselect|enable|sinc|bypass|adcselect)$',low):
        return True
    if ('sigouts' in low or 'sigins' in low) and re.search(r'\.(?:value|range|on|imp50|autorange)$',low):
        return True
    return bool(re.search(r'triton|cryostat|fridge|temperature|temp|attn|attenuat',low))


def named_temperature(label):
    exact=re.findall(r'(?:temp|temperature)\s*=\s*(-?\d+(?:\.\d+)?)',label,re.I)
    mk=re.findall(r'(?<![\d.])(\d+(?:\.\d+)?)\s*m[kK](?![A-Za-z\d])',label)
    if exact:
        value=float(exact[0])
        # Labels printed by Triton.MC() use kelvin for values below one.
        return dict(raw_value=value,unit_inferred='K' if abs(value)<1 else 'mK',T_name_mK=1000*value if abs(value)<1 else value,source='experiment name temp=; units inferred from numeric scale',independent_log_verified=False)
    if mk:
        return dict(raw_value=float(mk[0]),unit_inferred='mK',T_name_mK=float(mk[0]),source='experiment name explicit mK',independent_log_verified=False)
    return None


def candidate_grid(c,r):
    table=qname(r['result_table_name'])
    rows=c.execute(f'SELECT id,time_param,freq_param,avg_psd FROM {table} WHERE avg_psd IS NOT NULL ORDER BY id LIMIT 3').fetchall()
    if not rows:return dict(present=False)
    final=c.execute(f'SELECT id,time_param,freq_param,avg_psd FROM {table} WHERE avg_psd IS NOT NULL ORDER BY id DESC LIMIT 1').fetchone()
    first=rows[0]
    blobs=isinstance(first['avg_psd'],bytes) or isinstance(first['freq_param'],bytes)
    if blobs:
        fa=decode(first['freq_param']).ravel();pa=decode(first['avg_psd']).ravel()
        return dict(present=True,storage='BLOB_array',frequency_points_candidate=len(fa),first_frequency_Hz=float(fa[0]),last_frequency_Hz=float(fa[-1]),first_frame_psd_points=len(pa),max_result_id=final['id'])
    if len(rows)<2:return dict(present=True,storage='scalar',frequency_points_candidate=None)
    f0=float(first['freq_param']);df=float(rows[1]['freq_param'])-f0;fl=float(final['freq_param'])
    n=int(round((fl-f0)/df))+1 if df>0 else None
    tests={}
    if n and n>0:
        ends=c.execute(f'SELECT id,time_param,freq_param FROM {table} WHERE id IN (?,?,?) ORDER BY id',(n,n+1,n+2)).fetchall()
        tests={str(x['id']):dict(time=float(x['time_param']),frequency=float(x['freq_param'])) for x in ends}
    return dict(present=True,storage='scalar',frequency_points_candidate=n,first_frequency_Hz=f0,last_frequency_Hz=fl,
        saved_df_candidate_Hz=df,first_saved_time_s=float(first['time_param']),last_saved_time_s=float(final['time_param']),
        max_result_id=final['id'],candidate_divides_max_id=bool(n and final['id']%n==0),candidate_boundary_samples=tests)


def main():
    manifest=json.loads((OUT/'manifest.json').read_text())
    base={'run_id','exp_id','name','result_table_name','result_counter','run_timestamp','completed_timestamp','is_completed','parameters','guid','snapshot','run_description','parent_datasets','captured_run_id','captured_counter'}
    records=[]
    started=time.monotonic()
    with sqlite3.connect(DB.as_uri()+'?mode=ro',uri=True) as c:
        c.execute('PRAGMA query_only=ON');c.row_factory=sqlite3.Row
        for number,entry in enumerate(manifest['runs']):
            source=dict(c.execute('SELECT * FROM runs WHERE run_id=?',(entry['run_id'],)).fetchone())
            r=dict(entry)
            r['is_completed']=bool(source['is_completed'])
            r['metadata']={k:compact(v) for k,v in source.items() if k not in base and v is not None}
            raw=json.loads(source['snapshot']) if source.get('snapshot') else {}
            r['snapshot_values']={k:compact(v) for k,v in flatten(raw) if useful(k)}
            r['run_description']=json.loads(source['run_description']) if source.get('run_description') else None
            table=qname(r['result_table_name'])
            r['table_columns']=[dict(x) for x in c.execute('PRAGMA table_info('+table+')')]
            first=c.execute(f'SELECT * FROM {table} ORDER BY id LIMIT 1').fetchone()
            last=c.execute(f'SELECT * FROM {table} ORDER BY id DESC LIMIT 1').fetchone()
            r['first_rows']=[{k:compact(v) for k,v in dict(first).items()}] if first else []
            r['last_rows']=[{k:compact(v) for k,v in dict(last).items()}] if last else []
            r['saved_data_present']=first is not None
            r['max_result_id']=last['id'] if last else 0
            r['temperature_from_name']=named_temperature(r['experiment'])
            r['snapshot_ch06_V']=next((v for k,v in r['snapshot_values'].items() if k.endswith('.ch06.parameters.dc_constant_V')),None)
            r['acquisition_label_features']=dict(divide_freq_by_half='divide_freq_by_half' in r['experiment'],nomask='nomask' in r['experiment'],zurichrange='zurichrange' in r['experiment'])
            if r['family']=='spectrum_map':
                r['grid_probe']=candidate_grid(c,r)
            records.append(r)
            if number%100==0:
                print('INVENTORIED',number+1,'/',len(manifest['runs']),'seconds',round(time.monotonic()-started,1),flush=True)
        cb=[r for r in records if r['family']=='conductance']
        for i,r in enumerate(records):
            if r['family']=='spectrum_map':
                after=records[i+1] if i+1<len(records) else None
                r['next_1d_run_id']=after['run_id'] if after and after['family']=='spectrum_1d' else None
            if r['family'] in ('spectrum_map','ringupdown','quadrature_trace','mechanical_sweep'):
                before=[x for x in cb if x['run_timestamp']<=r['run_timestamp']]
                after=[x for x in cb if x['run_timestamp']>r['run_timestamp']]
                r['preceding_conductance_run_id']=before[-1]['run_id'] if before else None
                r['following_conductance_run_id']=after[0]['run_id'] if after else None
    payload=dict(database=str(DB),query_only=True,runs=records,
        timezone=manifest['timezone'],range_local=[manifest['start_local'],manifest['stop_local_exclusive']],
        note='Table endpoint max(id) is a cheap candidate count, not asserted equal COUNT(*). All frequency/frame counts are verified by streamed extraction.')
    (OUT/'detailed_inventory.json').write_text(json.dumps(payload,indent=2,allow_nan=False))
    for filename,predicate in (
        ('spectra_metadata.json',lambda r:r['family'].startswith('spectrum')),
        ('ringupdown_metadata.json',lambda r:r['family']=='ringupdown'),
        ('quadrature_trace_metadata.json',lambda r:r['family']=='quadrature_trace'),
        ('conductance_metadata.json',lambda r:r['family']=='conductance'),
        ('mechanical_sweep_metadata.json',lambda r:r['family']=='mechanical_sweep')):
        (OUT/filename).write_text(json.dumps([r for r in records if predicate(r)],indent=2,allow_nan=False))
    maps=[r for r in records if r['family']=='spectrum_map']
    specimens={}
    spectra=[]
    for number,r in enumerate(maps,1):
        g=r['grid_probe']
        label_features=tuple(r['acquisition_label_features'].values())
        key=(g.get('frequency_points_candidate'),g.get('storage'),label_features)
        specimens.setdefault(str(key),r['run_id'])
        spectra.append(dict(spectrum_number=number,run_id=r['run_id'],state='unknown_until_frame_audit',present=r['saved_data_present'],
            frequency_points_candidate=g.get('frequency_points_candidate'),next_1d_run_id=r.get('next_1d_run_id'),
            start_local=r['start_local'],temperature_from_name=r['temperature_from_name'],preceding_conductance_run_id=r.get('preceding_conductance_run_id'),
            acquisition_label_features=r['acquisition_label_features'],grid_probe=g))
    summary=dict(database=str(DB),requested_dates=['2025-03-23','2025-03-30'],timezone=manifest['timezone'],
        total_runs=len(records),family_counts=dict(Counter(r['family'] for r in records)),
        present_counts=dict(Counter(r['family'] for r in records if r['saved_data_present'])),
        per_day_family={day:dict(Counter(r['family'] for r in records if r['start_local'][:10]==day)) for day in sorted({r['start_local'][:10] for r in records})},
        spectra=spectra,representative_spectrum_run_ids=specimens,
        run_ids_by_family={fam:[r['run_id'] for r in records if r['family']==fam] for fam in sorted({r['family'] for r in records})},
        mode_frequency_snapshot_candidates_Hz=sorted({float(v) for r in maps for k,v in r['snapshot_values'].items() if 'oscs' in k and k.endswith('.freq') and isinstance(v,(float,int)) and v>1e8}),
        temperature_name_range_mK=[min(r['temperature_from_name']['T_name_mK'] for r in maps if r['temperature_from_name']),max(r['temperature_from_name']['T_name_mK'] for r in maps if r['temperature_from_name'])] if any(r['temperature_from_name'] for r in maps) else None,
        no_independent_temperature_log=True)
    (OUT/'inventory_summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False))
    print('DONE',summary['family_counts'],'PRESENT',summary['present_counts'],'GRID_SPECIMENS',specimens,'NAME_TEMP_RANGE',summary['temperature_name_range_mK'],flush=True)


if __name__=='__main__':main()
