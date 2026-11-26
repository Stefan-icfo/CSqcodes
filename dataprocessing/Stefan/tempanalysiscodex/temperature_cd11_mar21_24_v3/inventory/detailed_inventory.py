"""Read-only metadata and bounded-size schema samples; no result COUNT scan."""
import collections
import csv
import io
import json
import math
import re
import sqlite3

import numpy as np
from probe_inventory import DB, OUT

SAMPLE_MAX_BYTES = 2_000_000


def qname(value):
    return '"' + value.replace('"','""') + '"'


def clean(value):
    if isinstance(value,float) and not math.isfinite(value):
        return None
    if isinstance(value,dict):
        return {str(k):clean(v) for k,v in value.items()}
    if isinstance(value,(list,tuple)):
        return [clean(v) for v in value]
    return value


def dump(path,value):
    path.write_text(json.dumps(clean(value),indent=2,allow_nan=False),encoding='utf-8')


def flatten_values(obj,path=''):
    result={}
    if isinstance(obj,dict):
        for key,value in obj.items():
            child=path+'.'+key if path else key
            if key=='value' and not isinstance(value,(dict,list)):
                result[path]=value
            else:
                result.update(flatten_values(value,child))
    elif isinstance(obj,list):
        for i,value in enumerate(obj):
            result.update(flatten_values(value,path+f'[{i}]'))
    return result


def compact(value,stored_bytes=None):
    if not isinstance(value,bytes):
        return value
    result={'stored_bytes':stored_bytes or len(value),'sampled_bytes':len(value)}
    try:
        buffer=io.BytesIO(value)
        version=np.lib.format.read_magic(buffer)
        shape,fortran,dtype=np.lib.format._read_array_header(buffer,version)
        result.update(dtype=str(dtype),shape=list(shape),fortran_order=bool(fortran),encoding='npy')
        if stored_bytes is None or stored_bytes==len(value):
            array=np.load(io.BytesIO(value),allow_pickle=False)
            flat=array.reshape(-1)
            result.update(first=flat[:3].tolist(),last=flat[-3:].tolist(),
                          min=float(np.nanmin(array)) if array.size else None,
                          max=float(np.nanmax(array)) if array.size else None)
        else:
            result['payload_not_read']=True
    except Exception as exc:
        result.update(binary_prefix=value[:32].hex(),decode_error=type(exc).__name__)
    return result


def family(entry):
    name=(entry['experiment'] or '').lower()
    pars=set((entry['parameters'] or '').split(','))
    if {'time_param','freq_param','avg_psd'}<=pars:
        return 'spectrum_map'
    if 'freq_param' in pars and any('psd' in p or 'fft' in p.lower() for p in pars):
        return 'spectrum_1d' if name.endswith('_1d') else 'spectrum_aux'
    if 'ring' in name and {'x','y'}<=pars:
        return 'ringupdown'
    if {'time_param','x','y'}<=pars:
        return 'time_trace'
    if name.startswith('conductance') or 'gvg' in name:
        return 'conductance'
    if 'chargesensing_mechanics' in name:
        return 'mechanical_sweep'
    return 'other'


def sampled_rows(conn,table,columns,where='',descending=False,limit=2,arguments=()):
    expressions=[]
    for column in columns:
        q=qname(column)
        expressions.extend([f'CASE WHEN typeof({q})="blob" AND length({q})>{SAMPLE_MAX_BYTES} THEN substr({q},1,512) ELSE {q} END AS {q}',
                            f'CASE WHEN typeof({q})="blob" THEN length({q}) ELSE NULL END AS {qname("__bytes_"+column)}'])
    rows=conn.execute('SELECT '+','.join(expressions)+' FROM '+qname(table)+' '+where+' ORDER BY id '+('DESC' if descending else 'ASC')+' LIMIT ?', (*arguments,limit)).fetchall()
    return [{column:compact(row[column],row['__bytes_'+column]) for column in columns} for row in rows]


def one_snapshot(record,suffix):
    values=[v for k,v in record['snapshot_values'].items() if k.endswith(suffix)]
    return values[0] if len(values)==1 else None


def main():
    manifest=json.loads((OUT/'manifest.json').read_text())
    standard={'run_id','exp_id','name','result_table_name','result_counter','run_timestamp','completed_timestamp','is_completed','parameters','guid','run_description','snapshot','captured_run_id','captured_counter','parent_datasets'}
    records=[]
    with sqlite3.connect(DB.as_uri()+'?mode=ro',uri=True) as conn:
        conn.execute('PRAGMA query_only=ON')
        conn.row_factory=sqlite3.Row
        for entry in manifest['runs']:
            row=dict(conn.execute('SELECT * FROM runs WHERE run_id=?',(entry['run_id'],)).fetchone())
            record={**entry,'family':family(entry),'is_completed':bool(row['is_completed'])}
            record['metadata']={k:compact(v) for k,v in row.items() if k not in standard and v is not None}
            snapshot=json.loads(row['snapshot']) if row['snapshot'] else {}
            flat=flatten_values(snapshot)
            record['snapshot_values']={k:v for k,v in flat.items() if re.search(r'qdac|oscs|demods|sigouts|sigins|auxouts|temp|cryostat|fridge|triton|gain|freq|enabled|rate|timeconstant|order',k,re.I)}
            record['run_description']=json.loads(row['run_description']) if row['run_description'] else None
            columns=[dict(c) for c in conn.execute('PRAGMA table_info('+qname(record['result_table_name'])+')')]
            record['table_columns']=columns
            names=[c['name'] for c in columns]
            record['first_rows']=sampled_rows(conn,record['result_table_name'],names)
            record['last_rows']=sampled_rows(conn,record['result_table_name'],names,descending=True)
            record['saved_data_present']=bool(record['first_rows'])
            record['max_result_id']=record['last_rows'][0]['id'] if record['last_rows'] else None
            record['sample']=[]
            for name in names:
                if name=='id':
                    continue
                samples=[]
                endpoint=record['max_result_id'] or 0
                ranges=[(1,min(2000,endpoint)),(max(1,endpoint-2000),endpoint),(max(1,endpoint//2-1000),min(endpoint,endpoint//2+1000))]
                for lower,upper in ranges:
                    if upper<lower:
                        continue
                    samples=sampled_rows(conn,record['result_table_name'],['id',name],where='WHERE id BETWEEN ? AND ? AND '+qname(name)+' IS NOT NULL',limit=1,arguments=(lower,upper))
                    if samples:
                        break
                record['sample'].append({'column':name,'values':[s[name] for s in samples],
                                        'sampling':'Indexed first/last/middle2000rows only; absent sample does not imply absent channel.'})
            name_temp=re.search(r'temp=([+-]?[0-9]+(?:\.[0-9]*)?(?:[eE][+-]?[0-9]+)?)',record['experiment'])
            mKlabels=[float(v) for v in re.findall(r'(?<![\d.])(\d+(?:\.\d+)?)\s*m[Kk]',record['experiment'])]
            record['temperature_labels']={'temperature_K_from_name':float(name_temp.group(1)) if name_temp else None,
                                          'temperature_mK_from_name':float(name_temp.group(1))*1000 if name_temp else None,
                                          'other_mK_labels_from_name':mKlabels,
                                          'metadata_temperature_values':{k:v for k,v in record['metadata'].items() if 'temp' in k.lower()}}
            records.append(record)
            if len(records)%25==0:
                print('METADATA_PROGRESS',len(records),'of',len(manifest['runs']),'last_run_id',record['run_id'],flush=True)
        for index,record in enumerate(records):
            before=[r for r in records[:index] if r['family']=='conductance']
            after=[r for r in records[index+1:] if r['family']=='conductance']
            record['preceding_conductance_run_id']=before[-1]['run_id'] if before else None
            record['following_conductance_run_id']=after[0]['run_id'] if after else None
            following=records[index+1] if index+1<len(records) else None
            record['next_1d_run_id']=following['run_id'] if record['family']=='spectrum_map' and following and following['family']=='spectrum_1d' else None
    dump(OUT/'detailed_inventory.json',{'database':str(DB),'timezone':'Europe/Paris','query_only':True,'runs':records})
    for label,predicate in [('spectra_metadata',lambda r:r['family'].startswith('spectrum')),
                            ('conductance_metadata',lambda r:r['family']=='conductance'),
                            ('ringupdown_metadata',lambda r:r['family'] in ('ringupdown','time_trace'))]:
        dump(OUT/(label+'.json'),[r for r in records if predicate(r)])
    spectra=[]
    for number,r in enumerate((r for r in records if r['target_date'] and r['family']=='spectrum_map'),1):
        first=r['first_rows'];last=r['last_rows'];md=r['metadata']
        f_sample=next((s['values'][0] for s in r['sample'] if s['column']=='freq_param' and s['values']),None)
        array_storage=isinstance(f_sample,dict) and 'shape' in f_sample
        if array_storage:
            nf=int(np.prod(f_sample['shape']))
            df=None
        elif len(first)>1:
            df=first[1]['freq_param']-first[0]['freq_param']
            nf=int(round((last[0]['freq_param']-first[0]['freq_param'])/df))+1 if df else None
        else:
            nf=df=None
        nburst=md.get('nr_bursts')
        nno=md.get('nr_reps_nodrive',md.get('nr_reps'))
        ndrive=md.get('nr_reps_drive',0)
        expected=int((nno+ndrive)*nburst) if nburst is not None and nno is not None and ndrive is not None else None
        endpoint=r['max_result_id']
        candidate_frames=endpoint if array_storage else endpoint//nf if endpoint and nf else 0
        state='empty' if not r['saved_data_present'] else 'endpoint_matches_expected_frames' if expected==candidate_frames else 'partial_or_unexpected_endpoint'
        spectra.append({'spectrum_number':number,'run_id':r['run_id'],'start_local':r['start_local'],'end_local':r['end_local'],
                        'experiment':r['experiment'],'table':r['result_table_name'],'present':r['saved_data_present'],'state':state,
                        'storage':'array_blob' if array_storage else 'scalar','max_result_id':endpoint,
                        'frequency_points_candidate':nf,'frequency_saved_step_Hz':df,
                        'saved_frames_candidate':candidate_frames,'expected_frames_metadata':expected,
                        'expected_undriven_frames_metadata':int(nno*nburst) if nno is not None and nburst is not None else None,
                        'expected_driven_frames_metadata':int(ndrive*nburst) if ndrive is not None and nburst is not None else None,
                        'main_metadata':md,'temperature_labels':r['temperature_labels'],
                        'oscillator_Hz':{k.split('.')[-3]:v for k,v in r['snapshot_values'].items() if '.oscs.' in k and k.endswith('.freq')},
                        'snapshot_ch06_V':one_snapshot(r,'.ch06.parameters.dc_constant_V'),
                        'preceding_conductance_run_id':r['preceding_conductance_run_id'],
                        'following_conductance_run_id':r['following_conductance_run_id'],'next_1d_run_id':r['next_1d_run_id']})
    rings=[{'run_id':r['run_id'],'start_local':r['start_local'],'present':r['saved_data_present'],'max_result_id':r['max_result_id'],
            'metadata':r['metadata'],'preceding_conductance_run_id':r['preceding_conductance_run_id'],
            'snapshot_ch06_V':one_snapshot(r,'.ch06.parameters.dc_constant_V')} for r in records if r['target_date'] and r['family'] in ('ringupdown','time_trace')]
    target=[r for r in records if r['target_date']]
    signatures=collections.defaultdict(list)
    for r in target:
        signatures[(r['family'],tuple(c['name']+':'+c['type'] for c in r['table_columns']))].append(r['run_id'])
    summary={'database':str(DB),'timezone':'Europe/Paris','target_dates_local':['2025-03-21','2025-03-24'],
             'context_policy':manifest['context_policy'],'target_run_count':len(target),'spectra':spectra,'ringupdown':rings,
             'counts_by_family_availability':[{'family':f,'present':p,'count':n} for (f,p),n in collections.Counter((r['family'],r['saved_data_present']) for r in target).items()],
             'representative_schemas':[{'family':k[0],'columns_and_types':list(k[1]),'representative_run_id':v[0],'run_count':len(v)} for k,v in signatures.items()],
             'sampling_note':'Only metadata and indexed result endpoints/tiny column samples read. max_result_id is not asserted to equal COUNT(*) until streamed extraction verifies row counts.',
             'acquisition_conventions':'Frequency/time/state conventions will be independently verified during extraction. No January compression or frequency factor assumed.'}
    dump(OUT/'inventory_summary.json',summary)
    fields=['spectrum_number','run_id','start_local','storage','present','state','frequency_points_candidate','frequency_saved_step_Hz','saved_frames_candidate','expected_frames_metadata','preceding_conductance_run_id','next_1d_run_id']
    with (OUT/'spectrum_index.csv').open('w',newline='',encoding='utf-8') as handle:
        writer=csv.DictWriter(handle,fieldnames=fields);writer.writeheader();writer.writerows({k:r[k] for k in fields} for r in spectra)
    print('COUNTS',summary['counts_by_family_availability'],flush=True)
    print('SCHEMAS',summary['representative_schemas'],flush=True)
    for r in spectra:
        print('SPECTRUM',r['spectrum_number'],r['run_id'],r['storage'],r['frequency_points_candidate'],r['saved_frames_candidate'],r['expected_frames_metadata'],r['temperature_labels'],flush=True)


if __name__=='__main__':
    main()
