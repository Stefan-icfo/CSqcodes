"""Read-only bounded streaming: preserve every saved PSD bin and frame."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import sqlite3
import time

import numpy as np

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'spectra'
DB=Path(r'D:\databases CD11_D7_C1\CD11_D7_C1_part4.db')


def qname(value):return '"'+value.replace('"','""')+'"'


def decode(value):
    return np.load(io.BytesIO(value),allow_pickle=False) if isinstance(value,(bytes,bytearray,memoryview)) else np.asarray(value)


def save_json(path,obj):
    temporary=path.with_suffix(path.suffix+'.tmp')
    temporary.write_text(json.dumps(obj,indent=2,allow_nan=False))
    temporary.replace(path)


def references():
    manifest=json.loads((ROOT/'inventory/manifest.json').read_text())['runs']
    indices={r['run_id']:i for i,r in enumerate(manifest)}
    if (ROOT/'inventory/spectra_metadata.json').exists():
        meta=json.loads((ROOT/'inventory/spectra_metadata.json').read_text())
        return {r['run_id']:r for r in meta},manifest,indices
    early=json.loads((ROOT/'inventory/early_schema_summary.json').read_text())
    meta={}
    for r in early:
        if r['family']!='spectrum_map':continue
        item={**manifest[indices[r['run_id']]],**r}
        item['saved_data_present']=r['grid_probe']['present']
        item['max_result_id']=r['grid_probe']['max_result_id']
        item['next_1d_run_id']=manifest[indices[r['run_id']]+1]['run_id']
        item['acquisition_label_features']=dict(divide_freq_by_half='divide_freq_by_half' in item['experiment'],nomask='nomask' in item['experiment'],zurichrange='zurichrange' in item['experiment'])
        meta[r['run_id']]=item
        partner=manifest[indices[r['run_id']]+1]
        meta[partner['run_id']]={**partner,'saved_data_present':True}
    return meta,manifest,indices


def stream_scalar(c,r,destination,n):
    table=qname(r['result_table_name'])
    rows=np.asarray(c.execute(f'SELECT id,time_param,freq_param,avg_psd FROM {table} ORDER BY id LIMIT ?',(n,)).fetchall(),float)
    assert len(rows)==n and np.ptp(rows[:,1])==0 and np.all(np.diff(rows[:,2])>0),(r['run_id'],'first-grid probe')
    f=rows[:,2]
    count_candidate=int(r['max_result_id'])
    assert count_candidate%n==0,(r['run_id'],'partial frame or incorrect candidate grid',count_candidate,n)
    frame_candidate=count_candidate//n
    psd=np.lib.format.open_memmap(destination/'psd_saved.npy',mode='w+',dtype=np.float64,shape=(frame_candidate,n))
    flat=psd.reshape(-1)
    times=np.empty(frame_candidate,float)
    frames_per_chunk=max(1,100000//n)
    cursor=c.execute(f'SELECT id,time_param,freq_param,avg_psd FROM {table} ORDER BY id')
    offset=0;frequency_error=0.;nan_count=0;negative_count=0
    while True:
        block=cursor.fetchmany(frames_per_chunk*n)
        if not block:break
        a=np.asarray(block,float)
        assert len(a)%n==0,(r['run_id'],'partial streamed frame')
        assert np.array_equal(a[:,0],np.arange(offset+1,offset+len(a)+1)),(r['run_id'],'noncontiguous result IDs')
        shaped=a.reshape(-1,n,4)
        assert np.all(np.ptp(shaped[:,:,1],axis=1)==0),(r['run_id'],'time changes within grid')
        error=float(np.max(abs(shaped[:,:,2]-f)))
        frequency_error=max(frequency_error,error)
        assert error<1e-6,(r['run_id'],'frequency grid changes',error)
        values=a[:,3]
        flat[offset:offset+len(a)]=values
        times[offset//n:(offset+len(a))//n]=shaped[:,0,1]
        nan_count+=int(np.count_nonzero(~np.isfinite(values)))
        negative_count+=int(np.count_nonzero(values<0))
        offset+=len(a)
    assert offset==count_candidate,(r['run_id'],'row count candidate mismatch',offset,count_candidate)
    psd.flush()
    return psd,f,times,dict(saved_rows_verified=offset,storage='scalar',row_ids_verified_contiguous=True,all_frequency_grids_max_error_Hz=frequency_error,nonfinite_psd_values=nan_count,negative_psd_values=negative_count)


def stream_blobs(c,r,destination,n):
    table=qname(r['result_table_name'])
    cursor=c.execute(f'SELECT id,time_param,freq_param,avg_psd FROM {table} WHERE avg_psd IS NOT NULL ORDER BY id')
    count_candidate=int(r['max_result_id'])
    psd=np.lib.format.open_memmap(destination/'psd_saved.npy',mode='w+',dtype=np.float64,shape=(count_candidate,n))
    f=None;times=[];ids=[];frequency_error=0
    for i,row in enumerate(cursor):
        fa=decode(row[2]).ravel();pa=decode(row[3]).ravel();ta=decode(row[1]).ravel()
        assert len(fa)==len(pa)==n,(r['run_id'],'heterogeneous BLOB frame sizes')
        if f is None:f=fa.copy()
        frequency_error=max(frequency_error,float(np.max(abs(fa-f))))
        assert frequency_error<1e-6
        assert len(ta) in (1,n) and np.ptp(ta)==0
        psd[i,:]=pa
        times.append(float(ta[0]));ids.append(int(row[0]))
    assert len(times)==count_candidate,(r['run_id'],'BLOB row count mismatch')
    psd.flush()
    return psd,f,np.array(times),dict(saved_rows_verified=len(times),storage='BLOB_array',row_ids_verified_contiguous=bool(np.array_equal(ids,np.arange(1,len(ids)+1))),all_frequency_grids_max_error_Hz=frequency_error)


def partner_check(c,partner,f,means,center,destination):
    if partner is None:return {}
    table=qname(partner['result_table_name'])
    columns={x[1] for x in c.execute('PRAGMA table_info('+table+')')}
    arrays={};checks={}
    for column,label in (('avg_avg_psd_nodrive','no'),('avg_avg_psd_drive','drive')):
        if column not in columns:continue
        # First check indexed endpoint rows; never scan a giant sparse trace column.
        first=c.execute(f'SELECT id,freq_param,{qname(column)} FROM {table} ORDER BY id LIMIT 16').fetchall()
        if not any(x[2] is not None for x in first):
            checks[column]={'present':False,'presence_check':'indexed first16rows'}
            continue
        all_rows=c.execute(f'SELECT freq_param,{qname(column)} FROM {table} ORDER BY id').fetchall()
        rows=[x for x in all_rows if x[1] is not None]
        if not rows:continue
        if isinstance(rows[0][0],bytes):
            pf=np.concatenate([decode(x[0]).ravel() for x in rows])
            pp=np.concatenate([decode(x[1]).ravel() for x in rows])
        else:
            a=np.asarray(rows,float);pf,pp=a[:,0],a[:,1]
        arrays[column+'_f']=pf;arrays[column]=pp
        candidates=[]
        for factor in (1.,.5):
            candidate=center+factor*(f-center)
            ids=np.searchsorted(candidate,pf);ids=np.clip(ids,0,len(candidate)-1)
            prev=np.maximum(0,ids-1)
            better=np.abs(candidate[prev]-pf)<np.abs(candidate[ids]-pf)
            ids[better]=prev[better]
            error=float(np.max(abs(candidate[ids]-pf)))
            value_error=None
            target=means.get(label)
            if target is not None and np.all(np.isfinite(target)) and error<1e-6:
                value_error=float(np.max(abs(target[ids]-pp))/max(float(np.max(abs(pp))),1e-300))
            candidates.append(dict(relative_frequency_factor=factor,max_coordinate_error_Hz=error,
                main_bin_indices_first=int(ids[0]),main_bin_indices_last=int(ids[-1]),
                contiguous_main_bin_subset=bool(np.all(np.diff(ids)==1)),
                mean_psd_relative_max_error=value_error))
        best=min(candidates,key=lambda x:x['max_coordinate_error_Hz'])
        checks[column]=dict(present=True,bins=len(pf),frequency_df_Hz=float(np.median(np.diff(pf))) if len(pf)>1 else None,
            mapping=best,mapping_candidates=candidates)
    np.savez(destination/'partner.npz',**arrays)
    return checks


def extract_run(c,r,partner,number):
    rid=r['run_id'];destination=OUT/str(rid);destination.mkdir(exist_ok=True)
    report_file=destination/'extraction.json'
    if report_file.exists():
        prior=json.loads(report_file.read_text())
        prior['snapshot_ch06_V']=r.get('snapshot_ch06_V')
        prior['preceding_conductance_run_id']=r.get('preceding_conductance_run_id')
        prior['following_conductance_run_id']=r.get('following_conductance_run_id')
        prior['snapshot_values']=r.get('snapshot_values')
        save_json(report_file,prior)
        print('CACHED',rid,flush=True)
        return prior
    start=time.monotonic()
    n=int(r['grid_probe']['frequency_points_candidate'])
    psd,f,times,checks=(stream_blobs if r['grid_probe']['storage']=='BLOB_array' else stream_scalar)(c,r,destination,n)
    resets=(np.flatnonzero(np.diff(times)<0)+1).tolist()
    cuts=[0]+resets+[len(times)]
    segment_id=np.repeat(np.arange(len(cuts)-1),np.diff(cuts))
    segment_means=[psd[cuts[i]:cuts[i+1]].mean(axis=0,dtype=np.float64) for i in range(len(cuts)-1)]
    hashes={};repeated=[]
    for i,row in enumerate(psd):
        digest=hashlib.sha256(row.tobytes()).digest()
        if digest in hashes:
            repeated.append([hashes[digest],i])
        else:
            hashes[digest]=i
    # Branch labels remain nominal: the stored 1D field is named 'nodrive'.
    no=segment_means[0]
    drive=np.mean(psd[cuts[1]:],axis=0,dtype=np.float64) if resets else np.full(n,np.nan)
    means=dict(f=f,no=no,drive=drive,cf=f,comparable_no=no,comparable_drive=drive)
    means.update({f'segment_{i}':m for i,m in enumerate(segment_means)})
    np.savez(destination/'means.npz',**means)
    np.save(destination/'frequency_saved_Hz.npy',f)
    np.save(destination/'frequency_comparable_saved_Hz.npy',f)
    np.save(destination/'time_saved_s.npy',times)
    np.save(destination/'frame_segment_id.npy',segment_id)
    m=r['metadata']
    center=float(m.get('center_freq',np.mean(f)))
    pair=partner_check(c,partner,f,means,center,destination)
    summary=dict(spectrum_number=number,run_id=rid,present=True,state='nominally_undriven' if not resets else 'time_reset_segments_pending_drive_assignment',
        frequency_points=n,frames_verified=len(times),undriven_frames=cuts[1],driven_frames=len(times)-cuts[1],
        duplicate_time_switch_frame=resets,all_time_reset_frames=resets,
        frame_segments=[dict(index=i,first_frame=cuts[i],last_frame_exclusive=cuts[i+1],frames=cuts[i+1]-cuts[i],
            first_saved_time_s=float(times[cuts[i]]),last_saved_time_s=float(times[cuts[i+1]-1])) for i in range(len(cuts)-1)],
        saved_df_Hz=float(np.median(np.diff(f))),saved_frequency_range_Hz=[float(f[0]),float(f[-1])],
        saved_time_step_s=float(np.median(np.diff(times[:cuts[1]]))) if cuts[1]>1 else None,
        nominal_burst_duration_s=None,start_local=r['start_local'],start_unix=r['run_timestamp'],end_local=r.get('end_local'),completed_unix=r.get('completed_timestamp'),
        partner_run_id=partner['run_id'] if partner else None,partner_relative_checks=pair,
        snapshot_ch06_V=r.get('snapshot_ch06_V'),temperature_from_name=r.get('temperature_from_name'),
        preceding_conductance_run_id=r.get('preceding_conductance_run_id'),following_conductance_run_id=r.get('following_conductance_run_id'),
        snapshot_values=r.get('snapshot_values'),
        unique_frame_hash_count=len(hashes),repeated_identical_frame_count=len(repeated),first_repeated_identical_frame_pairs=repeated[:12],
        gateamp_instrument_V=m.get('gateampatinstr'),metadata=m,
        acquisition_label_features=r.get('acquisition_label_features'),
        extraction_seconds=round(time.monotonic()-start,2),**checks,
        note='All stored bins/frames retained as float64 with no extra compression or filtering. Frequency axes are saved coordinates, not yet converted to physical offset. Branch state is nominal from stored nodrive naming, not proof of absence of a drive tone.')
    save_json(report_file,summary)
    print('EXTRACTED',rid,'frames',len(times),'bins',n,'resets',resets,'seconds',summary['extraction_seconds'],
        'partner',[(k,v.get('mapping',{}).get('mean_psd_relative_max_error')) for k,v in pair.items()],flush=True)
    return summary


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--runs',nargs='*',type=int)
    args=parser.parse_args()
    OUT.mkdir(exist_ok=True)
    meta,manifest,indices=references()
    maps=[r for r in manifest if r['family']=='spectrum_map']
    numbers={r['run_id']:i for i,r in enumerate(maps,1)}
    chosen=args.runs if args.runs else [r['run_id'] for r in maps]
    existing=json.loads((OUT/'extraction_summary.json').read_text()) if (OUT/'extraction_summary.json').exists() else []
    done={r['run_id']:r for r in existing}
    with sqlite3.connect(DB.as_uri()+'?mode=ro',uri=True) as c:
        c.execute('PRAGMA query_only=ON')
        for rid in chosen:
            r=meta[rid]
            if not r.get('saved_data_present',True):
                done[rid]=dict(spectrum_number=numbers[rid],run_id=rid,present=False)
                continue
            p=meta.get(r.get('next_1d_run_id'))
            done[rid]=extract_run(c,r,p,numbers[rid])
            save_json(OUT/'extraction_summary.json',[done[k] for k in sorted(done)])
    save_json(OUT/'extraction_summary.json',[done[k] for k in sorted(done)])
    print('TOTAL CACHED',len(done),'frames',sum(r.get('frames_verified',0) for r in done.values()),flush=True)


if __name__=='__main__':main()
