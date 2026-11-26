"""Read-only spectrum extraction preserving all saved bins and all frames.

No shape fit, amplitude cut, frequency-axis correction, or second compression.
Each run is cached separately. SQLite results are streamed to float64 memmaps.
"""
import argparse
import io
import json
import os
from pathlib import Path
import sqlite3
import time

import numpy as np

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'spectra'
EXTRACTION_VERSION=2


def qname(value):
    return '"'+value.replace('"','""')+'"'


def dump(path,obj):
    path.write_text(json.dumps(obj,indent=2,allow_nan=False),encoding='utf-8')


def decoded(value):
    return np.load(io.BytesIO(value),allow_pickle=False) if isinstance(value,bytes) else np.asarray(value)


def snapshot_value(record,suffix):
    found=[v for k,v in record['snapshot_values'].items() if k.endswith(suffix)]
    return found[0] if len(found)==1 else None


def read_pair(conn,table,xcol,ycol):
    xparts=[];yparts=[]
    cursor=conn.execute(f'SELECT {qname(xcol)},{qname(ycol)} FROM {qname(table)} WHERE {qname(ycol)} IS NOT NULL ORDER BY id')
    while True:
        rows=cursor.fetchmany(10000)
        if not rows:
            break
        for x,y in rows:
            xa,ya=decoded(x).reshape(-1),decoded(y).reshape(-1)
            if xa.size==1 and ya.size>1:
                xa=np.full(ya.size,xa[0])
            if xa.size!=ya.size:
                raise ValueError((table,xcol,ycol,xa.shape,ya.shape))
            xparts.append(xa);yparts.append(ya)
    return (np.concatenate(xparts).astype(float),np.concatenate(yparts).astype(float)) if xparts else (np.array([]),np.array([]))


def extract(run_ids=None):
    OUT.mkdir(exist_ok=True)
    inv=json.loads((ROOT/'inventory/inventory_summary.json').read_text())
    meta={r['run_id']:r for r in json.loads((ROOT/'inventory/spectra_metadata.json').read_text())}
    all_records=json.loads((ROOT/'inventory/detailed_inventory.json').read_text())['runs']
    summaries=[]
    with sqlite3.connect(Path(inv['database']).as_uri()+'?mode=ro',uri=True) as conn:
        conn.execute('PRAGMA query_only=ON')
        for item in inv['spectra']:
            rid=item['run_id']
            if run_ids is not None and rid not in run_ids:
                continue
            if not item['present']:
                summaries.append({k:item[k] for k in ('spectrum_number','run_id','present','state')})
                continue
            destination=OUT/str(rid);destination.mkdir(exist_ok=True)
            summary_path=destination/'extraction.json'
            if summary_path.exists():
                cached=json.loads(summary_path.read_text())
                if cached.get('extraction_version')==EXTRACTION_VERSION:
                    summaries.append(cached);print('cached',rid,flush=True);continue
            started=time.monotonic();r=meta[rid];md=r['metadata'];n=item['frequency_points_candidate']
            table=qname(r['result_table_name']);upper=r['max_result_id']
            if item['storage']=='scalar':
                first=np.asarray(conn.execute(f'SELECT time_param,freq_param,avg_psd FROM {table} ORDER BY id LIMIT ?',(n,)).fetchall(),dtype=float)
                if first.shape!=(n,3) or np.ptp(first[:,0])!=0 or not np.all(np.diff(first[:,1])>0):
                    raise ValueError(f'First-frame/grid inference failed forrun{rid}:shape{first.shape},candidate{n}')
                f=first[:,1];frames=(upper+n-1)//n
                values=np.lib.format.open_memmap(destination/'psd_saved.npy',mode='w+',dtype=np.float64,shape=(frames,n));values[:]=np.nan
                frequencies=np.lib.format.open_memmap(destination/'frequency_frames_saved_Hz.npy',mode='w+',dtype=np.float64,shape=(frames,n));frequencies[:]=np.nan
                flat=values.reshape(-1);fflat=frequencies.reshape(-1)
                times=np.full(frames,np.nan);offset=0;contiguous=True;shared=True;constant_time_per_frame=True
                cursor=conn.execute(f'SELECT id,time_param,freq_param,avg_psd FROM {table} ORDER BY id')
                while True:
                    rows=cursor.fetchmany(50000)
                    if not rows:
                        break
                    block=np.asarray(rows,dtype=float);count=len(block);indices=offset+np.arange(count);frameids=indices//n;binids=indices%n
                    contiguous=contiguous and np.array_equal(block[:,0],indices+1)
                    begin=binids==0;times[frameids[begin]]=block[begin,1]
                    constant_time_per_frame=constant_time_per_frame and np.array_equal(block[:,1],times[frameids])
                    shared=shared and np.array_equal(block[:,2],f[binids])
                    flat[offset:offset+count]=block[:,3];fflat[offset:offset+count]=block[:,2];offset+=count
                if offset!=upper or not contiguous:
                    raise ValueError(f'Noncontiguous indexed rows require explicit sparse-frame handling:run{rid},saved{offset},endpoint{upper}')
                frame_lengths=np.minimum(n,np.maximum(0,offset-n*np.arange(frames))).astype(int)
                frequencies.flush();values.flush()
            else:
                # For QCoDeS array parameters one result row may contain a full
                # frequency vector (or several frames); decode NPY, never coerce
                # an encoded byte string directly into floating-point values.
                firstrow=conn.execute(f'SELECT time_param,freq_param,avg_psd FROM {table} ORDER BY id LIMIT1'.replace('LIMIT1','LIMIT 1')).fetchone()
                f=decoded(firstrow[1]).reshape(-1);n=len(f);frames=upper
                values=np.lib.format.open_memmap(destination/'psd_saved.npy',mode='w+',dtype=np.float64,shape=(frames,n))
                frequencies=np.lib.format.open_memmap(destination/'frequency_frames_saved_Hz.npy',mode='w+',dtype=np.float64,shape=(frames,n))
                times=np.empty(frames);shared=True;contiguous=True;constant_time_per_frame=True;offset=0
                for row in conn.execute(f'SELECT id,time_param,freq_param,avg_psd FROM {table} ORDER BY id'):
                    current_f=decoded(row[2]).reshape(-1);current_y=decoded(row[3]).reshape(-1);current_t=decoded(row[1]).reshape(-1)
                    if len(current_f)!=n or len(current_y)!=n or current_t.size not in (1,n):
                        raise ValueError(f'Array row shape changes require a ragged cache:run{rid},row{row[0]}')
                    times[offset]=current_t[0];constant_time_per_frame=constant_time_per_frame and np.all(current_t==current_t[0])
                    shared=shared and np.array_equal(current_f,f);contiguous=contiguous and row[0]==offset+1
                    values[offset]=current_y;frequencies[offset]=current_f;offset+=1
                frame_lengths=np.full(frames,n,dtype=int);offset*=n;values.flush();frequencies.flush()
            resets=(np.flatnonzero(np.diff(times)<0)+1).tolist();expected_drive=item['expected_driven_frames_metadata'] or 0
            if expected_drive==0:
                no_count=frames;drive_count=0;state_basis='All frames labelledundriven byacquisition family andzero nr_reps_drive; no data-amplitude state inference.'
            elif len(resets)==1:
                no_count=resets[0];drive_count=frames-no_count;state_basis='Single saved-time reset separates undriven/driven insertion blocks.'
            else:
                raise ValueError(f'Cannot independently splitdriven frames:run{rid},resets{resets},expecteddrive{expected_drive}')
            np.save(destination/'frequency_saved_Hz.npy',f);np.save(destination/'frequency_comparable_saved_Hz.npy',f)
            np.save(destination/'time_saved_s.npy',times);np.save(destination/'frame_lengths.npy',frame_lengths)
            # Comparable is exactly the saved observable in this campaign.
            # A hard link keeps APIs compatible without duplicate PSD storage.
            comparable_path=destination/'psd_comparable_saved.npy'
            if not comparable_path.exists():
                try:
                    os.link(destination/'psd_saved.npy',comparable_path)
                except OSError:
                    comparable=np.lib.format.open_memmap(comparable_path,mode='w+',dtype=np.float64,shape=values.shape)
                    for begin in range(0,frames,50):
                        comparable[begin:begin+50]=values[begin:begin+50]
                    comparable.flush();del comparable
            mean_no=np.nanmean(values[:no_count],axis=0,dtype=np.float64)
            mean_drive=np.nanmean(values[no_count:],axis=0,dtype=np.float64) if drive_count else np.full(n,np.nan)
            np.savez(destination/'means.npz',f=f,no=mean_no,drive=mean_drive,cf=f,comparable_no=mean_no,comparable_drive=mean_drive)
            anchor=md.get('freq_mech_corrected',md.get('center_freq'))
            if anchor is None:
                anchor=snapshot_value(r,'.zurich_oscs1.parameters.freq')
            actual_demod=snapshot_value(r,'.zurich_demods3.parameters.freq')
            rf=md.get('freq_rf_',md.get('probe_freq'));actual_carrier=rf+actual_demod if rf is not None and actual_demod is not None else None
            physical_candidates=[]
            if anchor is not None:
                relative=f-anchor;np.save(destination/'frequency_relative_saved_Hz.npy',relative)
                for alpha in (.5,1.):
                    tag='alpha0p5' if alpha==.5 else 'alpha1'
                    np.save(destination/f'frequency_physical_offset_{tag}_Hz.npy',alpha*relative)
                    if actual_carrier is not None:
                        np.save(destination/f'frequency_physical_absolute_{tag}_Hz.npy',actual_carrier+alpha*relative)
                    physical_candidates.append({'alpha_physical_per_saved':alpha,'saved_axis_anchor_Hz':anchor,
                                                'actual_RF_plus_demod3_carrier_Hz':actual_carrier,
                                                'demod3_frequency_provenance':'QCoDeS snapshot only; may be stale.',
                                                'carrier_consistent_with_recorded_mode':abs(actual_carrier-anchor)<1e5 if actual_carrier is not None else False,
                                                'physical_offset_formula':'alpha*(f_saved-saved_axis_anchor)',
                                                'physical_absolute_formula':'freq_rf_+actual_demod3_frequency+alpha*(f_saved-saved_axis_anchor)',
                                                'candidate_only':True})
            partner=meta.get(item.get('next_1d_run_id'));checks={};arrays={}
            if partner and partner['saved_data_present']:
                for column in ('avg_avg_psd_nodrive','avg_avg_psd_drive'):
                    if column not in {c['name'] for c in partner['table_columns']}:
                        continue
                    px,py=read_pair(conn,partner['result_table_name'],'freq_param',column)
                    arrays[column+'_f']=px;arrays[column]=py
                    target=mean_no if column.endswith('nodrive') else mean_drive
                    mappings=[]
                    if np.isfinite(target).all() and len(px):
                        for factor in (.5,1.,2.):
                            candidate=anchor+factor*(f-anchor) if anchor is not None else factor*f
                            right=np.searchsorted(candidate,px).clip(0,len(candidate)-1)
                            left=(right-1).clip(0,len(candidate)-1)
                            indices=np.where(np.abs(candidate[left]-px)<np.abs(candidate[right]-px),left,right)
                            distance=np.abs(candidate[indices]-px)
                            if np.max(distance)<=max(1e-6,abs(float(np.median(np.diff(f))))*1e-7):
                                difference=float(np.max(np.abs(py-target[indices]))/max(np.max(np.abs(py)),1e-300))
                                mappings.append({'main_to_1d_coordinate_factor':factor,'matched_partner_bins':len(px),
                                                 'main_bin_indices_start_end':[int(indices[0]),int(indices[-1])],
                                                 'maximum_frequency_distance_Hz':float(distance.max()),
                                                 'PSD_relative_difference':difference})
                                if factor==1.:
                                    checks[column]=difference
                        checks[column+'_coordinate_mappings']=mappings
                    if not mappings:
                        checks[column+'_mapping_note']='No exact full/subset coordinate match for factors0.5,1,2; retained separately without forcing alignment.'
                np.savez(destination/'partner.npz',**arrays)
            df=float(np.median(np.diff(f)));rbw=md.get('rbw');dt=float(np.median(np.diff(times[:no_count]))) if no_count>1 else None
            summary={'extraction_version':EXTRACTION_VERSION,'spectrum_number':item['spectrum_number'],'run_id':rid,'present':True,'state':item['state'],'storage':item['storage'],
                     'frequency_points':n,'saved_rows_verified':offset,'frames_verified':frames,'undriven_frames':no_count,'driven_frames':drive_count,
                     'frame_lengths_complete':bool(np.all(frame_lengths==n)),'frame_length_min':int(frame_lengths.min()),
                     'frequency_grid_shared':bool(shared),'constant_time_within_frames':bool(constant_time_per_frame),'indexed_rows_contiguous':bool(contiguous),
                     'duplicate_time_switch_frame':resets,'saved_df_Hz':df,'saved_frequency_min_Hz':float(f.min()),'saved_frequency_max_Hz':float(f.max()),
                     'saved_time_step_s':dt,'nominal_burst_duration_s':1/rbw if rbw else None,
                     'apparent_frequency_compression_factor_df_over_RBW':df/rbw if rbw else None,
                     'expected_frames_metadata':item['expected_frames_metadata'],'actual_minus_expected_frames':frames-item['expected_frames_metadata'] if item['expected_frames_metadata'] is not None else None,
                     'state_basis':state_basis,'start_local':r['start_local'],'start_unix':r['run_timestamp'],'end_local':r['end_local'],'completed_unix':r['completed_timestamp'],
                     'partner_run_id':item.get('next_1d_run_id'),'partner_relative_checks':checks,'metadata':md,'gateamp_instrument_V':md.get('gateampatinstr'),
                     'preceding_conductance_run_id':item['preceding_conductance_run_id'],'temperature_labels':item['temperature_labels'],
                     'saved_axis_anchor_Hz':anchor,'actual_demod3_frequency_Hz':actual_demod,'RF_frequency_Hz':rf,'actual_carrier_minus_saved_anchor_Hz':actual_carrier-anchor if actual_carrier is not None and anchor is not None else None,
                     'demod3_frequency_provenance':'Snapshot only; stale/implausible early snapshots retained as candidates, not established acquisition carrier.',
                     'physical_frequency_candidates':physical_candidates,'frequency_convention_status':'Unresolved until contemporaneous drive/ring/FFT checks; no axis scaling applied to saved PSD.',
                     'snapshot_demod3_rate_Hz':snapshot_value(r,'.zurich_demods3.parameters.rate'),
                     'snapshot_demod3_timeconstant_s':snapshot_value(r,'.zurich_demods3.parameters.timeconstant'),
                     'extraction_seconds':round(time.monotonic()-started,2),
                     'note':'All savedbins andallframes preserved in float64, includingDAQframes beyondmetadata burstcounts. No secondcompression, signalstrengthcut, backgroundsubtraction, orLorentzianfit.'}
            dump(summary_path,summary);summaries.append(summary)
            print(rid,'frames',no_count,'+',drive_count,'bins',n,'partnercheck',checks,'seconds',summary['extraction_seconds'],flush=True)
            del values,frequencies
            if item['storage']=='scalar':
                del flat,fflat
            dump(OUT/'extraction_summary.json',summaries)
    dump(OUT/'extraction_summary.json',summaries)
    return summaries


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run-id',type=int,action='append',help='Extract only specified run IDs for an initial inspection; defaultall78candidates.')
    args=parser.parse_args();extract(set(args.run_id) if args.run_id else None)
