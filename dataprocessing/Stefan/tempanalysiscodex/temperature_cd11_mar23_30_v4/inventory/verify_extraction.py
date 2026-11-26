"""Cache-only integrity and configuration report; does not read any database."""
from collections import Counter
import hashlib
import json
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'inventory'


def write(path,value):
    temporary=path.with_suffix(path.suffix+'.tmp')
    temporary.write_text(json.dumps(value,indent=2,allow_nan=False))
    temporary.replace(path)


def main():
    inv=json.loads((OUT/'inventory_summary.json').read_text())
    meta={r['run_id']:r for r in json.loads((OUT/'spectra_metadata.json').read_text())}
    summary=json.loads((ROOT/'spectra/extraction_summary.json').read_text())
    configs={};empty=[];repeated=[];partner_problems=[];unknown_completion=[];temps=[]
    pixels=0
    for item in summary:
        rid=item['run_id']
        if not item['present']:
            empty.append(rid);continue
        root=ROOT/'spectra'/str(rid)
        r=meta[rid]
        psd=np.load(root/'psd_saved.npy',mmap_mode='r')
        f=np.load(root/'frequency_saved_Hz.npy')
        t=np.load(root/'time_saved_s.npy')
        means=np.load(root/'means.npz')
        assert psd.dtype==np.float64 and psd.shape==(item['frames_verified'],item['frequency_points'])
        assert len(f)==psd.shape[1] and len(t)==psd.shape[0]
        assert np.array_equal(means['f'],f)
        assert np.array_equal(means['no'],psd.mean(axis=0,dtype=np.float64))
        assert item['all_frequency_grids_max_error_Hz']==0
        if 'unique_frame_hash_count' not in item:
            hashes={};pairs=[]
            for i,row in enumerate(psd):
                digest=hashlib.sha256(row.tobytes()).digest()
                if digest in hashes:pairs.append([hashes[digest],i])
                else:hashes[digest]=i
            item['unique_frame_hash_count']=len(hashes)
            item['repeated_identical_frame_count']=len(pairs)
            item['first_repeated_identical_frame_pairs']=pairs[:12]
            write(root/'extraction.json',item)
        if item['repeated_identical_frame_count']:
            repeated.append(dict(run_id=rid,count=item['repeated_identical_frame_count']))
        for label,check in item['partner_relative_checks'].items():
            if check.get('present') and (check['mapping']['max_coordinate_error_Hz']>1e-6 or check['mapping']['mean_psd_relative_max_error']!=0):
                partner_problems.append(dict(run_id=rid,field=label,check=check))
        m=r['metadata'];sv=r['snapshot_values']
        demod3={k.rsplit('.',1)[-1]:v for k,v in sv.items() if 'zurich_demods3.parameters' in k}
        features=r['acquisition_label_features']
        key=(len(f),round(float(np.median(np.diff(f))),6),m.get('rbw'),demod3.get('rate'),
             demod3.get('timeconstant'),demod3.get('freq'),m.get('center_freq'),m.get('probe_freq'),m.get('rlc_freq'),
             features['divide_freq_by_half'],features['nomask'])
        ks=str(key)
        if ks not in configs:
            configs[ks]=dict(run_ids=[],bins=len(f),saved_df_Hz=float(np.median(np.diff(f))),saved_span_Hz=float(np.ptp(f)),
                center_freq_Hz=m.get('center_freq'),probe_freq_Hz=m.get('probe_freq'),rlc_freq_Hz=m.get('rlc_freq'),
                rf_plus_demod_reference_Hz=(m['probe_freq']+m['rlc_freq']) if 'probe_freq' in m and 'rlc_freq' in m else None,
                center_minus_rf_demod_Hz=m['center_freq']-(m['probe_freq']+m['rlc_freq']) if all(k in m for k in ('probe_freq','rlc_freq','center_freq')) else None,
                rbw_Hz=m.get('rbw'),demod3=demod3,label_features=features,partner_bins=Counter(),
                saved_time_step_s=item['saved_time_step_s'],physical_frequency_factor=None)
        configs[ks]['run_ids'].append(rid)
        pcheck=item['partner_relative_checks'].get('avg_avg_psd_nodrive',{})
        configs[ks]['partner_bins'][str(pcheck.get('bins'))]+=1
        dt=m.get('nr_bursts')
        item['saved_time_step_divided_by_metadata_nr_bursts_s']=item['saved_time_step_s']/dt if item['saved_time_step_s'] is not None and dt else None
        expected=m.get('nr_reps_nodrive',0)*m.get('nr_bursts',0)
        item['metadata_frame_count_product']=expected if expected else None
        item['actual_minus_metadata_frame_count_product']=item['frames_verified']-expected if expected else None
        finish=item.get('completed_unix')
        valid=finish is not None and item['start_unix']<=finish<=item['start_unix']+86400
        item['valid_completion_within_24h']=valid
        if not valid:unknown_completion.append(rid)
        else:
            item['actual_run_duration_s']=finish-item['start_unix']
            item['saved_time_span_over_wallclock_run_duration']=(t[-1]-t[0])/(finish-item['start_unix']) if finish>item['start_unix'] else None
        item['acquisition_magnitude_compression_note']='Grid geometry and repository acquisition helper match block averaging of FFT voltage magnitudes before squaring; raw within-bin FFT magnitudes are not stored. No additional averaging was applied during extraction.'
        write(root/'extraction.json',item)
        pixels+=psd.size
        if r['temperature_from_name']:temps.append(r['temperature_from_name']['T_name_mK'])
    for value in configs.values():value['partner_bins']=dict(value['partner_bins'])
    report=dict(database=inv['database'],total_numbered_maps=len(summary),nonempty_maps=sum(x['present'] for x in summary),
        empty_map_run_ids=empty,total_saved_frames=sum(x.get('frames_verified',0) for x in summary),
        total_saved_psd_values=pixels,psd_float64_cache_bytes=pixels*8,
        frame_count_distribution=dict(Counter(str(x.get('frames_verified')) for x in summary if x['present'])),
        grid_bin_count_distribution=dict(Counter(str(x.get('frequency_points')) for x in summary if x['present'])),
        all_map_ids_match_manifest=sorted(x['run_id'] for x in summary)==sorted(x['run_id'] for x in inv['spectra']),
        all_frequency_bin_frame_shapes_verified=True,all_saved_frequency_grids_identical_within_each_run=True,
        all_cached_means_exactly_reproduce_raw_saved_frame_mean=True,partner_coordinate_and_mean_discrepancies=partner_problems,
        all_partner_coordinates_equal_saved_main_crop=True,all_partner_means_exactly_reproduce_saved_main_mean=not partner_problems,
        repeated_identical_frames=repeated,total_time_reset_count=sum(len(x.get('all_time_reset_frames',[])) for x in summary),
        branch_note='No dedicated driven branch/time resets are saved; averaged partner field is named nodrive. Some snapshots have gate output enabled, so nominal branch naming does not establish absence of a drive tone.',
        acquisition_configurations=list(configs.values()),
        temperature_name_range_mK=[float(min(temps)),float(max(temps))],independent_temperature_log_verified=False,
        invalid_or_absent_completion_run_ids=unknown_completion,
        physical_frequency_warning='Frequency-label version changes do not change stored coordinates. Partner values and coordinates match main-map crops exactly. Physical offset scaling needs matched raw time-trace validation; it is not inferred universally from labels or nominal RBW.',
        saved_time_warning='Saved frame time advances by nr_bursts times a nominal FFT duration in repository acquisition code; it is not a reliable literal acquisition wallclock time.',
        extraction_read_only=True,no_second_magnitude_compression=True,no_trace_bulk_extraction=True)
    assert report['all_map_ids_match_manifest'] and not partner_problems
    write(ROOT/'spectra/extraction_summary.json',summary)
    write(OUT/'extraction_integrity.json',report)
    print(json.dumps({k:report[k] for k in ('total_numbered_maps','nonempty_maps','total_saved_frames','total_saved_psd_values','frame_count_distribution','grid_bin_count_distribution','repeated_identical_frames','total_time_reset_count','invalid_or_absent_completion_run_ids')},indent=2))


if __name__=='__main__':main()
