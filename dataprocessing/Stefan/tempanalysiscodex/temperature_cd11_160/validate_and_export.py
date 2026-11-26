"""Final numeric consistency checks and compact run-level export."""
from pathlib import Path
import json
import csv
import numpy as np

ROOT=Path(__file__).resolve().parent
OUT=ROOT.parents[2]/'output/pdf/temp analysis 160M'


def main():
    extraction=json.loads((ROOT/'spectra/extraction_summary.json').read_text())
    analysis=json.loads((ROOT/'spectra/analysis_summary.json').read_text())
    cbs=json.loads((ROOT/'conductance/calibrations.json').read_text())['calibrations']
    assert len(extraction)==len(analysis)==38
    assert [r['spectrum_number'] for r in extraction]==list(range(1,39))
    pairs={};verified_rows=0;verified_frames=0
    for r in extraction:
        if not r['present']:continue
        folder=ROOT/'spectra'/str(r['run_id']);psd=np.load(folder/'psd_saved.npy',mmap_mode='r')
        assert psd.shape==(r['frames_verified'],r['frequency_points'])
        assert psd.size==r['saved_rows_verified']
        assert r['undriven_frames']+r['driven_frames']==len(psd)
        verified_rows+=psd.size;verified_frames+=len(psd)
        path=folder/'partner.npz'
        if path.exists():
            partner=np.load(path);means=np.load(folder/'means.npz');errors={}
            for key,branch in [('avg_avg_psd_nodrive','no'),('avg_avg_psd_drive','drive')]:
                if key not in partner or branch=='drive' and not r['driven_frames']:continue
                target=means[branch] if len(partner[key])==len(means[branch]) else means['comparable_'+branch]
                if len(partner[key])!=len(target):continue
                relative=float(np.max(np.abs(partner[key]-target))/np.max(np.abs(partner[key])))
                assert relative<1e-6,(r['run_id'],key,relative)
                errors[key]=relative
            if errors:
                pairs[str(r['run_id'])]=errors
                r['partner_relative_checks']=errors
                (folder/'extraction.json').write_text(json.dumps(r,indent=2,allow_nan=False))
    assert len(pairs)==17, len(pairs)
    (ROOT/'spectra/extraction_summary.json').write_text(json.dumps(extraction,indent=2,allow_nan=False))
    native=json.loads((ROOT/'spectra/2071/extraction.json').read_text())
    means=np.load(ROOT/'spectra/2071/means.npz');observed=means['f'][np.argmax(means['drive'])]*.5
    m=native['metadata'];expected=m['freq_mech_corrected']-m['probe_freq']-m['rlc_freq']
    assert abs(observed-expected)<.25
    rows=[]
    for r in analysis:
        c=cbs[str(r['run_id'])]
        p=r.get('pooled_fit',{})
        rows.append(dict(spectrum_number=r['spectrum_number'],run_id=r['run_id'],saved_data_present=r['present'],
                         proper_mode=r.get('usable_mode',False),single_frame_partial=r.get('partial',False),
                         undriven_frames=r.get('undriven_frames',0),driven_frames=r.get('driven_frames',0),
                         T_MC_mK=r.get('T_mean_mK',c['temperature']['T_start_mK']),CB_run_id=c['conductance_run_id'],
                         gate_ch06_V=c['gate_V_used'],slope_G_S_per_V=c['local_slope'].get('slope_S_per_V'),
                         CB_same_temp_fresh=r.get('CB_match_eligible',False),area_comparable_W=r.get('primary_area_W'),
                         area_block_SEM_W=r.get('area_block_SEM_W'),
                         CB_scaled_area_W_Vg2_per_S2=r.get('CB_scaled_area_W_V2_S2'),
                         CB_scaled_model_min_W_Vg2_per_S2=r.get('CB_model_scaled_min_W_V2_S2'),
                         CB_scaled_model_max_W_Vg2_per_S2=r.get('CB_model_scaled_max_W_V2_S2'),
                         gamma_HWHM_physical_Hz=p.get('gamma_HWHM_Hz'),Q_spectral=r.get('Q_spectral'),
                         signed_negative_slice_count=r.get('signed_negative_slice_count'),
                         frequency_factor_physical_per_saved=.5 if r.get('usable_mode') else None,
                         quality_flags='; '.join(r.get('quality_flags',[]))))
    OUT.mkdir(parents=True,exist_ok=True)
    with (OUT/'CD11_D7_C1_160MHz_run_summary.csv').open('w',newline='',encoding='utf-8') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    report=dict(candidate_spectra=38,nonempty_maps=24,empty_maps=14,configuration_anomalies=[1995,2001],
                single_frame_partial=[2057],verified_saved_rows=int(verified_rows),verified_saved_frames=int(verified_frames),
                matched_1D_summaries=17,max_1D_relative_difference=max(v for pair in pairs.values() for v in pair.values()),
                per_run_1D_checks=pairs,native_drive2071_observed_physical_offset_Hz=float(observed),
                native_drive2071_recorded_physical_offset_Hz=float(expected),
                database_access='SQLite URI mode=ro; PRAGMA query_only=ON',
                note='All saved frames are retained. No SNR-based slice selection. Frequency factor for compressed data remains conditional.')
    (ROOT/'validation.json').write_text(json.dumps(report,indent=2,allow_nan=False))
    print(json.dumps({k:v for k,v in report.items() if k!='per_run_1D_checks'},indent=2))


if __name__=='__main__':main()
