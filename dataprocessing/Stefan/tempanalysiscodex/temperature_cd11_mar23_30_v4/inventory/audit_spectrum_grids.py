"""Tiny full-grid/partner previews; no whole spectrum-map extraction."""
import json
from pathlib import Path
import sqlite3
import numpy as np
from probe_inventory import DB,OUT,qname


def main():
    preview=json.loads((OUT/'early_schema_summary.json').read_text())
    manifest=json.loads((OUT/'manifest.json').read_text())['runs']
    order={r['run_id']:i for i,r in enumerate(manifest)}
    reports=[]
    with sqlite3.connect(DB.as_uri()+'?mode=ro',uri=True) as c:
        c.execute('PRAGMA query_only=ON')
        for r in preview:
            if r['family']!='spectrum_map':
                continue
            base=manifest[order[r['run_id']]]
            partner=manifest[order[r['run_id']]+1]
            n=r['grid_probe']['frequency_points_candidate']
            initial=np.asarray(c.execute(f'SELECT time_param,freq_param,avg_psd FROM {qname(base["result_table_name"])} ORDER BY id LIMIT ?',(n,)).fetchall(),float)
            f=initial[:,1]
            columns={x[1] for x in c.execute('PRAGMA table_info('+qname(partner['result_table_name'])+')')}
            partner_rows=np.asarray(c.execute(f'SELECT freq_param,avg_avg_psd_nodrive FROM {qname(partner["result_table_name"])} ORDER BY id').fetchall(),float)
            pf=partner_rows[:,0]
            center=r['metadata']['center_freq']
            generator_fs=-2*(f[0]-center)+(f[1]-f[0])
            native_candidates=[]
            for exponent in range(10,21):
                native=(2**exponent)-1
                averaging=int(round((f[1]-f[0])*native/generator_fs))
                if averaging>=1 and abs(averaging*generator_fs/native-(f[1]-f[0]))<1e-6:
                    native_candidates.append(dict(native_fft_bins=native,magnitude_averaging_bins=averaging))
            scales=[]
            for factor in (1,.5):
                candidate=center+factor*(f-center)
                ids=np.searchsorted(candidate,pf)
                ids=np.clip(ids,0,len(candidate)-1)
                distances=np.abs(candidate[ids]-pf)
                prev=np.maximum(0,ids-1)
                better=np.abs(candidate[prev]-pf)<distances
                ids[better]=prev[better]
                distances=np.abs(candidate[ids]-pf)
                scales.append(dict(relative_frequency_factor=factor,max_matching_distance_Hz=float(distances.max()),
                    contiguous_subset=bool(np.all(np.diff(ids)==1)),first_native_index=int(ids[0]),last_native_index=int(ids[-1])))
            settings=r['snapshot_values']
            demod3={k.rsplit('.',1)[-1]:v for k,v in settings.items() if 'zurich_demods3.parameters' in k}
            report=dict(run_id=r['run_id'],partner_run_id=partner['run_id'],family=r['acquisition_family'],
                native_saved_bins=len(f),partner_bins=len(pf),native_saved_df_Hz=float(np.median(np.diff(f))),
                partner_saved_df_Hz=float(np.median(np.diff(pf))) if len(pf)>1 else None,
                native_span_Hz=float(np.ptp(f)),partner_span_Hz=float(np.ptp(pf)),
                native_relative_range_Hz=[float(f[0]-center),float(f[-1]-center)],
                partner_relative_range_Hz=[float(pf[0]-center),float(pf[-1]-center)],
                native_full_grid_ascending=bool(np.all(np.diff(f)>0)),
                center_freq_Hz=center,probe_freq_Hz=r['metadata']['probe_freq'],rlc_freq_Hz=r['metadata']['rlc_freq'],
                rbw_Hz=r['metadata']['rbw'],label_features=base['experiment'],
                partner_frequency_matching_candidates=scales,demod3=demod3,
                frequency_generator_sampling_Hz=float(generator_fs),
                native_grid_compression_candidates=native_candidates,
                compression_note='Geometry matches np.fft.fftfreq on an odd FFT grid, followed by magnitude averaging. It does not by itself establish physical frequency scaling.',
                physical_frequency_factor=None,physical_frequency_check='Pending matched stationary raw x/y PSD validation; acquisition labels alone are not sufficient.')
            reports.append(report)
            print('GRID',r['run_id'],'n',len(f),'pair',len(pf),'df',report['native_saved_df_Hz'],report['partner_saved_df_Hz'],'matching',scales,'demod3',demod3,flush=True)
    (OUT/'spectrum_grid_audit.json').write_text(json.dumps(reports,indent=2,allow_nan=False))


if __name__=='__main__':main()
