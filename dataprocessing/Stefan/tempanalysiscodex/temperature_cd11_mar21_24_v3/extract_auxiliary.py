"""Extract measured CB/sensitivity curves and mechanical sweeps, without fits."""
import json
from pathlib import Path
import sqlite3

import numpy as np
from extract_spectra import ROOT, read_pair, dump


def main():
    inventory=json.loads((ROOT/'inventory/detailed_inventory.json').read_text())
    records=inventory['runs'];summaries=[]
    with sqlite3.connect(Path(inventory['database']).as_uri()+'?mode=ro',uri=True) as conn:
        conn.execute('PRAGMA query_only=ON')
        for r in records:
            if r['family'] not in ('conductance','mechanical_sweep') or not r['saved_data_present']:
                continue
            folder=ROOT/'inventory'/('cb_data' if r['family']=='conductance' else 'mechanical_sweeps')
            folder.mkdir(exist_ok=True)
            independent='QDAC_ch06_dc_constant_V' if r['family']=='conductance' else 'zurich_oscs0_freq'
            arrays={};lengths={};common=None;shared=True
            for column in (c['name'] for c in r['table_columns']):
                if column in ('id',independent):
                    continue
                x,y=read_pair(conn,r['result_table_name'],independent,column)
                arrays[column+'_gate' if r['family']=='conductance' else column+'_frequency_RF_Hz']=x
                arrays[column]=y;lengths[column]=len(y)
                if len(x):
                    if common is None:
                        common=x
                    else:
                        shared=shared and np.array_equal(common,x)
            if common is not None:
                arrays['gate' if r['family']=='conductance' else 'frequency_RF_Hz']=common
            np.savez(folder/f'{r["run_id"]}.npz',**arrays)
            summary={'run_id':r['run_id'],'family':r['family'],'target_date':r['target_date'],'start_local':r['start_local'],
                     'points_by_channel':lengths,'all_channel_coordinates_identical':bool(shared),
                     'cache_path':str((folder/f'{r["run_id"]}.npz').relative_to(ROOT)),'metadata':r['metadata'],
                     'snapshot_values':r['snapshot_values'],'temperature_labels':r['temperature_labels'],
                     'note':'Measured arrays only; no CB slope fitting, background subtraction, or Lorentzian fit.'}
            if r['family']=='mechanical_sweep' and len(arrays.get('V_r',[])):
                index=int(np.argmax(arrays['V_r']))
                peak_RF=float(arrays['V_r_frequency_RF_Hz'][index]);mix=r['metadata'].get('mix_down_f',1250000.)
                summary['unsubtracted_maximum_V_r_RF_frequency_Hz']=peak_RF
                summary['unsubtracted_maximum_V_r_mechanical_frequency_candidate_Hz']=peak_RF+mix
                summary['frequency_candidate_caveat']='Maximum rawvoltage, not a fitted resonance; RF-to-mechanical candidate uses recorded mix_down_f or nominal1.25MHz fallback.'
            dump(folder/f'{r["run_id"]}.json',summary);summaries.append(summary)
            print(r['run_id'],r['family'],lengths,'shared_grid',shared,flush=True)
    dump(ROOT/'inventory/auxiliary_extraction_summary.json',summaries)


if __name__=='__main__':
    main()
