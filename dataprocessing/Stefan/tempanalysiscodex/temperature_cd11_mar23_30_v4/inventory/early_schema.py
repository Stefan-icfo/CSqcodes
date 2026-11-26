import json
from pathlib import Path
import re
import sqlite3
from probe_inventory import DB,OUT,qname
from detailed_inventory import compact,flatten,useful,candidate_grid,named_temperature


def main():
    manifest=json.loads((OUT/'manifest.json').read_text())
    chosen={}
    for r in manifest['runs']:
        if r['family']=='spectrum_map':
            label=r['experiment']
            key=(r['start_local'][:10],'divide_freq_by_half' in label,'nomask' in label,'zurichrange' in label)
            chosen.setdefault(str(key),r)
    for r in manifest['runs']:
        if r['family']=='conductance':
            key='conductance_RF' if '_RF_' in r['experiment'] or 'Conductance_rf' in r['experiment'] else 'conductance_LF'
            chosen.setdefault(key,r)
        if r['family'] in ('ringupdown','quadrature_trace'):
            chosen.setdefault(r['family'],r)
    output=[]
    with sqlite3.connect(DB.as_uri()+'?mode=ro',uri=True) as c:
        c.execute('PRAGMA query_only=ON');c.row_factory=sqlite3.Row
        for key,r in chosen.items():
            source=dict(c.execute('SELECT * FROM runs WHERE run_id=?',(r['run_id'],)).fetchone())
            settings={k:compact(v) for k,v in flatten(json.loads(source['snapshot'])) if useful(k)}
            core={'run_id','exp_id','name','result_table_name','result_counter','run_timestamp','completed_timestamp','is_completed','parameters','guid','snapshot','run_description','parent_datasets','captured_run_id','captured_counter'}
            m={k:compact(v) for k,v in source.items() if k not in core and v is not None}
            table=qname(r['result_table_name'])
            columns=[dict(x) for x in c.execute('PRAGMA table_info('+table+')')]
            samples={}
            if r['family']=='conductance':
                for name in ('QDAC_ch06_dc_constant_V','V_r','Phase','V_r_sens','Phase_sens','G'):
                    if name in {x['name'] for x in columns}:
                        rows=c.execute(f'SELECT {qname(name)} FROM {table} WHERE {qname(name)} IS NOT NULL ORDER BY id LIMIT 3').fetchall()
                        samples[name]=[compact(x[0]) for x in rows]
            if r['family'] in ('ringupdown','quadrature_trace'):
                for name in ('x','y','x_proxy','y_proxy','time_since_burst_start'):
                    if name in {x['name'] for x in columns}:
                        rows=c.execute(f'SELECT time_param,{qname(name)} FROM {table} WHERE {qname(name)} IS NOT NULL ORDER BY id LIMIT 8').fetchall()
                        samples[name]=[[compact(x[0]),compact(x[1])] for x in rows]
            record=dict(acquisition_family=key,run_id=r['run_id'],family=r['family'],experiment=r['experiment'],
                start_local=r['start_local'],temperature_from_name=named_temperature(r['experiment']),
                table_columns=columns,metadata=m,snapshot_values=settings,tiny_channel_samples=samples)
            if r['family']=='spectrum_map':
                record['grid_probe']=candidate_grid(c,r)
                print('SPECTRUM',r['run_id'],key,record['grid_probe'],'META',{k:v for k,v in m.items() if any(s in k for s in ('freq','rbw','burst','rep','amp','filter'))},flush=True)
            else:
                print('CHANNELS',r['run_id'],r['family'],'samples',samples,flush=True)
            output.append(record)
    (OUT/'early_schema_summary.json').write_text(json.dumps(output,indent=2,allow_nan=False))


if __name__=='__main__':main()
