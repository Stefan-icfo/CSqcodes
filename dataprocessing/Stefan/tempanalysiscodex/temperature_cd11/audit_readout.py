import json
import sqlite3
from pathlib import Path
from inspect_runs import DB, OUT

fits=json.loads((OUT/'aligned_spectra'/'aligned_report.json').read_text())
def parameters(obj,path=''):
    if isinstance(obj,dict):
        if 'value' in obj and not isinstance(obj['value'],dict):
            yield path,obj['value']
        for k,v in obj.items():
            if k!='value' or isinstance(v,dict):
                yield from parameters(v,path+'/'+str(k))
    elif isinstance(obj,list):
        for i,v in enumerate(obj):
            yield from parameters(v,path+'/'+str(i))

rows={}
ids=sorted(set([r['spectrum_run'] for r in fits]+[r['conductance_run'] for r in fits]))
with sqlite3.connect(DB.as_uri()+'?mode=ro',uri=True) as c:
    c.execute('PRAGMA query_only=ON')
    for rid in ids:
        snap=c.execute('SELECT snapshot FROM runs WHERE run_id=?',(rid,)).fetchone()[0]
        values=dict(parameters(json.loads(snap)))
        selected={k:v for k,v in values.items() if ('sigouts' in k and any(p in k for p in ('/amplitudes','/enables','/on','/range'))) or ('demods3' in k and k.rsplit('/',1)[-1] in ('order','rate','timeconstant','freq')) or ('amplitude' in k.lower() and 'sigouts' not in k)}
        rows[rid]=selected
(OUT/'readout_snapshot_audit.json').write_text(json.dumps(rows,indent=2))
for r in fits:
    if r['kind']!='Thermal':continue
    s=rows[r['spectrum_run']]
    print(r['spectrum_number'],r['spectrum_run'],round(r['T_spectrum_mK'],2),{k.split('/zurich_')[-1]:v for k,v in s.items() if any(z in k for z in ('sigouts0_amplitudes0','sigouts1_amplitudes1','sigouts0_enables0','sigouts1_enables1')) or k.endswith('/on')},flush=True)
print('CB SETTINGS')
for rid in sorted(set(r['conductance_run'] for r in fits)):
    print(rid,{k.split('/zurich_')[-1]:v for k,v in rows[rid].items() if 'sigouts0_amplitudes0' in k})
