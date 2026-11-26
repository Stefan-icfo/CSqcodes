import json
import sqlite3
from detailed_inventory import DB, OUT, dump, flatten_values, qname, sampled_rows

manifest=json.loads((OUT/'manifest.json').read_text())
target=[r for r in manifest['runs'] if r['target_date']]
maps=[r for r in target if r['parameters']=='time_param,freq_param,avg_psd']
rings=[r for r in target if 'ringupringdown' in r['experiment']]
cb=[r for r in target if r['experiment'].startswith('Conductance_sens')]
chosen=[maps[0],maps[4],next(r for r in maps if 'temp=0.050' in r['experiment']),next(r for r in maps if 'temp=0.100' in r['experiment']),next(r for r in maps if r['start_local'][:10]=='2025-03-24'),rings[0],rings[-1],cb[-1]]
result=[]
with sqlite3.connect(DB.as_uri()+'?mode=ro',uri=True) as conn:
    conn.execute('PRAGMA query_only=ON');conn.row_factory=sqlite3.Row
    for entry in chosen:
        row=dict(conn.execute('SELECT * FROM runs WHERE run_id=?',(entry['run_id'],)).fetchone())
        names=[r['name'] for r in conn.execute('PRAGMA table_info('+qname(entry['result_table_name'])+')')]
        values=flatten_values(json.loads(row['snapshot'])) if row['snapshot'] else {}
        result.append({**entry,'metadata':{k:v for k,v in row.items() if k not in ('snapshot','run_description') and v is not None},
                       'schema':[dict(r) for r in conn.execute('PRAGMA table_info('+qname(entry['result_table_name'])+')')],
                       'first':sampled_rows(conn,entry['result_table_name'],names),
                       'last':sampled_rows(conn,entry['result_table_name'],names,descending=True),
                       'snapshot_selected':{k:v for k,v in values.items() if k.endswith('.freq') or any(s in k for s in ('.demods.','.ch06.parameters.dc_constant_V'))}})
dump(OUT/'quick_representatives.json',result)
for r in result:
    print(r['run_id'],r['experiment'],'FIRST',r['first'],'LAST',r['last'],flush=True)
