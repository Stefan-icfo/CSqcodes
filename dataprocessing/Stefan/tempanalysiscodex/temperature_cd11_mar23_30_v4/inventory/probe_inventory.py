"""Cheap read-only inventory for the March 23-30 2025 temperature analysis."""
from collections import Counter
from datetime import datetime
import json
from pathlib import Path
import re
import sqlite3
from zoneinfo import ZoneInfo

DB=Path(r'D:\databases CD11_D7_C1\CD11_D7_C1_part4.db')
OUT=Path(__file__).resolve().parent
TZ=ZoneInfo('Europe/Paris')
START=datetime(2025,3,23,tzinfo=TZ).timestamp()
STOP=datetime(2025,3,31,tzinfo=TZ).timestamp()


def local(ts):
    return datetime.fromtimestamp(ts,TZ).isoformat() if ts is not None else None


def qname(value):
    return '"'+value.replace('"','""')+'"'


def family(record):
    label=(record.get('experiment') or '').lower()
    params=(record.get('parameters') or '').lower()
    if 'ring' in label and ('time_param' in params or 'trace' in label):
        return 'ringupdown'
    if 'spectrum' in label or ('freq_param' in params and ('psd' in params or 'spectrum' in params)):
        if label.endswith('_1d') or 'avg_avg_psd' in params:
            return 'spectrum_1d'
        return 'spectrum_map'
    if 'gvg' in label or 'conductance' in label or ('gate' in params and ('conductance' in params or 'voltage' in params)):
        return 'conductance'
    if 'time_param' in params and re.search(r'\bx\b|\by\b',params):
        return 'quadrature_trace'
    if 'mechanic' in label and 'freq' in params:
        return 'mechanical_sweep'
    return 'other'


def main():
    OUT.mkdir(parents=True,exist_ok=True)
    with sqlite3.connect(DB.as_uri()+'?mode=ro',uri=True) as c:
        c.execute('PRAGMA query_only=ON')
        c.row_factory=sqlite3.Row
        columns=[dict(r) for r in c.execute('PRAGMA table_info(runs)')]
        select='''SELECT r.run_id,r.exp_id,e.name AS experiment,e.sample_name,
          r.name,r.result_table_name,r.run_timestamp,r.completed_timestamp,r.parameters
          FROM runs r JOIN experiments e ON r.exp_id=e.exp_id'''
        rows=[dict(r) for r in c.execute(select+' WHERE r.run_timestamp>=? AND r.run_timestamp<? ORDER BY r.run_timestamp,r.run_id',(START,STOP))]
        # Only the last three nearby chronological conductance contexts are retained.
        preceding=[dict(r) for r in c.execute(select+''' WHERE r.run_timestamp>=? AND r.run_timestamp<?
          AND (LOWER(e.name) LIKE '%gvg%' OR LOWER(e.name) LIKE '%conductance%')
          ORDER BY r.run_timestamp DESC,r.run_id DESC LIMIT 3''',(START-86400,START))]
        for r in rows+preceding:
            r['start_local']=local(r['run_timestamp'])
            r['end_local']=local(r['completed_timestamp'])
            r['family']=family(r)
            r['in_requested_range']=START<=r['run_timestamp']<STOP
        records=sorted(rows+preceding,key=lambda r:(r['run_timestamp'],r['run_id']))
        payload=dict(database=str(DB),query_only=True,timezone='Europe/Paris; CET before March30 02:00 local and CEST after03:00 local',
            start_local=local(START),stop_local_exclusive=local(STOP),elapsed_range_hours=(STOP-START)/3600,
            run_columns=columns,runs=records,context_before_range_run_ids=[r['run_id'] for r in preceding])
        (OUT/'manifest.json').write_text(json.dumps(payload,indent=2))
        summary=Counter((r['start_local'][:10],r['family']) for r in rows)
        print('TOTAL',len(rows),'ID RANGE',[min(r['run_id'] for r in rows),max(r['run_id'] for r in rows)] if rows else None,'CONTEXT',[r['run_id'] for r in preceding],flush=True)
        print('PER_DAY_FAMILY',dict(summary),flush=True)
        names=Counter((r['family'],re.sub(r'\d+(?:\.\d+)?','#',r['experiment'])) for r in rows)
        for (fam,name),count in names.items():
            print('GROUP',count,fam,name,flush=True)
        first={}
        for r in rows:
            if r['family'] not in first:
                table=qname(r['result_table_name'])
                cols=[dict(x) for x in c.execute('PRAGMA table_info('+table+')')]
                endpoints=[dict(x) for x in c.execute('SELECT * FROM '+table+' ORDER BY id LIMIT 1')]
                printable={k:(dict(type='BLOB',bytes=len(v),prefix=v[:8].hex()) if isinstance(v,bytes) else v) for k,v in endpoints[0].items()} if endpoints else {}
                print('SCHEMA',r['family'],r['run_id'],[(x['name'],x['type']) for x in cols],'FIRST',printable,flush=True)
                first[r['family']]=r['run_id']


if __name__=='__main__':main()
