"""Inventory March21-24,2025 in the explicitly selected database, read-only."""
import collections
import datetime as dt
import json
from pathlib import Path
import sqlite3
from zoneinfo import ZoneInfo

DB = Path(r'D:\databases CD11_D7_C1\CD11_D7_C1_part3.db')
OUT = Path(__file__).resolve().parent
TZ = ZoneInfo('Europe/Paris')
TARGET_START = dt.datetime(2025, 3, 21, tzinfo=TZ)
TARGET_STOP = dt.datetime(2025, 3, 25, tzinfo=TZ)


def local(value):
    return dt.datetime.fromtimestamp(value, dt.timezone.utc).astimezone(TZ).isoformat() if value else None


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    with sqlite3.connect(DB.as_uri() + '?mode=ro', uri=True) as conn:
        conn.execute('PRAGMA query_only=ON')
        conn.row_factory = sqlite3.Row
        columns = [dict(row) for row in conn.execute('PRAGMA table_info(runs)')]
        query = '''SELECT r.run_id,r.exp_id,e.name AS experiment,e.sample_name,r.name,
            r.result_table_name,r.run_timestamp,r.completed_timestamp,r.parameters
            FROM runs r JOIN experiments e ON r.exp_id=e.exp_id'''
        target = [dict(row) for row in conn.execute(query + '''
            WHERE r.run_timestamp>=? AND r.run_timestamp<? ORDER BY r.run_timestamp,r.run_id''',
            (TARGET_START.timestamp(), TARGET_STOP.timestamp()))]
        context = [dict(row) for row in conn.execute(query + '''
            WHERE r.run_timestamp<? ORDER BY r.run_timestamp DESC,r.run_id DESC LIMIT25'''.replace('LIMIT25','LIMIT 25'),
            (TARGET_START.timestamp(),))]
        rows = sorted(context + target, key=lambda r:(r['run_timestamp'], r['run_id']))
        for record in rows:
            record.update(start_local=local(record['run_timestamp']),end_local=local(record['completed_timestamp']),
                          target_date=TARGET_START.timestamp()<=record['run_timestamp']<TARGET_STOP.timestamp())
        payload = {'database': str(DB), 'query_only': True, 'timezone': 'Europe/Paris',
                   'target_start_local': TARGET_START.isoformat(), 'target_stop_exclusive_local': TARGET_STOP.isoformat(),
                   'context_policy': '25 immediately preceding records for chronological/CB context; target extraction remains March21-24 only.',
                   'run_columns': columns, 'runs': rows}
        (OUT/'manifest.json').write_text(json.dumps(payload,indent=2),encoding='utf-8')
        print('RUN_COLUMNS',[r['name'] for r in columns],flush=True)
        print('TARGET_RUNS',len(target),'CONTEXT_RUNS',len(context),flush=True)
        for (day,name),count in collections.Counter((r['start_local'][:10],r['experiment']) for r in rows if r['target_date']).items():
            print('GROUP',count,day,name,flush=True)
        for row in rows:
            if row['target_date']:
                print('RUN',row['run_id'],row['start_local'],row['experiment'],'PARAMS',row['parameters'],flush=True)


if __name__=='__main__':
    main()
