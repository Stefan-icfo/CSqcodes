import collections
import datetime as dt
import json
from pathlib import Path
import sqlite3

DB = Path(r'D:\databases CD11_D7_C1\CD11_D7_C1_part2.db')
OUT = Path(__file__).resolve().parent
CET = dt.timezone(dt.timedelta(hours=1))


def local(value):
    return dt.datetime.fromtimestamp(value, CET).isoformat() if value else None


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    with sqlite3.connect(DB.as_uri() + '?mode=ro', uri=True) as conn:
        conn.execute('PRAGMA query_only=ON')
        conn.row_factory = sqlite3.Row
        run_columns = [dict(row) for row in conn.execute('PRAGMA table_info(runs)')]
        print('RUN_COLUMNS', [row['name'] for row in run_columns], flush=True)
        start = dt.datetime(2025, 1, 16, tzinfo=CET).timestamp()
        stop = dt.datetime(2025, 1, 21, tzinfo=CET).timestamp()
        rows = conn.execute('''SELECT r.run_id,r.exp_id,e.name AS experiment,
            e.sample_name,r.name,r.result_table_name,r.run_timestamp,
            r.completed_timestamp,r.parameters
            FROM runs r JOIN experiments e ON r.exp_id=e.exp_id
            WHERE r.run_timestamp>=? AND r.run_timestamp<?
            ORDER BY r.run_timestamp,r.run_id''', (start, stop)).fetchall()
        runs = []
        for row in rows:
            record = dict(row)
            record['start_local'] = local(record['run_timestamp'])
            record['end_local'] = local(record['completed_timestamp'])
            runs.append(record)
        summary = collections.Counter((row['start_local'][:10], row['experiment']) for row in runs)
        for key, count in summary.items():
            print('GROUP', count, *key, flush=True)
        payload = {'database': str(DB), 'query_only': True,
                   'timezone': 'Europe/Paris, CET UTC+01:00 on measurement dates',
                   'run_columns': run_columns, 'runs': runs}
        (OUT / 'manifest.json').write_text(json.dumps(payload, indent=2), encoding='utf-8')
        print('TOTAL_RUNS', len(runs), 'MIN_ID', min(row['run_id'] for row in runs),
              'MAX_ID', max(row['run_id'] for row in runs), flush=True)


if __name__ == '__main__':
    main()
