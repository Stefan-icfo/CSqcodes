import json
import sqlite3
import numpy as np
from inspect_runs import DB
from preview import ident

with sqlite3.connect(DB.as_uri() + '?mode=ro', uri=True) as c:
    c.execute('PRAGMA query_only=ON')
    for rid in (2944, 2945):
        table, params = c.execute('SELECT result_table_name,parameters FROM runs WHERE run_id=?', (rid,)).fetchone()
        print('RUN', rid, table, params)
        cols = [r[1] for r in c.execute(f'PRAGMA table_info({ident(table)})')]
        print('COLUMNS', cols)
        for col in cols:
            if col in ('id', 'time_param', 'freq_param'):
                continue
            n = c.execute(f'SELECT count(*) FROM {ident(table)} WHERE {ident(col)} IS NOT NULL').fetchone()[0]
            print('CHANNEL', col, 'N', n)
            if not n:
                continue
            sample = c.execute(f'SELECT * FROM {ident(table)} WHERE {ident(col)} IS NOT NULL LIMIT 1').fetchone()
            print('SAMPLE', [str(v)[:180] for v in sample])
            if 'time_param' in cols and 'freq_param' in cols:
                a = np.array(c.execute(f'SELECT time_param,freq_param FROM {ident(table)} WHERE {ident(col)} IS NOT NULL ORDER BY id').fetchall(), float)
                t, f = np.unique(a[:, 0]), np.unique(a[:, 1])
                print('GRID', len(t), len(f), 'df Hz', np.median(np.diff(f)), 'times', t.tolist(), 'f bounds', f[[0, -1]].tolist())
