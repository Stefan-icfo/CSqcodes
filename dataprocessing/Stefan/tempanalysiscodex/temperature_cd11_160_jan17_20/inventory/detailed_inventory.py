import collections
import datetime as dt
import io
import json
from pathlib import Path
import re
import sqlite3

import numpy as np

from probe_inventory import DB, OUT, local


def flatten_values(obj, path=''):
    result = {}
    if isinstance(obj, dict):
        if 'value' in obj:
            result[path] = obj['value']
        for key, value in obj.items():
            if key != 'value':
                result.update(flatten_values(value, path + '.' + key if path else key))
    return result


def compact(value):
    if isinstance(value, bytes):
        try:
            array = np.load(io.BytesIO(value), allow_pickle=False)
            flat = array.reshape(-1)
            return {'stored_bytes': len(value), 'dtype': str(array.dtype), 'shape': list(array.shape),
                    'first': flat[:3].tolist(), 'last': flat[-3:].tolist(),
                    'min': float(np.nanmin(array)) if array.size else None,
                    'max': float(np.nanmax(array)) if array.size else None}
        except Exception:
            return {'stored_bytes': len(value), 'binary_prefix': value[:20].hex()}
    return value


def qname(text):
    return '"' + text.replace('"', '""') + '"'


def family(record):
    experiment = record['experiment'].lower()
    if 'drive_nodrive_spectrum' in experiment or 'nodrive_spectrum' in experiment:
        return 'spectrum_1d' if experiment.endswith('_1d') else 'spectrum_map'
    if 'ringupringdown' in experiment or 'ringupdown' in experiment:
        return 'ringupdown'
    if 'gvg_fittingandsitpos' in experiment or experiment.startswith('conductance_rf'):
        return 'conductance'
    return 'other'


def main():
    manifest = json.loads((OUT / 'manifest.json').read_text(encoding='utf-8'))
    base_columns = {row['name'] for row in manifest['run_columns'][:16]}
    records = []
    representative_tables = {}
    with sqlite3.connect(DB.as_uri() + '?mode=ro', uri=True) as conn:
        conn.execute('PRAGMA query_only=ON')
        conn.row_factory = sqlite3.Row
        for entry in manifest['runs']:
            row = dict(conn.execute('SELECT * FROM runs WHERE run_id=?', (entry['run_id'],)).fetchone())
            record = dict(entry)
            record['family'] = family(record)
            record['is_completed'] = bool(row['is_completed'])
            record['metadata'] = {key: compact(value) for key, value in row.items()
                                  if key not in base_columns and value is not None}
            snapshot = json.loads(row['snapshot']) if row['snapshot'] else {}
            flat = flatten_values(snapshot)
            record['snapshot_values'] = {key: value for key, value in flat.items()
                if re.search(r'qdac|ch0[1-9]|oscs|oscillators|demods|sigouts|auxouts|freq|amplitude|enabled|rate|timeconstant|order|temp|cryostat|fridge', key, re.I)
                and not isinstance(value, (dict, list))}
            record['run_description'] = json.loads(row['run_description']) if row['run_description'] else None
            table = qname(record['result_table_name'])
            cols = [dict(row) for row in conn.execute('PRAGMA table_info(' + table + ')')]
            record['table_columns'] = cols
            first_rows = conn.execute(f'SELECT * FROM {table} ORDER BY id LIMIT 2').fetchall()
            last_rows = conn.execute(f'SELECT * FROM {table} ORDER BY id DESC LIMIT 2').fetchall()
            record['first_rows'] = [{key: compact(value) for key, value in dict(item).items()} for item in first_rows]
            record['last_rows'] = [{key: compact(value) for key, value in dict(item).items()} for item in last_rows]
            record['saved_data_present'] = bool(first_rows)
            # max(id) is a cheap indexed endpoint; it is not asserted to equal COUNT(*).
            record['max_result_id'] = last_rows[0]['id'] if last_rows else None
            # Tiny samples only: no COUNT(*) on any result table.
            sample = []
            for col in cols:
                if col['name'] == 'id':
                    continue
                qcol = qname(col['name'])
                values = conn.execute(f'SELECT {qcol} FROM {table} WHERE {qcol} IS NOT NULL LIMIT 2').fetchall()
                sample.append({'column': col['name'], 'values': [compact(v[0]) for v in values]})
            record['sample'] = sample
            records.append(record)
            signature = (record['family'], tuple(col['name'] for col in cols))
            if signature not in representative_tables:
                representative_tables[signature] = record['run_id']
            if record['family'] in ('spectrum_map', 'ringupdown'):
                relevant = {key: value for key, value in record['snapshot_values'].items()
                            if re.search(r'ch06.*dc_constant|oscs.*freq|demods.*(rate|timeconstant|order)|sigouts.*(amplitude|enabled)', key)}
                print('RUN', record['run_id'], record['start_local'], record['family'],
                      record['experiment'], 'META', record['metadata'], 'SNAPSHOT', relevant, flush=True)
        for record in records:
            if record['family'] == 'spectrum_map':
                index = records.index(record)
                following = records[index + 1] if index + 1 < len(records) else None
                record['next_1d_run_id'] = following['run_id'] if following and following['family'] == 'spectrum_1d' else None
            if record['family'] in ('spectrum_map', 'ringupdown'):
                before = [item for item in records if item['family'] == 'conductance'
                          and item['run_timestamp'] <= record['run_timestamp']]
                after = [item for item in records if item['family'] == 'conductance'
                         and item['run_timestamp'] > record['run_timestamp']]
                record['preceding_conductance_run_id'] = before[-1]['run_id'] if before else None
                record['following_conductance_run_id'] = after[0]['run_id'] if after else None
        payload = {'database': str(DB), 'query_only': True, 'runs': records,
                   'representative_tables': [{'family': k[0], 'columns': list(k[1]), 'run_id': v}
                                             for k, v in representative_tables.items()]}
        (OUT / 'detailed_inventory.json').write_text(json.dumps(payload, indent=2), encoding='utf-8')
        (OUT / 'spectra_metadata.json').write_text(json.dumps([r for r in records if r['family'].startswith('spectrum')], indent=2), encoding='utf-8')
        (OUT / 'ringupdown_metadata.json').write_text(json.dumps([r for r in records if r['family'] == 'ringupdown'], indent=2), encoding='utf-8')
        (OUT / 'conductance_metadata.json').write_text(json.dumps([r for r in records if r['family'] == 'conductance'], indent=2), encoding='utf-8')
        print('COUNTS', dict(collections.Counter(r['family'] for r in records)), flush=True)
        print('REPRESENTATIVE_TABLES', payload['representative_tables'], flush=True)


if __name__ == '__main__':
    main()
