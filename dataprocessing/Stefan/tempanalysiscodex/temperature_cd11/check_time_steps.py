import json
import sqlite3
import numpy as np
from inspect_runs import DB, OUT
from preview import ident

atlas = json.loads((OUT / 'atlas_pairing.json').read_text())
audit = []
with sqlite3.connect(DB.as_uri() + '?mode=ro', uri=True) as c:
    c.execute('PRAGMA query_only=ON')
    for pair in atlas['pairs']:
        item = {'spectrum_number': pair['spectrum_number'], 'spectrum_run': pair['spectrum_run'], 'raw_run': pair['raw_run']}
        for kind, rid, channels in [('main', pair['spectrum_run'], ('psd', 'Voltage_fft_avg')), ('raw', pair['raw_run'], ('Voltage_fft', 'Voltage_fft_log'))]:
            table = c.execute('SELECT result_table_name FROM runs WHERE run_id=?', (rid,)).fetchone()[0]
            values = c.execute(f'SELECT time_param,count(*),count({channels[0]}),count({channels[1]}),count(DISTINCT freq_param),min(freq_param),max(freq_param) FROM {ident(table)} GROUP BY time_param ORDER BY time_param').fetchall()
            expected_bins = 32767 if kind == 'raw' else 327
            assert all(v[0] is not None and v[1] == 2 * expected_bins and v[2] == v[3] == v[4] == expected_bins for v in values), (rid, values)
            item[kind] = {'time_steps': [v[0] for v in values], 'rows_per_step': [v[1] for v in values], 'bins_per_step': [v[4] for v in values], 'channels': list(channels)}
        with np.load(OUT / 'maps_cache' / f"raw_map_{pair['raw_run']}.npz") as raw:
            assert np.array_equal(raw['time'], item['raw']['time_steps'])
            assert raw['voltage'].shape == (len(item['raw']['time_steps']), 32767)
        assert item['main']['time_steps'] == item['raw']['time_steps']
        audit.append(item)
        print('CHECKED', pair['spectrum_number'], pair['spectrum_run'], 'time steps', len(item['raw']['time_steps']), flush=True)
result = {'database_read_only': str(DB), 'spectra': len(audit), 'total_saved_time_slices': sum(len(r['raw']['time_steps']) for r in audit), 'runs': audit}
(OUT / 'time_steps_audit.json').write_text(json.dumps(result, indent=2))
print('ALL VERIFIED', result['spectra'], 'spectra;', result['total_saved_time_slices'], 'time slices')
print('TIME GRID', sorted({tuple(r['raw']['time_steps']) for r in audit}))
