import json
import sqlite3
from datetime import datetime
import numpy as np
from ringupdown_analysis import HERE, OUT, DB

inv=json.loads((OUT/'inventory.json').read_text());rows=json.loads((OUT/'results.json').read_text())
lo=datetime.fromisoformat('2024-10-16T00:00:00+02:00').timestamp()
hi=datetime.fromisoformat('2024-10-18T00:00:00+02:00').timestamp()
with sqlite3.connect(DB.as_uri()+'?mode=ro',uri=True) as c:
    c.execute('PRAGMA query_only=ON')
    found=c.execute("SELECT r.run_id FROM runs r JOIN experiments e ON e.exp_id=r.exp_id "
        "WHERE r.run_timestamp>=? AND r.run_timestamp<? AND lower(e.name) LIKE '%ring%' ORDER BY r.run_id",(lo,hi)).fetchall()
    assert [v[0] for v in found]==[r['run_id'] for r in inv]
    for r in inv:
        with np.load(OUT/f"raw_{r['run_id']}.npz") as a:
            if 'burst_t' in a.files:continue
            raw=dict(a)
        table='"'+r['result_table_name'].replace('"','""')+'"'
        bt=np.array(c.execute(f'SELECT time_param,time_since_burst_start FROM {table} '
                             'WHERE time_since_burst_start IS NOT NULL ORDER BY id').fetchall(),float)
        assert np.array_equal(bt[:,0],raw['t'])
        assert np.flatnonzero(np.diff(bt[:,1])<0).tolist()==[13729,27459]
        np.savez_compressed(OUT/f"raw_{r['run_id']}.npz",**raw,burst_t=bt[:,1])
assert len(inv)==len(rows)==23
assert sum(r['samples'] for r in inv)==947370
assert all(r['samples']==41190 and len(r['blocks'])==3 for r in inv)
assert all(r['off_samples']>12300 for r in rows)
provenance=dict(database=str(DB),read_only=True,all_date_filtered_ring_records_verified=True,
    ring_records=23,saved_bursts=69,samples_per_quadrature=947370,stationary_off_s_per_run=.9,
    spectral_saved_to_physical_frequency_factor=.5,energy_definition='E=x*x+y*y, no subtraction before squaring',
    direct_envelope='sqrt(A2*exp(-2*t/tau_A)+stationary_variance), squared magnitudes fitted',
    field_fit_window_ms=[.3,12],energy_filters_sigma_Hz=[600,1800],energy_fit_ends_checked_ms=[8,12,20],
    reproduction=['ringupdown_analysis.py','ringupdown_analysis.py --analyse','ringupdown_summary.py',
                  'ringupdown_fit_checks.py','build_ringupdown_memo.py','verify_ringupdown.py'])
(OUT/'provenance.json').write_text(json.dumps(provenance,indent=2))
print(json.dumps(provenance,indent=2))
