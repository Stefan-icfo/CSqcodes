"""Read-only, streaming extraction of January spectrum maps; keeps every frame."""
from pathlib import Path
import json
import sqlite3
import time
import numpy as np

ROOT = Path(__file__).resolve().parent
OUT = ROOT / 'spectra'


def save_json(path, obj):
    path.write_text(json.dumps(obj, indent=2, allow_nan=False), encoding='utf-8')


def extract():
    OUT.mkdir(exist_ok=True)
    inv = json.loads((ROOT / 'inventory/inventory_summary.json').read_text())
    meta = {r['run_id']: r for r in json.loads((ROOT / 'inventory/spectra_metadata.json').read_text())}
    db = sqlite3.connect(Path(inv['database']).as_uri() + '?mode=ro', uri=True)
    db.execute('PRAGMA query_only=ON')
    summaries = []
    for item in inv['spectra']:
        if not item['present']:
            summaries.append({**{k:item[k] for k in ['spectrum_number','run_id','state','present']}})
            continue
        rid, n = item['run_id'], item['frequency_points_candidate']
        destination = OUT / str(rid)
        destination.mkdir(exist_ok=True)
        summary_file = destination / 'extraction.json'
        if summary_file.exists():
            summaries.append(json.loads(summary_file.read_text()))
            print('cached', rid, flush=True)
            continue
        start = time.monotonic()
        r = meta[rid]
        table = r['result_table_name']
        first = np.array(db.execute(f'SELECT time_param,freq_param,avg_psd FROM "{table}" ORDER BY id LIMIT ?', (n,)).fetchall(), float)
        f = first[:, 1]
        assert len(f) == n and np.all(np.diff(f) > 0) and np.ptp(first[:, 0]) == 0
        count_expected = r['max_result_id']
        assert count_expected % n == 0, (rid, count_expected, n)
        frames = count_expected // n
        values = np.lib.format.open_memmap(destination / 'psd_saved.npy', mode='w+', dtype=np.float32, shape=(frames, n))
        flat = values.reshape(-1)
        cursor = db.execute(f'SELECT avg_psd FROM "{table}" ORDER BY id')
        offset = 0
        while True:
            rows = cursor.fetchmany(100000)
            if not rows:
                break
            block = np.asarray(rows, dtype=np.float32).reshape(-1)
            flat[offset:offset+len(block)] = block
            offset += len(block)
        assert offset == count_expected, (rid, offset, count_expected)
        values.flush()
        # Every frame start/end is checked; no DISTINCT time grouping.
        starts, ends = [], []
        for frame in range(frames):
            starts.append(db.execute(f'SELECT time_param,freq_param FROM "{table}" WHERE id=?', (frame*n+1,)).fetchone())
            ends.append(db.execute(f'SELECT time_param,freq_param FROM "{table}" WHERE id=?', ((frame+1)*n,)).fetchone())
        starts, ends = np.asarray(starts, float), np.asarray(ends, float)
        assert np.allclose(starts[:,1], f[0]) and np.allclose(ends[:,1], f[-1])
        assert np.allclose(starts[:,0], ends[:,0])
        times = starts[:, 0]
        switches = (np.flatnonzero(np.diff(times) < 0) + 1).tolist()
        assert len(switches) <= 1, (rid, switches)
        no_count = switches[0] if switches else frames
        drive_count = frames - no_count
        np.save(destination / 'frequency_saved_Hz.npy', f)
        np.save(destination / 'time_saved_s.npy', times)
        # Later full FFT maps are also compressed in voltage magnitude to make
        # the observable comparable with the older 100-bin compression.
        if n > 1000:
            trim = (n // 100) * 100
            comparable = np.sqrt(values[:, :trim].astype(float)).reshape(frames, trim//100, 100).mean(axis=2)**2
            cf = f[:trim].reshape(-1,100).mean(axis=1)
        else:
            comparable, cf = values.astype(float), f.copy()
        np.save(destination / 'psd_comparable_saved.npy', comparable.astype(np.float32))
        np.save(destination / 'frequency_comparable_saved_Hz.npy', cf)
        mean_no = values[:no_count].mean(axis=0, dtype=np.float64)
        mean_drive = values[no_count:].mean(axis=0, dtype=np.float64) if drive_count else np.full(n, np.nan)
        np.savez(destination/'means.npz', f=f, no=mean_no, drive=mean_drive, cf=cf,
                 comparable_no=comparable[:no_count].mean(axis=0),
                 comparable_drive=comparable[no_count:].mean(axis=0) if drive_count else np.full(len(cf),np.nan))
        partner = meta.get(item.get('next_1d_run_id'))
        checks = {}
        if partner and partner['saved_data_present']:
            arrays = {}
            for column in ['avg_avg_psd_nodrive','avg_avg_psd_drive']:
                rows = db.execute(f'SELECT freq_param,"{column}" FROM "{partner["result_table_name"]}" WHERE "{column}" IS NOT NULL ORDER BY id').fetchall()
                if rows:
                    a = np.asarray(rows, float)
                    arrays[column+'_f'], arrays[column] = a[:,0], a[:,1]
                    if len(a)==n:
                        target=mean_no if column.endswith('nodrive') else (mean_drive if drive_count else None)
                    else:
                        target = comparable[:no_count].mean(axis=0) if column.endswith('nodrive') else (comparable[no_count:].mean(axis=0) if drive_count else None)
                    if target is not None and len(target) == len(a):
                        checks[column] = float(np.max(np.abs(a[:,1]-target))/max(np.max(a[:,1]),1e-30))
            np.savez(destination/'partner.npz', **arrays)
        m = r['metadata']
        summary = dict(spectrum_number=item['spectrum_number'], run_id=rid, present=True,
                       state=item['state'], frequency_points=n, saved_rows_verified=offset,
                       frames_verified=frames, undriven_frames=no_count, driven_frames=drive_count,
                       duplicate_time_switch_frame=switches, saved_df_Hz=float(np.median(np.diff(f))),
                       saved_time_step_s=float(np.median(np.diff(times[:no_count]))) if no_count>1 else None,
                       nominal_burst_duration_s=4.772, start_local=r['start_local'], start_unix=r['run_timestamp'],
                       end_local=r['end_local'], completed_unix=r['completed_timestamp'],
                       partner_run_id=item.get('next_1d_run_id'), partner_relative_checks=checks,
                       gateamp_instrument_V=m.get('gateampatinstr'), metadata=m,
                       extraction_seconds=round(time.monotonic()-start,2),
                       note='Every saved frame retained. Physical frequency convention is evaluated separately. Full maps also have voltage-compressed comparable arrays; original saved PSD unchanged.')
        save_json(summary_file, summary)
        summaries.append(summary)
        print(rid, 'frames', no_count, '+', drive_count, 'bins', n, 'pair', checks, 'seconds', summary['extraction_seconds'], flush=True)
        del values, flat, comparable
        save_json(OUT/'extraction_summary.json', summaries)
    db.close()
    save_json(OUT/'extraction_summary.json', summaries)


if __name__ == '__main__':
    extract()
