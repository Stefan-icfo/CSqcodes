"""Read-only representative mechanical trace extraction and grid/PSD audit."""
import json
from pathlib import Path
import sqlite3
import time
import numpy as np
from scipy.signal import welch

ROOT = Path(__file__).resolve().parents[1]
OUT = Path(__file__).resolve().parent


def metadata():
    rows = []
    for name in ['ringupdown_metadata.json', 'quadrature_trace_metadata.json']:
        rows += json.loads((ROOT/'inventory'/name).read_text())
    return {r['run_id']:r for r in rows}


def demod(r, channel):
    prefix = f'..demods{channel}.parameters.'
    return {k.rsplit('.', 1)[-1]:v for k,v in r['snapshot_values'].items()
            if f'demods{channel}.parameters.' in k}


def stream_channel(db, table, channel):
    parts = []
    cursor = db.execute(f'SELECT time_param,"{channel}" FROM "{table}" WHERE "{channel}" IS NOT NULL ORDER BY id')
    while True:
        batch = cursor.fetchmany(40000)
        if not batch:
            break
        parts.append(np.asarray(batch, dtype=float))
    return np.concatenate(parts) if parts else np.empty((0,2))


def load(db, r, proxies=True):
    table = r['result_table_name']
    x = stream_channel(db, table, 'x'); y = stream_channel(db, table, 'y')
    bt = stream_channel(db, table, 'time_since_burst_start')
    if not len(x) or not len(y):
        raise ValueError('Empty mechanical quadrature')
    assert np.array_equal(x[:,0], y[:,0]), (r['run_id'], 'x/y time mismatch')
    assert np.array_equal(x[:,0], bt[:,0]), (r['run_id'], 'burst time mismatch')
    result = dict(t=x[:,0], x=x[:,1], y=y[:,1], burst_t=bt[:,1])
    if proxies and 'x_proxy' in r['parameters']:
        for channel in ['x_proxy', 'y_proxy']:
            proxy = stream_channel(db, table, channel)
            assert np.array_equal(x[:,0], proxy[:,0]), (r['run_id'], channel, 'time mismatch')
            result[channel] = proxy[:,1]
    return result


def split(data):
    t, bt = data['t'], data['burst_t']
    dt = float(np.median(np.diff(t)[np.diff(t)>0]))
    boundaries = np.flatnonzero((np.diff(bt) < -.1) | (np.diff(t) > 1.5*dt) | (np.diff(t) <= 0)) + 1
    edges = np.r_[0, boundaries, len(t)]
    return list(zip(edges[:-1], edges[1:])), dt


def psd_windows(segments, fs, nperseg=8192):
    arrays = []
    for z in segments:
        f,p = welch(z-np.mean(z), fs=fs, nperseg=min(nperseg,len(z)),
                    noverlap=min(nperseg,len(z))//2, return_onesided=False, scaling='density')
        arrays.append(p)
    order = np.argsort(f)
    return f[order], np.mean(arrays, axis=0)[order]


def run(db, r):
    start = time.monotonic()
    data = load(db, r)
    np.savez_compressed(OUT/f'raw_{r["run_id"]}.npz', **data)
    spans, dt = split(data)
    fs = 1./dt
    info, stationary = [], []
    for first,last in spans:
        bt = data['burst_t'][first:last]
        z = data['x'][first:last]+1j*data['y'][first:last]
        chosen = (bt >= .05) & (bt <= .95)
        segment = z[chosen]
        stationary.append(segment)
        info.append(dict(first_index=int(first), samples=int(last-first), start_saved_s=float(data['t'][first]),
                         burst_start_s=float(bt[0]), burst_end_s=float(bt[-1]),
                         complex_mean_real=float(segment.mean().real), complex_mean_imag=float(segment.mean().imag),
                         coherent_mean_abs_V=float(abs(segment.mean())), total_mean_square_V2=float(np.mean(abs(segment)**2)),
                         incoherent_variance_V2=float(np.mean(abs(segment-segment.mean())**2))))
    f,p = psd_windows(stationary, fs)
    np.savez_compressed(OUT/f'pilot_psd_{r["run_id"]}.npz', f_Hz=f, psd_V2_Hz=p)
    background = float(np.median(p[(abs(f)>3000)&(abs(f)<min(10000,.4*fs))]))
    candidate = (abs(f)<3000)&(abs(f)>5)
    peak = np.flatnonzero(candidate)[np.argmax(p[candidate])]
    vals = r['snapshot_values']
    mc = next((v for k,v in vals.items() if k.endswith('Triton.parameters.MC')), None)
    channel = 4 if 'x_proxy' in r['parameters'] else 3
    cfg = demod(r, channel)
    proxy = demod(r, 5) if 'x_proxy' in r['parameters'] else None
    result = dict(run_id=r['run_id'], family=r['family'], experiment=r['experiment'],
                  mechanical_channel_source=channel, proxy_channel_source=5 if proxy else None,
                  mechanical_demod_snapshot=cfg, proxy_demod_snapshot=proxy,
                  saved_sample_count=len(data['t']), saved_fs_Hz=fs, saved_dt_s=dt,
                  saved_over_snapshot_rate=fs/cfg['rate'], exact_channel_time_bases_agree=True,
                  bursts=info, representative_PSD_peak_Hz=float(f[peak]),
                  representative_peak_over_sideband_floor=float(p[peak]/background),
                  temperature_snapshot_mK=None if mc is None else 1000.*float(mc),
                  snapshot_gate_V=r['snapshot_ch06_V'], source_metadata=r['metadata'],
                  note='PSD uses all saved bursts after50ms settling. Drive-state separation is deferred until coherent/proxy/source timing audit.',
                  extraction_seconds=time.monotonic()-start)
    return result


def main():
    OUT.mkdir(exist_ok=True)
    records = metadata()
    database = json.loads((ROOT/'inventory/inventory_summary.json').read_text())['database']
    db = sqlite3.connect(Path(database).as_uri()+'?mode=ro', uri=True)
    db.execute('PRAGMA query_only=ON')
    selected = [60,218,219,239,333,335,1509,1510]
    results = []
    for rid in selected:
        r = records[rid]
        result = run(db, r); results.append(result)
        print(rid, result['family'], 'samples', result['saved_sample_count'], 'fs', round(result['saved_fs_Hz'],2),
              'bursts', [b['samples'] for b in result['bursts']], 'peak', round(result['representative_PSD_peak_Hz'],2),
              'contrast', round(result['representative_peak_over_sideband_floor'],2),
              'seconds', round(result['extraction_seconds'],2), flush=True)
        (OUT/'pilot_results.json').write_text(json.dumps(results,indent=2,allow_nan=False),encoding='utf-8')
    db.close()


if __name__ == '__main__':
    main()
