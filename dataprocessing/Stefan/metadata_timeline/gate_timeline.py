import os, re, sys, glob, json, sqlite3
from datetime import datetime
import numpy as np, pandas as pd, matplotlib.pyplot as plt

# python gate_timeline.py [--rescan] [db patterns]   (without --rescan the cached csv is replotted)
DBDIR = r'D:\databases CD12_B5_F4'
OUT = os.path.dirname(os.path.abspath(__file__))
CSV = os.path.join(OUT, 'gate_timeline.csv')
PLOTLYJS = r'C:\Users\sforstner\anaconda3\Lib\site-packages\plotly\package_data\plotly.min.js'  # v2.9.0, for offline html
TEMP = os.path.join(OUT, '..', '..', '..', 'minmaxtemp_triton2_CD12_B5_F4.txt')
CHS = [f'ch{i:02d}' for i in range(1, 8)]
YR = {'ch07': [-5e-4, 5e-4]}  # default y ranges (V), png + html
PAT = re.compile(r'qdac_ch\d\d_dc_constant_V(_start)?$')
ver = lambda f: int((re.search(r'F4v(\d+)', f) or [0, 1])[1])

def num(x):
    try: return float(x)
    except (TypeError, ValueError): return np.nan

def qdac(snap):  # gate values from the station snapshot, for runs without metadata
    try:
        ins = json.loads(snap)['station']['instruments']
        q = next(v for k, v in ins.items() if k.lower() == 'qdac')['submodules']
        return {ch: num(q[ch]['parameters']['dc_constant_V'].get('value')) for ch in CHS if ch in q}
    except Exception:
        return {}

def scan(f):
    c = sqlite3.connect(f'file:{f}?mode=ro', uri=True)
    cols = [r[1] for r in c.execute('pragma table_info(runs)') if PAT.match(r[1])]
    q = 'select r.run_id, e.name, r.run_timestamp, r.parameters, r.snapshot' + ''.join(', r.' + x for x in cols)
    rows = []
    for run, exp, ts, pars, snap, *vals in c.execute(q + ' from runs r left join experiments e using(exp_id)'):
        if ts is None: continue
        m, pars, sq = dict(zip(cols, vals)), (pars or '').lower(), None
        row = dict(db=os.path.basename(f)[:-3], run_id=run, exp=exp, time=datetime.fromtimestamp(ts))
        for ch in CHS:
            v, st, src = num(m.get(f'qdac_{ch}_dc_constant_V')), num(m.get(f'qdac_{ch}_dc_constant_V_start')), 'meta'
            v = st if np.isnan(v) else v
            if np.isnan(v):
                sq = qdac(snap) if sq is None else sq
                v, src = sq.get(ch, np.nan), 'snap'
            row.update({ch: v, ch + '_src': src if v == v else '',
                        ch + '_swept': v == v and (st == st or f'{ch}_dc_constant_v' in pars)})
        rows.append(row)
    c.close()
    return rows

if '--rescan' in sys.argv or not os.path.exists(CSV):
    pats = [a for a in sys.argv[1:] if a.endswith('.db')] or ['CD12_B5_F4*.db']
    rows = []
    for f in sorted({f for p in pats for f in glob.glob(os.path.join(DBDIR, p))}, key=ver):
        rows += (r := scan(f))
        print(f'{os.path.basename(f):40s} {len(r):5d} runs', flush=True)
    pd.DataFrame(rows).sort_values('time').to_csv(CSV, index=False)
d = pd.read_csv(CSV, parse_dates=['time'])
src = d[[c + '_src' for c in CHS]].fillna('none')
print((src.apply(pd.Series.value_counts).fillna(0) / len(d)).round(3).to_string())

# static overview
dbs = list(dict.fromkeys(d.db))
dbi = d.db.map({k: i for i, k in enumerate(dbs)})
col = plt.get_cmap('viridis', len(dbs))(dbi)
fig, axs = plt.subplots(len(CHS), 1, sharex=True, figsize=(16, 2.2 * len(CHS)))
for ax, ch in zip(axs, CHS):
    ec = col.copy(); ec[:, 3] = np.where(d[ch + '_src'] == 'snap', .4, 1)
    fc = ec.copy(); fc[d[ch + '_swept'].values, 3] = 0
    ax.scatter(d.time, d[ch], s=8, lw=.6, facecolors=fc, edgecolors=ec)
    ax.set_ylabel(f'{ch} (V)'); ax.grid(alpha=.3)
    if ch in YR: ax.set_ylim(YR[ch])
for db, t0 in d.groupby('db', sort=False).time.min().items():
    for ax in axs: ax.axvline(t0, color='.7', lw=.5, zorder=0)
    axs[0].annotate(f'v{ver(db)}', (t0, 1), xycoords=('data', 'axes fraction'), xytext=(1, 2),
                    textcoords='offset points', fontsize=6, rotation=90, va='bottom')
axs[0].set_title('CD12_B5_F4 qdac DC gates: metadata (solid), snapshot-filled (faint), swept (open)', pad=22)
fig.autofmt_xdate(); fig.tight_layout(); fig.savefig(os.path.join(OUT, 'gate_timeline.png'), dpi=150)

# interactive html (plotly.js), data embedded
ms = lambda s: ((s - pd.Timestamp(0)) // pd.Timedelta('1ms')).tolist()
exps = list(dict.fromkeys(d.exp.fillna('')))
seg = d.assign(dbi=dbi, k=(d.db != d.db.shift()).cumsum()).groupby('k').agg(
    dbi=('dbi', 'first'), t0=('time', 'min'), t1=('time', 'max'), n=('run_id', 'size'))
dur = seg.t1 - seg.t0
seg['lab'] = np.where(dur == dur.groupby(seg.dbi).transform('max'), [f'v{ver(dbs[i])}' for i in seg.dbi], '')
T = pd.read_csv(TEMP, sep='\t')
P = dict(yr=YR, db=dbs, lab=[f'v{ver(x)}' for x in dbs], t=ms(d.time), dbi=dbi.tolist(), run=d.run_id.tolist(), exp=exps,
         expi=d.exp.fillna('').map({k: i for i, k in enumerate(exps)}).tolist(),
         g={ch: dict(v=d[ch].round(6).tolist(), c=((d[ch + '_src'] == 'snap') + 2 * d[ch + '_swept']).tolist()) for ch in CHS},
         seg=dict(dbi=seg.dbi.tolist(), t0=ms(seg.t0), t1=ms(seg.t1), n=seg.n.tolist(), lab=seg.lab.tolist()),
         T=dict(d=T.date.tolist(), lo=T.min_temperature_K.tolist(), hi=T.max_temperature_K.tolist()))
html = open(os.path.join(OUT, 'gate_timeline_template.html'), encoding='utf-8').read().replace(
    '__DATA__', json.dumps(P).replace('</', '<\\/'))
with open(os.path.join(OUT, 'gate_timeline_interactive.html'), 'w', encoding='utf-8') as fh:
    fh.write(html)
if os.path.exists(PLOTLYJS):  # self-contained copy for sharing (no internet needed)
    cdn = re.search(r'<script src="[^"]*plotly[^"]*"></script>', html)[0]
    with open(os.path.join(OUT, 'gate_timeline_offline.html'), 'w', encoding='utf-8') as fh:
        fh.write(html.replace(cdn, '<script>' + open(PLOTLYJS, encoding='utf-8').read() + '</script>'))
print(f'{len(d)} runs, {len(dbs)} DBs -> {OUT}')
