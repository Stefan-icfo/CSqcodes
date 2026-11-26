import os, sys, glob, json, sqlite3, warnings, numpy as np, pandas as pd
warnings.filterwarnings('ignore', 'Mean of empty slice')

# python trace_sitpos.py [--rescan]: where each demod time trace sits on the sensor Coulomb peak.
# Reference = last/next single ch06 sweep (GVg) with g1-g5 within TOL; the trace's ch06 is placed on G(Vgcs).
# With both sweeps (<= 6 h apart) the peak position is interpolated in time (drift correction).
# Out: trace_sitpos.csv (per run), trace_sitpos_series.csv (per series = same db, name pattern, g1-g5).
DBDIR = r'D:\databases CD12_B5_F4'
OUT = os.path.dirname(os.path.abspath(__file__))
RUNS, RES, SER = (os.path.join(OUT, f) for f in ('trace_gvg_runs.csv', 'trace_sitpos.csv', 'trace_sitpos_series.csv'))
TEMP = os.path.join(OUT, '..', '..', '..', 'minmaxtemp_triton2_CD12_B5_F4.txt')
G15, TOL, CS = [f'ch0{i}' for i in range(1, 6)], 1e-3, 'QDAC_ch06_dc_constant_V'
MECH = r'autocorr|^_demodtimetrace$|^temp=|ringup|Khzfilter'

def kind(p):
    p = (p or '').split(',')
    if 'time_param' in p and 'freq_param' not in p: return 'trace'
    if p[:2] == [CS, 'G'] and not any(x.startswith('QDAC_ch') for x in p[1:]): return 'gvg'
    return ''

def survey():
    rows = []
    for f in sorted(glob.glob(os.path.join(DBDIR, 'CD12_B5_F4*.db'))):
        c = sqlite3.connect(f'file:{f}?mode=ro', uri=True)
        for run, pars, tab in c.execute('select run_id, parameters, result_table_name from runs'):
            if k := kind(pars): rows.append(dict(db=os.path.basename(f)[:-3], run_id=run, kind=k, tab=tab, isens='I_sens' in pars))
        c.close(); print(os.path.basename(f), flush=True)
    return pd.DataFrame(rows)

def load_gvg(db, tab, isens):
    c = sqlite3.connect(f'file:{os.path.join(DBDIR, db)}.db?mode=ro', uri=True)
    q = lambda ch: np.array(c.execute(f'select {CS}, {ch} from "{tab}" where {ch} is not null order by id').fetchall(), float).reshape(-1, 2)
    a, s = q('G'), (q('I_sens') if isens else None)
    c.close()
    return a, s

def smooth(a):
    o = np.argsort(a[:, 0])
    return a[o, 0], np.convolve(np.pad(np.abs(a[o, 1]), 1, mode='edge'), np.ones(3) / 3, 'valid')

def peak(a, s):
    if len(a) < 5: return None
    V, Gs = smooth(a)
    lo, hi, i = np.percentile(Gs, 5), Gs.max(), Gs.argmax()
    l, r = np.where(Gs[:i] < (lo + hi) / 2)[0], np.where(Gs[i:] < (lo + hi) / 2)[0]
    hw = np.nanmean([V[i] - V[l[-1]] if len(l) else np.nan, V[i + r[0]] - V[i] if len(r) else np.nan])
    G = a[np.argsort(a[:, 0]), 1]
    snr = (G.max() - np.percentile(G, 5)) / (1.05 * np.median(np.abs(np.diff(G))) + 1e-30)  # height / point-to-point noise
    return dict(V=V, Gs=Gs, lo=lo, hi=hi, vpk=V[i], hw=hw, ok=snr > 12, S=smooth(s) if s is not None and len(s) > 4 else None)

def place(P, v):
    if P is None: return dict(cls='no data')
    ins = P['V'][0] - 1e-5 <= v <= P['V'][-1] + 1e-5
    fr = (np.interp(v, P['V'], P['Gs']) - P['lo']) / (P['hi'] - P['lo']) if ins else np.nan
    rs = np.interp(v, *P['S']) / P['S'][1].max() if ins and P['S'] is not None else np.nan
    cls = ('no peak' if not P['ok'] else 'outside' if not ins else
           'top' if fr >= .85 else 'slope' if fr >= .2 else 'tail' if fr >= .05 else 'off')
    return dict(hwhm=P['hw'], Gfrac=fr, d_hw=(v - P['vpk']) / P['hw'], rel_sens=rs, vmin=P['V'][0], vmax=P['V'][-1], cls=cls)

def demod(db, run):  # snapshot: demods 3 and 4 (freq, rate, enable flag; flags can be stale), osc0/osc1 (osc1 = mode window)
    c = sqlite3.connect(f'file:{os.path.join(DBDIR, db)}.db?mode=ro', uri=True)
    z = json.loads(c.execute('select snapshot from runs where run_id=?', (int(run),)).fetchone()[0])['station']['instruments']['zurich']['submodules']
    c.close()
    v = lambda m, n, p: z[m]['channels'][f'zurich_{m}{n}']['parameters'][p]['value']
    d = {f'demod{n}': f"{v('demods', n, 'freq') / 1e6:.6g} MHz {v('demods', n, 'rate'):.0f}/s" + ('' if v('demods', n, 'enable') else ' off')
         for n in (3, 4)}
    return dict(**d, f_osc0_MHz=v('oscs', 0, 'freq') / 1e6, f_osc1_MHz=v('oscs', 1, 'freq') / 1e6)

if __name__ == '__main__':
    if '--rescan' in sys.argv or not os.path.exists(RUNS): survey().to_csv(RUNS, index=False)
    gt = pd.read_csv(os.path.join(OUT, 'gate_timeline.csv'), parse_dates=['time'])
    d = pd.read_csv(RUNS).merge(gt, on=['db', 'run_id']).sort_values('time').reset_index(drop=True)
    gv, tr = d[d.kind == 'gvg'].reset_index(drop=True), d[d.kind == 'trace']
    GV, TG = gv[G15].values, gv.time.values
    cache, out = {}, []
    for _, r in tr.iterrows():
        m, t = np.abs(GV - r[G15].values.astype(float)).max(1) <= TOL, r.time.to_datetime64()
        row, refs = dict(db=r.db, run_id=r.run_id, exp=r.exp, time=r.time, **{c: r[c] for c in G15 + ['ch06', 'ch07']}), []
        for tag, ix in (('b', np.where(m & (TG <= t))[0][-1:]), ('a', np.where(m & (TG > t))[0][:1])):
            if not len(ix): continue
            g = gv.loc[ix[0]]
            if (g.db, g.run_id) not in cache:
                try: cache[g.db, g.run_id] = peak(*load_gvg(g.db, g.tab, g.isens))
                except Exception: cache[g.db, g.run_id] = None
            P, dt = cache[g.db, g.run_id], (r.time - g.time).total_seconds() / 60
            refs.append((tag, g, P, dt))
            row.update({f'{tag}_run': g.run_id, f'{tag}_dt_min': dt, f'{tag}_cls': place(P, r.ch06)['cls']})
        if refs:
            good = [x for x in refs if place(x[2], r.ch06)['cls'] not in ('no data', 'no peak', 'outside')]
            tag, g, P, dt = min(good or refs, key=lambda x: abs(x[3]))
            sh = 0.
            if len(good) == 2 and good[1][3] - good[0][3] >= -360:  # dt_b >= 0 >= dt_a, span <= 6 h
                (_, _, Pb, db_), (_, _, Pa, da) = good
                sh = Pb['vpk'] + (Pa['vpk'] - Pb['vpk']) * db_ / (db_ - da) - P['vpk']
            row.update(ref_db=g.db, ref_run=g.run_id, ref_dt_min=dt, drift_mV=sh * 1e3,
                       vpk=(P['vpk'] + sh) if P else np.nan, **place(P, r.ch06 - sh))
        out.append(row)
    res = pd.DataFrame(out)
    res['cls'] = res.cls.fillna('no ref')
    res.to_csv(RES, index=False)
    print(len(res), 'traces;', len(cache), 'GVg loaded\n', res.cls.value_counts().to_string())

    # per series
    res['pat'] = res.exp.fillna('').str.replace(r'\d+(\.\d+)?(e-?\d+)?', '#', regex=True)
    res['type'] = np.where(res.pat.str.contains(MECH), 'mech', 'readout')
    key = res[G15].round(3).astype(str).agg(','.join, axis=1)
    res['ser'] = ((res.db != res.db.shift()) | (res.pat != res.pat.shift()) | (key != key.shift())).cumsum()
    T = pd.read_csv(TEMP, sep='\t', parse_dates=['date']).set_index('date')
    rng = lambda s, f='{:.2f}': '' if s.isna().all() else f.format(s.min()) + ('' if s.min() == s.max() else '..' + f.format(s.max()))
    rows = []
    for _, s in res.groupby('ser'):
        f, day = s.iloc[0], s.time.iloc[0].normalize()
        tk = T.loc[day] * 1e3 if day in T.index else pd.Series({'min_temperature_K': np.nan, 'max_temperature_K': np.nan})
        try: dm = demod(f.db, f.run_id)
        except Exception: dm = {}
        rows.append(dict(db=f.db, type=f.type, runs=f'{s.run_id.min()}-{s.run_id.max()}', n=len(s), exp=f.exp, start=f.time,
                         T_mK=f'{tk.iloc[0]:.0f}-{tk.iloc[1]:.0f}', **{c: round(f[c], 4) for c in G15},
                         ch06=rng(s.ch06, '{:.5f}'), vpk=rng(s.vpk, '{:.5f}'), hwhm_mV=round(s.hwhm.median() * 1e3, 3),
                         Gfrac=rng(s.Gfrac), d_hwhm=rng(s.d_hw), ref_runs=' '.join(map(str, sorted(set(s.ref_run.dropna().astype(int))))),
                         ref_dt_min=rng(s.ref_dt_min.abs(), '{:.0f}'), cls=' '.join(f'{k}:{v}' for k, v in s.cls.value_counts().items()),
                         **{k: (round(v, 6) if isinstance(v, float) else v) for k, v in dm.items()}))
    pd.DataFrame(rows).to_csv(SER, index=False)
    print(len(rows), 'series ->', SER)
