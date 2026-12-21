"""#1 burst statistics: jitter with correlation times approaching the burst length (~0.3 s) would make the shoulder fluctuate between
bursts beyond noise and trade weight with the core (and weaken the weak sideband). Per burst, at FIXED positions (the run average):
core height h_c (|x| < 0.1 kHz), outer level s_o (x = 1.0..1.6), inner level s_i (x = -1.6..-1.0), weak-sideband height h_w.
Read-only sqlite. usage: python burst_stats.py 795 1648 2849 4922"""
import sqlite3, sys, os, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); FILT = os.environ.get("FE_FILTER", "")
if FILT:                                                       # readout filter: bursts corrected as burst_view.load, sb1_local.json from BV.HERE
    import burst_view as BV; HERE = BV.HERE
con = sqlite3.connect("file:D:/databases CD12_B5_F4/CD12_B5_F4v2.db?mode=ro", uri=True)
L1 = json.load(open(os.path.join(HERE, "sb1_local.json")))["rows"]
for drv in sys.argv[1:]:
    rid = [r for r, in con.execute("SELECT r.run_id FROM runs r JOIN experiments e ON r.exp_id=e.exp_id WHERE e.name LIKE ? "
                                   "AND r.run_id BETWEEN 950 AND 1026 AND r.parameters LIKE 'time_param%'", ("%%drive%su%%" % drv,))][0]
    t = con.execute("SELECT result_table_name FROM runs WHERE run_id=?", (rid,)).fetchone()[0]
    d = np.array(con.execute('SELECT time_param, freq_param, avg_psd FROM "%s" WHERE avg_psd IS NOT NULL' % t).fetchall(), float)
    ts, fs = np.unique(d[:, 0]), np.unique(d[:, 1])
    S = np.full((len(ts), len(fs)), np.nan); S[np.searchsorted(ts, d[:, 0]), np.searchsorted(fs, d[:, 1])] = d[:, 2]
    S = BV.load(rid)[1] * 1e-15 if FILT else S                  # filter mode: corrected bursts (W/Hz)
    df = (fs - fs[np.argmax(np.nanmean(S, 0))]) / 1e3; M = np.nanmean(S, 0)
    w0 = [r["w0"] for r in L1 if abs(r["V"] - int(drv) / 1e3) < 0.01][0]
    pu = df[np.argmax(np.where(np.abs(df - w0) < 1.2, M, -np.inf))]; pl = df[np.argmax(np.where(np.abs(df + w0) < 1.2, M, -np.inf))]
    band = lambda c, a, b: np.nanmean(S[:, (df - c > a) & (df - c < b)], 1)
    h_c, s_o, s_i = band(pu, -0.1, 0.1), band(pu, 1.0, 1.6), band(pu, -1.6, -1.0); h_w = band(pl, -0.1, 0.1)
    nb = lambda a, b: int(((df - pu > a) & (df - pu < b)).sum())
    rs = lambda v: np.std(v) / np.mean(v)
    c = lambda a, b: np.corrcoef(a, b)[0, 1]
    ac = lambda v: np.corrcoef(v[:-1], v[1:])[0, 1]
    print("%s uV (run %d, %d bursts): bins core/outer/inner %d/%d/%d | rel. std core %.3f outer %.3f inner %.3f weak %.3f | "
          "corr(outer,core) %+.2f corr(inner,core) %+.2f corr(outer,inner) %+.2f corr(outer,weak) %+.2f | lag-1 autocorr outer %+.2f inner %+.2f" % (
              drv, rid, len(ts), nb(-0.1, 0.1), nb(1.0, 1.6), nb(-1.6, -1.0), rs(h_c), rs(s_o), rs(s_i), rs(h_w),
              c(s_o, h_c), c(s_i, h_c), c(s_o, s_i), c(s_o, h_w), ac(s_o), ac(s_i)))
