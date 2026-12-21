"""#1 burst statistics of the undriven plateau (run 1184, 10 uV row) and of the driven shoulder: per burst, band averages at 1-3, 3-6,
6-12, 12-24, 24-48 kHz above the edge (undriven, f0 + 1.6 kHz) or the strong sideband (driven). Coherent burst-to-burst scatter =
covariance of interleaved bins (every 4th bin, offset 2), so per-bin noise drops out. Rare discrete kicks would correlate the bands
(each ring-down sweeps through all of them). Read-only sqlite."""
import sqlite3, os, json, numpy as np
import sb_dk_fit as SB
if SB.FILT:                                                    # readout filter: bursts corrected as burst_view.load
    import burst_view as BV
con = sqlite3.connect("file:D:/databases CD12_B5_F4/CD12_B5_F4v2.db?mode=ro", uri=True)
f0 = SB.rows_csv("1 v2 951")[0]["f0"]; L1 = json.load(open(os.path.join(SB.HERE, "sb1_local.json")))["rows"]
def load(rid):
    t = con.execute("SELECT result_table_name FROM runs WHERE run_id=?", (rid,)).fetchone()[0]
    d = np.array(con.execute('SELECT time_param, freq_param, avg_psd FROM "%s" WHERE avg_psd IS NOT NULL' % t).fetchall(), float)
    ts, fs = np.unique(d[:, 0]), np.unique(d[:, 1])
    S = np.full((len(ts), len(fs)), np.nan); S[np.searchsorted(ts, d[:, 0]), np.searchsorted(fs, d[:, 1])] = d[:, 2]
    return (fs / 1e6 - f0) * 1e3, BV.load(rid)[1] * 1e-15 if SB.FILT else S
runs = [(1184, "undriven 1184", None)]
for drv in ("10", "795", "1648", "2849", "4922"):
    rid = [r for r, in con.execute("SELECT r.run_id FROM runs r JOIN experiments e ON r.exp_id=e.exp_id WHERE e.name LIKE ? AND r.run_id "
                                   "BETWEEN 950 AND 1026 AND r.parameters LIKE 'time_param%'", ("%%drive%su%%" % drv,))][0]
    runs.append((rid, "%s uV" % drv, None if drv == "10" else [r["w0"] for r in L1 if abs(r["V"] - int(drv) / 1e3) < 0.01][0]))
B = ((1, 3), (3, 6), (6, 12), (12, 24), (24, 48))[:4 if SB.FILT else 5]   # filter mode: no band beyond 40 kHz from the tone
for rid, nm, w0 in runs:
    d, S = load(rid); M = np.nanmean(S, 0); fl = np.nanmedian(M[np.abs(d) > 90])
    anc = 1.6 if w0 is None else d[np.argmax(np.where(np.abs(d - d[np.argmax(M)] - w0) < 1.2, M, -np.inf))]
    def coh(m):
        i = np.where(m)[0]; a, b = np.nanmean(S[:, i[0::4]], 1) - fl, np.nanmean(S[:, i[2::4]], 1) - fl; e = (a + b) / 2
        c = np.cov(a, b)[0, 1]
        return np.sign(c) * np.sqrt(abs(c)) / np.mean(e), np.std(e) / np.mean(e), e, np.mean(e)
    E, out = {}, []
    for a, b in B:
        rc, rt, e, mu = coh((d - anc > a) & (d - anc < b)); E[a, b] = e; out.append("%g-%g: %.1f fW/Hz coh %.3f tot %.3f" % (a, b, mu * 1e15, rc, rt))
    ac = lambda v: np.corrcoef(v[:-1], v[1:])[0, 1]
    print("%s (run %d, %d bursts) anchor f-f0 %+.1f kHz\n   %s\n   lag-1 autocorr 1-3 %+.2f, 6-12 %+.2f | corr(1-3, 6-12) %+.2f, corr(1-3, 12-24) %+.2f" % (
        nm, rid, S.shape[0], anc, " | ".join(out), ac(E[1, 3]), ac(E[6, 12]), np.corrcoef(E[1, 3], E[6, 12])[0, 1], np.corrcoef(E[1, 3], E[12, 24])[0, 1]))
