"""#1 per-burst spectra (v2 partner runs r-1, time_param x freq_param, avg_psd): does the strong sideband sit at a fixed position in
every burst with its shoulder, or does it jump (outward) between bursts so that the shoulder only appears in the average?
Read-only sqlite. usage: python burst_sb.py 795 1648 2849 4922  -> burst_sb.png, burst_sb.json"""
import sqlite3, sys, os, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); FILT = os.environ.get("FE_FILTER", "")
if FILT:                                                       # readout filter: bursts corrected as burst_view.load, files in BV.HERE
    import burst_view as BV; HERE = BV.HERE
con = sqlite3.connect("file:D:/databases CD12_B5_F4/CD12_B5_F4v2.db?mode=ro", uri=True)
L1 = json.load(open(os.path.join(HERE, "sb1_local.json")))["rows"]


def burst_map(drive):
    rid = [r for r, in con.execute("SELECT r.run_id FROM runs r JOIN experiments e ON r.exp_id=e.exp_id WHERE e.name LIKE ? "
                                   "AND r.run_id BETWEEN 950 AND 1026 AND r.parameters LIKE 'time_param%'", ("%%drive%su%%" % drive,))]
    t = con.execute("SELECT result_table_name FROM runs WHERE run_id=?", (rid[0],)).fetchone()[0]
    d = np.array(con.execute('SELECT time_param, freq_param, avg_psd FROM "%s" WHERE avg_psd IS NOT NULL' % t).fetchall(), float)
    ts, fs = np.unique(d[:, 0]), np.unique(d[:, 1])
    S = np.full((len(ts), len(fs)), np.nan); S[np.searchsorted(ts, d[:, 0]), np.searchsorted(fs, d[:, 1])] = d[:, 2]
    return rid[0], ts, fs, BV.load(rid[0])[1] if FILT else S * 1e15


out, figs = {}, []
for drv in sys.argv[1:]:
    rid, ts, fs, S = burst_map(drv)
    df = (fs - fs[np.argmax(np.nanmean(S, 0))]) / 1e3                       # kHz from the tone
    w0 = [r["w0"] for r in L1 if abs(r["V"] - int(drv) / 1e3) < 0.01][0]
    m = np.abs(df - w0) < 1.8; x = df[m] - w0; B = S[:, m]                    # strong-sideband window, outward coordinate
    sm = np.apply_along_axis(lambda v: np.convolve(v, np.ones(3) / 3, "same"), 1, B)
    k = np.argmax(np.where(np.abs(x) < 1.2, sm, -np.inf), 1); pk = x[k]        # per-burst peak position (kHz, outward)
    mean = np.nanmean(B, 0)
    al = np.array([np.interp(x, x - p, b, left=np.nan, right=np.nan) for b, p in zip(B, pk)]); al_mean = np.nanmean(al, 0)
    lev = lambda y, a, b: float(np.nanmean(y[(x > a) & (x < b)]))
    o = dict(run=rid, n=len(ts), dt_s=float(np.median(np.diff(ts))), w0=w0, pk_mean=float(pk.mean()), pk_std=float(pk.std()),
             pk_pct=[float(v) for v in np.percentile(pk, [10, 50, 90])],
             shoulder_plain=(lev(mean, 1.0, 1.6) - lev(mean, -1.6, -1.0)) / mean.max(),
             shoulder_aligned=(lev(al_mean, 1.0, 1.6) - lev(al_mean, -1.6, -1.0)) / np.nanmax(al_mean),
             hw_plain=float(np.ptp(x[mean > mean.max() / 2]) / 2), hw_aligned=float(np.ptp(x[al_mean > np.nanmax(al_mean) / 2]) / 2))
    out[drv] = o; figs.append((drv, x, B, pk, mean, al_mean, ts))
    print("%s uV run %d: %d bursts (%.2f s apart) | per-burst peak %+.2f +- %.2f kHz (10/50/90%%: %+.2f %+.2f %+.2f) | "
          "shoulder/peak plain %.3f aligned %.3f | HWHM plain %.2f aligned %.2f kHz" % (
              drv, rid, o["n"], o["dt_s"], o["pk_mean"], o["pk_std"], *o["pk_pct"], o["shoulder_plain"], o["shoulder_aligned"], o["hw_plain"], o["hw_aligned"]))
fig, ax = plt.subplots(2, len(figs), figsize=(4.2 * len(figs), 7.5), squeeze=False)
for j, (drv, x, B, pk, mean, al_mean, ts) in enumerate(figs):
    a = ax[0, j]; vmax = np.nanpercentile(B, 99.5)
    a.pcolormesh(x, np.arange(len(B)), B, shading="auto", cmap="magma", vmax=vmax); a.plot(pk, np.arange(len(B)), ".", color="c", ms=3)
    a.set(title="#1 %.2f mV: per burst (dots: peak)" % (int(drv) / 1e3), xlabel="outward from the sideband (kHz)", ylabel="burst")
    a = ax[1, j]
    a.plot(x, mean / mean.max(), color="0.3", lw=1.5, label="average of bursts (as measured)")
    a.plot(x, al_mean / np.nanmax(al_mean), color="C3", lw=1.3, label="bursts aligned on their own peak")
    a.set(xlabel="outward from the sideband (kHz)", ylabel="PSD / peak", ylim=(0, 1.1)); a.legend(fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(HERE, "burst_sb.png"), dpi=120); plt.close(fig)
json.dump(out, open(os.path.join(HERE, "burst_sb.json"), "w"), indent=1)
