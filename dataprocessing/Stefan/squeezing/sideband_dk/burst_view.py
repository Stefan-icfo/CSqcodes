"""#1: all bursts of one or two slices (v2 partner runs, time_param x freq_param avg_psd; their mean IS the slice) as a map, overlaid,
zoomed on both sidebands with the spread expected from noise alone, and per burst: tone power and windowed sideband sums (sb_win windows).
Read-only sqlite.  usage: python burst_view.py 954 2849 -> burst_view_954_2849.png"""
import sqlite3, sys, os, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from scipy.stats import gamma
HERE = os.path.dirname(os.path.abspath(__file__))
FILT = os.environ.get("FE_FILTER", "")             # readout-filter reanalysis of #1: outputs in out_filter/<FILT>/, spectra corrected in load()
if FILT:
    HERE = os.path.join(HERE, "out_filter", FILT); os.makedirs(HERE, exist_ok=True)
con = sqlite3.connect("file:D:/databases CD12_B5_F4/CD12_B5_F4v2.db?mode=ro", uri=True)
q = lambda s, *a: con.execute(s, a).fetchall()
_WF = os.path.join(HERE, "win_1.json"); W = json.load(open(_WF))["rows"] if os.path.exists(_WF) or not FILT else []   # sb_win windows (filter mode: after sb_win 1)
NA = 10.2                                                        # periodograms per burst: far-region per-bin scatter 0.314 = 1/sqrt(NA)
G10, G90 = gamma.ppf([0.1, 0.9], NA, scale=1 / NA)               # noise-only 10-90 % spread of one burst around the mean


def _load(rid):
    t = q("SELECT result_table_name FROM runs WHERE run_id=?", rid)[0][0]
    if "time_param" in [c[1] for c in q('PRAGMA table_info("%s")' % t)]:
        d = np.array(q('SELECT time_param, freq_param, avg_psd FROM "%s" WHERE avg_psd IS NOT NULL' % t), float)
        ts, fs = np.unique(d[:, 0]), np.unique(d[:, 1]); S = np.full((len(ts), len(fs)), np.nan)
        S[np.searchsorted(ts, d[:, 0]), np.searchsorted(fs, d[:, 1])] = d[:, 2]
        return fs, S * 1e15
    d = np.array(q('SELECT freq_param, avg_avg_psd_nodrive FROM "%s" WHERE avg_avg_psd_nodrive IS NOT NULL ORDER BY freq_param' % t), float)
    return d[:, 0], d[:, 1] * 1e15


def load(rid):
    """raw PSD (fW/Hz); filter mode: for every run but 1187, S - B minus its far level (90-110 kHz from the tone) divided by h, plus B"""
    fs, S = _load(rid)
    if FILT and rid != 1187:
        z = np.load(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "finite_exc", "out_filter", FILT, "h_%s.npz" % FILT))
        d = np.abs(fs - float(z["fF_Hz"])) / 1e3; D = S - B; D = D - np.median(D[..., (d > 90) & (d < 110)], -1, keepdims=True)
        S = B + D / np.interp(np.clip(fs, float(z["fF_Hz"]) - 40e3, float(z["fF_Hz"]) + 40e3), z["fs_Hz"], z["h"])   # h capped beyond +-40 kHz, as kerr_fit
    return fs, S


def bursts(drv):
    """per-burst PSD S, signal Sg (minus background run 1187 and far level), windows and per-burst sums for drive drv (uV)"""
    rid = q("SELECT r.run_id FROM runs r JOIN experiments e ON r.exp_id=e.exp_id WHERE e.name LIKE ? AND r.run_id BETWEEN 950 AND 1026 "
            "AND r.parameters LIKE 'time_param%'", "%%drive%du%%" % drv)[0][0]
    fs, S = load(rid); M = S.mean(0); df = (fs - fs[np.argmax(M)]) / 1e3; h = 0.5 * np.median(np.diff(df))
    r = [r for r in W if abs(r["V"] - drv / 1e3) < 0.006][0]; w = r["w"]
    Sg = S - B; Sg -= np.median(Sg[:, (np.abs(df) > 90) & (np.abs(df) < 110)], 1)[:, None]
    up = (df - w >= r["xa"] - h) & (df - w <= r["xb"] + h); lo = (-df - w >= r["xa"] - h) & (-df - w <= r["xb"] + h)
    Pt, Ap, Am = (Sg[:, m].sum(1) for m in (np.abs(df) < 0.3, up, lo))
    nz = {k: np.sqrt(np.sum(M[m] ** 2) / NA) / s.mean() for k, m, s in (("up", up, Ap), ("lo", lo, Am))}   # noise-only rms, independent bins
    return dict(rid=rid, df=df, S=S, M=M, Sg=Sg, w=w, r=r, Pt=Pt, Ap=Ap, Am=Am, nz=nz)


_, B = _load(1187)
if __name__ == "__main__":
    DR = [int(v) for v in sys.argv[1:]]
    fig = plt.figure(figsize=(8.2 * len(DR), 17)); gs = fig.add_gridspec(4, 2 * len(DR), height_ratios=[1.3, 1, 1, 1])
    for j, drv in enumerate(DR):
        D = bursts(drv); df, S, M, w, r, nb = D["df"], D["S"], D["M"], D["w"], D["r"], len(D["S"]); m = np.abs(df) < w + 2.5
        a = fig.add_subplot(gs[0, 2 * j:2 * j + 2])
        pc = a.pcolormesh(df[m], np.arange(nb), S[:, m], shading="auto", cmap="magma",
                          norm=LogNorm(vmin=0.7 * np.median(B[m]), vmax=np.percentile(S[:, m & (np.abs(df - w) < 0.5)], 99)))
        fig.colorbar(pc, ax=a, pad=0.01, label="PSD (fW/Hz)")
        a.set(xlabel="frequency from the tone (kHz)", ylabel="burst (~0.7 s apart)",
              title="#1 %.2f mV (run %d): all %d bursts, raw PSD, log colour; the tone saturates" % (drv / 1e3, D["rid"], nb))
        a = fig.add_subplot(gs[1, 2 * j:2 * j + 2])
        for b in S:
            a.plot(df[m], b[m], color="C0", lw=0.3, alpha=0.05)
        a.plot(df[m], M[m], "k", lw=1.2, label="mean of the bursts = the slice (run %d)" % (D["rid"] + 1))
        a.plot(df[m], B[m], "--", color="0.5", lw=1, label="background run 1187")
        a.set(yscale="log", ylim=(0.5 * np.median(B[m]), None), xlabel="frequency from the tone (kHz)", ylabel="PSD (fW/Hz)",
              title="all bursts overlaid (blue, thin)"); a.legend(fontsize=8, loc="upper right")
        for k, (s, nm) in enumerate(((1, "strong (upper)"), (-1, "weak (lower)"))):
            a = fig.add_subplot(gs[2, 2 * j + k]); x = s * df - w; mm = np.abs(x) < 2; o = np.argsort(x[mm])
            for b in S:
                a.plot(x[mm][o], b[mm][o], color="C3" if s > 0 else "C0", lw=0.3, alpha=0.07)
            a.fill_between(x[mm][o], G10 * M[mm][o], G90 * M[mm][o], color="0.5", alpha=0.35, lw=0, label="noise alone: 10-90 % of one burst")
            a.plot(x[mm][o], M[mm][o], "k", lw=1.2, label="mean")
            a.plot(x[mm][o], B[mm][o], "--", color="0.5", lw=1, label="background run")
            a.axvspan(r["xa"], r["xb"], color="y", alpha=0.15, lw=0, label="window of sideband_1_win")
            a.set(xlabel="outward from the sideband (kHz)", ylabel="PSD (fW/Hz)", ylim=(0, None), title="%s sideband, linear" % nm)
            a.legend(fontsize=7)
        a = fig.add_subplot(gs[3, 2 * j:2 * j + 2]); n = np.arange(nb); k10 = np.ones(10) / 10
        R = D["Ap"] / D["Am"]; cc = lambda y: np.corrcoef(D["Pt"], y)[0, 1]
        for y, c, lab in ((D["Pt"], "k", "tone power"), (D["Ap"], "C3", "strong window sum (noise alone %.0f %%)" % (100 * D["nz"]["up"])),
                          (D["Am"], "C0", "weak window sum (noise alone %.0f %%)" % (100 * D["nz"]["lo"]))):
            y = y / y.mean(); a.plot(n, y, color=c, lw=0.6, alpha=0.6, label="%s: rms %.1f %%" % (lab, 100 * y.std()))
            a.plot(n[5:-4], np.convolve(y, k10, "valid"), color=c, lw=2)
        a.set(xlabel="burst (~0.7 s apart)", ylabel="per burst / mean",
              title="per burst, normalised to the mean (thick: 10-burst running mean)\ncorrelation with the tone power: strong %+.2f, weak %+.2f, "
                    "R %+.2f" % (cc(D["Ap"]), cc(D["Am"]), cc(R)))
        a.legend(fontsize=8)
    fig.suptitle("#1 (v2 951), fridge 34 mK: bursts of the slices (each slice = mean of its %d bursts, ~97 s)" % nb, y=0.995)
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "burst_view_%s.png" % "_".join(sys.argv[1:])), dpi=110); plt.close(fig)
