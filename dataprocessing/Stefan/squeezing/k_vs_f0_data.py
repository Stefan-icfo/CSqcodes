"""One plot per point of k_vs_f0.png (memo v27, data behind the K-f0 figure): foldover traces + backbone fit (squares),
Route B 5/10 mV peaks against n_d (triangle), the v39 thermal slice nearest each series' median K_th (open triangles).
Satellite points (circles) use the existing ridge_*.png heatmaps."""
import os, json, pickle, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import foldover_fit as F
import backbone_soft as B
from kerr_fit import fit_thermal_kerr_cached, _kerr_scaled
from thermal_forced import SEEDS

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "memos", "figs", "figs_short_v23")
FOLD = {"H v8 67": ("F1", "v8 67"), "G v8 1297": ("F2", "C v8 1297"), "F v8 460": ("F3", "B v8 460"), "B v8 1160": ("F4", "B v8 1160"),
        "E v9 83": ("F5", "v9 83"), "D v9 376": ("F6", "v9 376"), "C v9 758": ("F7", "v9 758")}
SMOOTH = {"F v8 460": 21}                             # thermal reference rolling-averaged (bins) before its Kerr fit
VMAX = {"B v8 1160": 250e-6}                         # above this V_pk the sensor leaves the linear slope of its Coulomb peak
SINGLE = "H v8 67"                                   # lower drives too noisy: highest used trace alone (as foldover_single.py)
V39 = [("v39_646", -0.427), ("v39_16", -0.644), ("v39_174", -1.615), ("v39_332", -2.055), ("v39_490", -2.49)]


def fold_cache(label, rows, pk, amp, fpk, Rpk, nd, Krow, th, out, used):
    pickle.dump(dict(label=label, pk=[p[2:4] for p in pk], fpk=fpk, Rpk=Rpk, out=out, used=used),
                open(os.path.join(HERE, "cache", "kf0pt_%s.pkl" % label.replace(" ", "_")), "wb"))


def single(f, r, f0th, fjump):
    """upper branch of one trace: thermal f0 up to the jump, monotonically rising envelope"""
    m = np.flatnonzero((f >= f0th) & (f <= fjump)); keep, top = [], 0.0
    for i in m:
        if r[i] >= 0.98 * top:
            keep.append(i)
        top = max(top, r[i])
    return f[keep], r[keep]


def fold_plot(label):
    cf = os.path.join(HERE, "cache", "kf0pt_%s.pkl" % label.replace(" ", "_"))
    z = pickle.load(open(cf, "rb"))
    if "th" not in z:
        d = [x for x in F.DATASETS if x[0] == label][0]
        th = F.thermal(d[1], d[3], d[4])
        z["th"] = dict({k: th[k] for k in ("x", "y", "pivot", "popt_scaled", "f0", "Gamma")}, run=d[3])
        pickle.dump(z, open(cf, "wb"))
    fpk, Rpk, out, used, th = z["fpk"], z["Rpk"], z["out"], z["used"], z["th"]
    s = out["v2_th"] / (out["nbar"] + 0.5)
    if label in VMAX:
        used = used & (Rpk < VMAX[label])
    if label in SMOOTH:
        n = SMOOTH[label]
        th = dict(th, y=np.convolve(th["y"], np.ones(n) / n, "same"))
        r = fit_thermal_kerr_cached("kf0pt_%s_s%d" % (label.replace(" ", "_"), n), th["x"], th["y"])
        th.update(pivot=r["pivot"], popt_scaled=r["popt_scaled"], f0=r["f0"], Gamma=r["Gamma"])
        s = 50 * r["area_W"] / (out["nbar"] + 0.5)
        out = dict(out, K=out["c"] * s)
    tag, name = FOLD[label]
    fig, ax = plt.subplots(figsize=(6, 4.2))
    if label == SINGLE:
        i = np.flatnonzero(used)[np.argmax(Rpk[used])]
        f, r = z["pk"][i]
        fb, Vb = single(f, r, out["f0_th"], fpk[i])
        f0, b, _, r2 = F._lin((Vb * 1e6) ** 2, fb)
        K = b * 1e12 * s
        ax.plot(f / 1e6, r * 1e6, color="C0", lw=0.8, label="highest drive used")
        ax.plot(fb / 1e6, Vb * 1e6, ".", color="r", ms=3, label="upper branch, fitted")
        vmax, fu, note = Vb.max(), np.r_[fb, out["f0_th"]], "highest drive only"
    else:
        for c, (f, r) in zip(plt.cm.viridis(np.linspace(0, 0.9, used.sum())), [p for p, u in zip(z["pk"], used) if u]):
            ax.plot(f / 1e6, r * 1e6, color=c, lw=0.8)
        ax.plot(fpk[used] / 1e6, Rpk[used] * 1e6, "o", color="r", ms=4, label="backbone, used (%d traces)" % used.sum())
        f0, b, K = out["f0_bb"], out["c"] * 1e-12, out["K"]
        if label in VMAX:
            f0, b, _, _ = F._lin((Rpk[used] * 1e6) ** 2, fpk[used]); K = b * 1e12 * s
        vmax, fu, note = Rpk[used].max(), np.r_[fpk[used], out["f0_th"], out["f0_bb"]], "%d higher drives not used" % (~used).sum()
    vv = np.linspace(0, vmax, 100)
    ax.plot((f0 + b * (vv * 1e6) ** 2) / 1e6, vv * 1e6, "k-", lw=1, label=r"fit $f=f_0+cV^2$")
    ax.axvline(out["f0_th"] / 1e6, color="g", ls="--", lw=0.8, label="thermal $f_0$")
    pad = max(np.ptp(fu), 4 * out["Gamma"])
    ax.set(xlim=((fu.min() - pad) / 1e6, (fu.max() + 3.5 * pad) / 1e6), ylim=(0, 1.3 * vmax * 1e6),
           xlabel="drive frequency (MHz)", ylabel=r"$|V_r|$ ($\mu$V)", title="%s  %s: K = %.3g Hz, %.0f mK (%s)" % (tag, name, K, out["T"] * 1e3, note))
    ax.ticklabel_format(axis="x", useOffset=False)
    ax.legend(fontsize=7, loc="upper left")
    a = ax.inset_axes([0.66, 0.42, 0.32, 0.4])
    dx = (th["x"] * 1e6 - th["f0"]) / 1e3; w = np.abs(dx) < 12 * th["Gamma"] / 1e3
    a.plot(dx[w], th["y"][w] * 1e15, ".", color="0.5", ms=1.5)
    a.plot(dx[w], _kerr_scaled((th["x"][w] * 1e6 - th["pivot"]) / 1e3, *th["popt_scaled"]), "-", color="C3", lw=1)
    a.set_title("thermal run %d%s" % (th["run"], ", %d-bin average" % SMOOTH[label] if label in SMOOTH else ""), fontsize=6.5, pad=2)
    a.set_xlabel("f - f$_0$ (kHz)", fontsize=6, labelpad=1); a.set_ylabel("fW/Hz", fontsize=6, labelpad=1)
    a.tick_params(labelsize=5.5, pad=1)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "kf0pt_%s.png" % name.replace(" ", "_")), dpi=120); plt.close(fig)
    return K


def route_b():
    """v8 g2 = -3.735 V, single 5 mV upward sweep at the sensor position of thermal run 253: K = (f_pk - f0_th)/n_d.
    (The 10 mV traces are saturated and run 225's thermal spectrum is double-peaked: not used.)
    Inset: thermal run 253 (bg 255) with its Kerr fit."""
    r = [q for q in B.g2_points() if q["tag"] == "g2_v8_253"][0]
    (_, d5), _ = B.D.load("v8_g2-3.735")[1]
    B.D.qc.initialise_or_create_database_at(os.path.join(F.ROOT, "CD12_B5_F4v8.db"))
    k = int(np.argmin(abs(d5["V"] - r["V"])))
    fig, ax = plt.subplots(figsize=(6, 4.2))
    ax.plot(d5["f"][k] / 1e6, d5["r"][k] * 1e6, "-", color="C3", lw=0.8, label="5 mV, $V_{ch06}$ = %.2f mV" % d5["V"][k])
    ax.plot(r["f5"] / 1e6, d5["Rpk"][k] * 1e6, "o", color="r", ms=5, label="foldover peak, $n_d$ = %.0f" % r["n5"])
    ax.axvline(r["f0"] / 1e6, color="g", ls="--", lw=0.8, label="thermal $f_0$ (run 253)")
    x, y, _ = F.load_psd(253); _, yb, _ = F.load_psd(255); m = min(len(y), len(yb)); x, y = x[:m], y[:m] - yb[:m]
    t = fit_thermal_kerr_cached("kf0pt_routeB_253", x, y)
    a = ax.inset_axes([0.64, 0.42, 0.34, 0.4])
    dx = (x * 1e6 - t["f0"]) / 1e3; w = np.abs(dx) < 12 * t["Gamma"] / 1e3
    a.plot(dx[w], np.convolve(y, np.ones(5) / 5, "same")[w] * 1e15, ".", color="0.5", ms=1.5)
    a.plot(dx[w], _kerr_scaled((x[w] * 1e6 - t["pivot"]) / 1e3, *t["popt_scaled"]), "-", color="C3", lw=1)
    a.set_title("thermal run 253 (5-bin avg.)", fontsize=6.5, pad=2)
    a.set_xlabel("f - f$_0$ (kHz)", fontsize=6, labelpad=1); a.set_ylabel("fW/Hz", fontsize=6, labelpad=1)
    a.tick_params(labelsize=5.5, pad=1)
    ax.set(xlim=((r["f0"] - 150e3) / 1e6, (r["f5"] + 250e3) / 1e6), ylim=(0, 1.4 * d5["Rpk"][k] * 1e6), xlabel="drive frequency (MHz)",
           ylabel=r"$|V_r|$ ($\mu$V)", title="R  v8 g2 = -3.735 V: K = $(f_{pk}-f_0)/n_d$ = %.1f Hz (one drive)" % r["K5"])
    ax.ticklabel_format(axis="x", useOffset=False)
    ax.legend(fontsize=7, loc="upper left")
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "kf0pt_routeB.png"), dpi=120); plt.close(fig)
    print("Route B K5 (253): %.2f Hz at f0 %.6f MHz" % (r["K5"], r["f0"] / 1e6))


def v39(tag, g2):
    C = pickle.load(open(os.path.join(HERE, "cache", "thermal_forced_softening_%s.pkl" % tag), "rb"))
    jobs = pickle.load(open(os.path.join(HERE, "cache", "softjobs_%s.pkl" % tag), "rb"))
    ks = sorted(C); K = np.array([C[k]["Kp"] if C[k]["Rp"] < 1 else C[k]["K"] for k in ks])
    s = json.load(open(os.path.join(HERE, "rowdata", "soft_v39_summary.json")))[tag]
    kt = 0.5 * (s["lo_Kmed"] + s["up_Kmed"])
    k = ks[int(np.argmin(abs(K - kt)))]
    tg, x, y = jobs[k]
    r = fit_thermal_kerr_cached(tg, x, y, seeds=SEEDS)
    df0, G = r["popt_scaled"][:2]
    d = (x * 1e6 - r["pivot"]) / 1e3; w = abs(d - df0) < 10 * G
    fig, ax = plt.subplots(figsize=(6, 4.2))
    ax.plot(d[w] - df0, np.convolve(y * 1e15, np.ones(5) / 5, "same")[w], ".", color="0.5", ms=2.5, label="data (5-bin avg.)")
    fg = np.linspace(d[w][0], d[w][-1], 800)
    ax.plot(fg - df0, _kerr_scaled(fg, *r["popt_scaled"]), "-", color="C3", lw=1.6, label=r"Kerr fit: $K_{th}$ = %.1f Hz" % (C[k]["Kp"] if C[k]["Rp"] < 1 else C[k]["K"]))
    ax.set(xlabel="f - f$_0$ (kHz)", ylabel="thermal PSD (fW/Hz)",
           title="T%d  v39 g2 = %.3f V: $K_{th}$ %.1f / %.1f Hz below / above top" % (
               [t for t, _ in V39].index(tag) + 1, g2, s["lo_Kmed"], s["up_Kmed"]))
    ax.title.set_fontsize(10)
    ax.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "kf0pt_%s.png" % tag), dpi=120); plt.close(fig)


if __name__ == "__main__":
    F._plot = fold_cache
    for d in F.DATASETS:
        if d[0] in FOLD:
            if not os.path.exists(os.path.join(HERE, "cache", "kf0pt_%s.pkl" % d[0].replace(" ", "_"))):
                F.run(*d)
            print(FOLD[d[0]], "K %.3g" % fold_plot(d[0]), flush=True)
    route_b()
    for t, g in V39:
        v39(t, g)
