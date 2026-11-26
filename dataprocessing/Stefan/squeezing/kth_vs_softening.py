"""Does K_th follow position on the sensor peak, the slope or the curvature of the softening curve?  Per series: cubic
spline through the tracked mode frequency f(V) over the fitted range (smoothing 3x the point-to-point scatter), its slope
f' and curvature f'' at each fitted slice, and rank correlations of K_th with V, f' and f''.
Skewed gate noise would make K_th follow sign(f'); symmetric gate noise, and a Kerr term from the sensor's charge
(even derivatives of its occupation, symmetric about the peak centre), would follow f''."""
import os, pickle, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.interpolate import UnivariateSpline
from scipy.stats import spearmanr
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
SER = [("v2_471", "A", None), ("v3_132", "A", None), ("v3_196", "A", None), ("v3_260", "A", None), ("v3_324", "A", None),
       ("v8_1323", "C", None), ("v8_1490", "C", (871.2, 872.4)), ("v8_1976", "B", None)]
GC = dict(A="C3", C="C2", B="C0", **{"g2 -0.644": "C0", "g2 -1.615": "C1", "g2 -2.055": "C2", "g2 -2.49": "C4", "g2 -0.427": "C5"})
SM = 3


def series(tag, vr):
    z = np.loadtxt(os.path.join(HERE, "rowdata", "softening_%s.csv" % tag), delimiter=",")
    ok = np.isfinite(z[:, 3]) & (z[:, 4] < 3 * abs(z[:, 3]) + 50) & (z[:, 5] < 1e4)
    if vr:
        ok &= (z[:, 0] >= vr[0]) & (z[:, 0] <= vr[1])
    K, V, G = z[ok, 3].copy(), z[ok, 0], z[ok, 5]
    cf = os.path.join(HERE, "cache", "thermal_forced_softening_%s.pkl" % tag)
    if os.path.exists(cf):                                 # local-minimum fits replaced by the better K >= 0 solution
        C = pickle.load(open(cf, "rb"))
        for i, k in enumerate(np.where(ok)[0]):
            if k in C and C[k]["Rp"] < 1:
                K[i] = C[k]["Kp"]
    m = np.isfinite(z[:, 1]) & (z[:, 0] >= V.min() - 0.2) & (z[:, 0] <= V.max() + 0.2)
    Vt, ft = z[m, 0], z[m, 1] * 1e3
    sd = 1.4826 * np.median(abs(np.diff(ft, 2))) / np.sqrt(6) + 0.05
    return V, K, Vt, ft, UnivariateSpline(Vt, ft, k=3, s=len(Vt) * (SM * sd) ** 2), G


def run(SER, sfx="", title="", absd=False):                 # absd: also |f'|, and the linewidth against |f'|
    out = {}
    nc = 4 if len(SER) > 5 else (3 if len(SER) == 5 else len(SER))
    fig, ax = plt.subplots(int(np.ceil(len(SER) / nc)), nc, figsize=(4.75 * nc, 4.3 * np.ceil(len(SER) / nc)), squeeze=False)
    for a in ax.ravel()[len(SER):]:
        a.set_axis_off()
    for (tag, grp, vr), a in zip(SER, ax.ravel()):
        V, K, Vt, ft, sp, G = series(tag, vr)
        f1, f2 = sp.derivative(1)(V), sp.derivative(2)(V)
        (rv, pv), (r1, p1), (r2, p2) = spearmanr(K, V), spearmanr(K, f1), spearmanr(K, f2)
        (ra, pa), (rg, pg) = spearmanr(K, abs(f1)), spearmanr(G, abs(f1))
        out[tag] = dict(group=grp, n=int(len(K)), rho_V=rv, p_V=pv, rho_slope=r1, p_slope=p1, rho_curv=r2, p_curv=p2,
                        rho_abs=ra, p_abs=pa, rho_G_abs=rg, p_G_abs=pg, K_med=float(np.median(K)), G_med=float(np.median(G)),
                        sign_slope=float(np.mean(np.sign(K) == np.sign(f1))), sign_curv=float(np.mean(np.sign(K) == np.sign(f2))))
        print("%-8s %s n=%2d  rho(K,V) %+.2f (p %.3f)  rho(K,f') %+.2f (p %.3f)  rho(K,f'') %+.2f (p %.3f)  rho(K,|f'|) %+.2f (p %.3f)"
              "  rho(Gamma,|f'|) %+.2f (p %.3f)" % (tag, grp, len(K), rv, pv, r1, p1, r2, p2, ra, pa, rg, pg))
        Vg = np.linspace(V.min(), V.max(), 300)
        a.plot(V, K, "o", color=GC[grp], ms=4, zorder=5, label=r"$K_{th}$ ($\rho$ with $V$: %+.2f)" % rv)
        for d, col, ls, lab, rr in ((1, "k", "-", "slope f'", r1), (2, "m", "--", "curvature f''", r2)) + (((-1, "C2", ":", "|f'|", ra),) if absd else ()):
            fn = (lambda v: abs(sp.derivative(1)(v))) if d < 0 else sp.derivative(d)
            g = fn(V)
            q = least_squares(lambda p: p[0] + p[1] * g - K, [np.median(K), 0], loss="soft_l1").x
            a.plot(Vg, q[0] + q[1] * fn(Vg), ls, color=col, lw=1.3, label=r"best fit $\propto$ %s ($\rho$ %+.2f)" % (lab, rr))
        a2 = a.twinx()
        a2.plot(Vt, ft - np.median(ft), ".", color="0.75", ms=3)
        a2.plot(Vg, sp(Vg) - np.median(ft), "-", color="0.6", lw=1)
        a2.set_ylabel("mode frequency (kHz, grey)", color="0.5", fontsize=8); a2.tick_params(labelsize=7, colors="0.5")
        a.set_zorder(a2.get_zorder() + 1); a.patch.set_visible(False)
        q1, q9 = np.percentile(K, [5, 95]); pad = 0.3 * (q9 - q1) + 10
        a.set(xlabel="V_ch06 (mV)", ylabel=r"$K_{th}$ (Hz)", ylim=(q1 - pad, q9 + pad), title="%s, %s, %d slices" % (tag.replace("_", " "), grp if len(grp) > 1 else "group " + grp, len(K)))
        a.axhline(0, color="0.7", lw=0.6)
        a.legend(fontsize=7, loc="best")
    fig.suptitle(r"$K_{th}$ per slice against position, and against the slope and curvature of the series' own softening curve "
                 "(grey, right axis; spline smoothed to %dx the point scatter)" % SM, fontsize=11.5)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "figs", "kth_vs_softening%s.png" % sfx), dpi=130); plt.close(fig)

    fig, a = plt.subplots(figsize=(8.5, 1.4 + 0.42 * len(SER)))
    y = np.arange(len(SER))[::-1]
    keys = (("V", "position V", "o"), ("slope", "slope f'", "s"), ("curv", "curvature f''", "D")) + ((("abs", "|f'|", "^"),) if absd else ())
    for j, (key, lab, mk) in enumerate(keys):
        for yy, (tag, grp, _) in zip(y, SER):
            o = out[tag]
            a.plot(o["rho_" + key], yy + 0.6 * (0.5 - j / (len(keys) - 1)), mk, color=GC[grp], ms=7, mfc=GC[grp] if o["p_" + key] < 0.05 else "none",
                   label=lab if (yy == y[0]) else None)
    a.legend(fontsize=8, loc="upper left" if absd else "lower left", title="filled: p < 0.05", title_fontsize=8)
    for h in (-1, 1):
        a.axvline(0, color="0.6", lw=0.8)
    a.set_yticks(y); a.set_yticklabels(["%s (%s, n=%d)" % (t.replace("_", " "), g if len(g) > 1 else "group " + g, out[t]["n"]) for t, g, _ in SER])
    a.set(xlabel=r"rank correlation of $K_{th}$ with ...", xlim=(-1, 1), title=r"$K_{th}$ vs position, slope and curvature, per series")
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "figs", "kth_vs_softening%s_summary.png" % sfx), dpi=130); plt.close(fig)
    json.dump(out, open(os.path.join(HERE, "rowdata", "kth_vs_softening%s.json" % sfx), "w"), indent=1, default=float)
    print("wrote figs/kth_vs_softening%s.png and _summary" % sfx)
    return out


V39 = [("v39_16", "g2 -0.644", None), ("v39_174", "g2 -1.615", None), ("v39_332", "g2 -2.055", None), ("v39_490", "g2 -2.49", None),
       ("v39_646", "g2 -0.427", None)]
if __name__ == "__main__":
    run(SER)
    v39 = [s for s in V39 if os.path.exists(os.path.join(HERE, "rowdata", "softening_%s.csv" % s[0]))]
    if v39:
        run(v39, "_v39", absd=True)
