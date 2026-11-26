"""Route B per sensor position: driven foldover peaks (driven_map.py) calibrated by the thermal softening slices
(softening_map.py) at the same position relative to the sensor Coulomb peak.  The peak drifts by ~1 mV/day, so each
ladder and each thermal series sits on its own axis V_rel = V - V_top, V_top = the transduction zero (dip between the
two flanks' lobes).  K = slope of f_pk against n_d over drives taken back to back (f0-free);
n_d = V_pk^2/(50 A_th)(nbar+1/2)."""
import os, csv, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.constants import h, k as kB
import driven_map as D
from driven_map import top

HERE = os.path.dirname(os.path.abspath(__file__))
SNR_MIN, FLAT, CORE = 8, (0.7, 1.43), 0.3   # linear readout: V_pk/drive within 30% of the weakest drive's;
                                            # lobe core: thermal area above 30% of its lobe's maximum
PTS = {r["tag"]: r for r in csv.DictReader(open(os.path.join(HERE, "rowdata", "thermal_points.csv")))}


def thermal(tag, T):
    d = np.loadtxt(os.path.join(HERE, "rowdata", tag + ".csv"), delimiter=",")
    V, snr, K, dK, G, f0, A = d.T[[0, 2, 3, 4, 5, 6, 7]]
    vt = top(V, np.nan_to_num(snr))
    ok = np.isfinite(A) & (A > 0) & (G < 1e4)
    okK = ok & (dK < 3 * abs(K) + 50)
    return dict(T=T, top=vt, Vr=V[ok] - vt, A=A[ok], f0=f0[ok], step=np.median(np.diff(V)), VrK=V[okK] - vt, K=K[okK], dK=dK[okK])


def at(th, key, q):
    """linear interpolation in V_rel between good slices; NaN outside them or across a gap > 2.5 steps"""
    x, y, q = th["Vr"], th[key], np.atleast_1d(q)
    j = np.clip(np.searchsorted(x, q), 1, len(x) - 1)
    ok = (q > x[0]) & (q < x[-1]) & ((x[j] - x[j - 1]) < 2.5 * th["step"])
    return np.where(ok, y[j - 1] + (y[j] - y[j - 1]) * (q - x[j - 1]) / (x[j] - x[j - 1]), np.nan)


def nd_of(R, A_fW, f0_MHz, T):
    return R ** 2 / (50 * A_fW * 1e-15) * (1 / np.expm1(h * f0_MHz * 1e6 / (kB * T)) + 0.5)


def fit(n, f, sf=125.0):
    """f = f0 + K n; K's error from the peak-frequency resolution sf (half a 250 Hz bin)"""
    A = np.c_[np.ones_like(n), n]
    (f0, K), *_ = np.linalg.lstsq(A, f, rcond=None)
    return K, sf / np.sqrt(np.sum((n - n.mean()) ** 2)), f0


def group_B():
    """the three weakest ladders, taken back to back (Sep 13, 17:00-21:04, tops within 0.08 mV).  The 1.25-10 mV
    ladders (Sep 12 22:38 - Sep 13 10:07) are left out: f0 jumps by +-10 kHz between them.  Area profile: the Sep 16
    softening slices, scaled to the same-day thermal run 1156 (Sep 13 23:59, ch06 821.9 mV, peak at 822.15 mV)"""
    L = [d for (r0, r1), d in D.load("v8_grpB")[1] if r0 in (995, 954, 913)]
    th = thermal("softening_v8_1976", 0.1395)
    P = PTS["B_v8_1156"]; T = float(P["T_mK"]) * 1e-3
    vr_ref = float(P["V_mV"]) - 822.15
    s = float(P["area_fW"]) / at(th, "A", vr_ref)[0]
    lmax = {sg: th["A"][np.sign(th["Vr"]) == sg].max() for sg in (-1, 1)}
    tops = [top(d["V"], np.where(d["snr"] > SNR_MIN, d["Rpk"], 0)) for d in L]
    out = []
    for k, V in enumerate(L[0]["V"]):
        Vr = V - np.mean(tops)
        A0, f0t = at(th, "A", Vr)[0], at(th, "f0", Vr)[0]
        R, amp, f = (np.array([d[q][k] for d in L]) for q in ("Rpk", "amp", "fpk"))
        ok = np.array([d["snr"][k] > SNR_MIN for d in L])
        if not np.isfinite(A0) or not ok[0]:
            continue
        t = R / amp / (R[0] / amp[0])
        use = ok & (t > FLAT[0]) & (t < FLAT[1])
        if use.sum() < 2:
            continue
        n = nd_of(R, s * A0, f0t, T)
        K, dK, f0 = fit(n[use], f[use])
        Kraw = fit(nd_of(R, A0, f0t, th["T"])[use], f[use])[0]
        out.append(dict(V=V, Vr=Vr, n=n, f=f, use=use, t=t, K=K, dK=dK, Kraw=Kraw, f0bb=f0,
                        core=A0 > CORE * lmax[np.sign(Vr)]))
    return th, tops, s, vr_ref, float(P["f0_MHz"]), out


def g2_points():
    """v8 g2=-3.735 V: 5 and 10 mV ladders (Sep 10 19:14 - Sep 11 07:41, transduction zero 864.68 mV) against
    thermal runs 225 and 253 (Sep 11 08:35/09:01, peak 864.74 mV in the sweeps around them)"""
    d5, d10 = [d for rr, d in D.load("v8_g2-3.735")[1]]
    tl = top(d5["V"], d5["Rpk"])
    res = []
    for tag in ("g2_v8_225", "g2_v8_253"):
        P = PTS[tag]; Vr = float(P["V_mV"]) - 864.74
        k = int(np.argmin(abs(d5["V"] - tl - Vr)))
        T, A, f0 = float(P["T_mK"]) * 1e-3, float(P["area_fW"]), float(P["f0_MHz"])
        n5, n10 = nd_of(d5["Rpk"][k], A, f0, T), nd_of(d10["Rpk"][k], A, f0, T)
        f5, f10 = d5["fpk"][k], d10["fpk"][k]
        res.append(dict(tag=tag, Vr=Vr, V=d5["V"][k], f0=f0 * 1e6, G=float(P["Gamma_Hz"]), Kth=float(P["K_th_Hz"]),
                        n5=n5, n10=n10, f5=f5, f10=f10, t=(d10["Rpk"][k] / 10) / (d5["Rpk"][k] / 5),
                        K2=(f10 - f5) / (n10 - n5), K2d=(f10 - f5) / (3 * n5), K5=(f5 - f0 * 1e6) / n5))
    return res


if __name__ == "__main__":
    th, tops, s, vr_ref, f0ref, B = group_B()
    print("B: thermal top %.3f  ladder tops %s  same-day area scale %.2f" % (th["top"], np.round(tops, 3), s))
    with open(os.path.join(HERE, "rowdata", "backbone_soft_B.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["V_mV", "Vrel_mV", "core", "drives_used", "K_Hz", "dK_Hz", "K_unscaled_Hz", "f0bb_MHz"])
        for r in B:
            w.writerow(["%.3f" % r["V"], "%+.3f" % r["Vr"], int(r["core"]), r["use"].sum(), "%.2f" % r["K"], "%.2f" % r["dK"],
                        "%.2f" % r["Kraw"], "%.6f" % (r["f0bb"] / 1e6)])
            print("  V %.3f Vr %+.3f core %d n %s t %s K %6.2f +- %5.2f (unscaled %6.2f)  f0bb-f0(1156) %+5.1f kHz"
                  % (r["V"], r["Vr"], r["core"], np.round(r["n"]), np.round(r["t"], 2), r["K"], r["dK"], r["Kraw"],
                     (r["f0bb"] - f0ref * 1e6) / 1e3))
    G2 = g2_points()
    for r in G2:
        print("  g2 %s Vr %+.2f V %.3f f0th %.4f n5 %.0f n10 %.0f t %.2f K2 %.1f K2(drive) %.1f K5 %.1f Kth %.0f"
              % (r["tag"], r["Vr"], r["V"], r["f0"] / 1e6, r["n5"], r["n10"], r["t"], r["K2"], r["K2d"], r["K5"], r["Kth"]))

    fig, ax = plt.subplots(2, 2, figsize=(13, 9.5)); ax = ax.ravel()
    core = [r for r in B if r["core"]]
    for c, r in zip(plt.cm.viridis(np.linspace(0, 0.9, len(core))), core):
        u = r["use"]
        ax[0].plot(r["n"][u], (r["f"][u] - r["f0bb"]) / 1e3, "o", color=c, label=r"$V_{rel}$=%+.2f mV: K=%.1f Hz" % (r["Vr"], r["K"]))
        ax[0].plot(r["n"][~u], (r["f"][~u] - r["f0bb"]) / 1e3, "x", color=c)
        nn = np.linspace(0, r["n"].max(), 10)
        ax[0].plot(nn, r["K"] * nn / 1e3, "-", color=c, lw=0.8)
    ax[0].set(xlabel=r"$n_d$", ylabel=r"$f_{pk}-f_0^{bb}$ (kHz)",
              title="(a) group B backbones, 0.157/0.312/0.625 mV (x: readout not linear)")
    ax[0].legend(fontsize=7)
    for r in B:
        ax[1].errorbar(r["Vr"], r["K"], r["dK"], fmt="o" if r["core"] else "o", mfc=None if r["core"] else "none",
                       color="C0" if r["core"] else "0.5", ms=6, capsize=2)
        ax[1].plot(r["Vr"], r["Kraw"], "_", color="C0" if r["core"] else "0.6", ms=10, mew=1.5)
    ax[1].plot(th["VrK"], th["K"], ".", color="0.75", ms=3, label=r"$K_{th}$, Sep 16 thermal slices")
    for v, lab, m in ((14.2, r"#7 satellites", "s"), (20.0, r"#7 $K_{th}$", "D"), (7.9, r"#7 foldover", "^")):
        ax[1].plot(vr_ref + 0.0, v, m, color="C3", ms=7, mfc="none", label=lab)
    ax[1].axhline(0, color="0.7", lw=0.6)
    ax[1].set_ylim(-30, 45)
    ax[1].set(xlabel=r"$V_{rel}$ (mV)", ylabel="K (Hz)",
              title="(b) group B: K per position (filled: lobe core; bar: Sep 16 area scale)")
    ax[1].legend(fontsize=7, loc="lower left")
    for t125 in (872.27, 872.34, 872.41):
        d3, d1 = [d for rr, d in D.load("v8_grpC")[1]]
        t3 = top(d3["V"], np.where(d3["snr"] > SNR_MIN, d3["Rpk"], 0))
        g1 = d1["snr"] > SNR_MIN
        ax[2].plot(d1["V"][g1] - t125, d1["fpk"][g1] / 1e6, "s-" if t125 == 872.34 else "-", color="C3", ms=4,
                   lw=1.2 if t125 == 872.34 else 0.5, label="1.25 mV, top %.2f mV" % t125)
    g3 = d3["snr"] > SNR_MIN
    ax[2].plot(d3["V"][g3] - t3, d3["fpk"][g3] / 1e6, "o-", color="C0", ms=3, lw=1, label="0.312 mV, top %.2f mV" % t3)
    thC = thermal("softening_v8_1490", 0.1365)
    ax[2].plot(thC["Vr"], thC["f0"], ".", color="0.6", ms=3, label="thermal $f_0$ (Sep 15), top %.2f mV" % thC["top"])
    ax[2].set(xlabel=r"$V_{rel}$ (mV)", ylabel=r"$f_{pk}$ (MHz)", title="(c) group C: peak position, 0.312 vs 1.25 mV")
    ax[2].legend(fontsize=7)
    for c, r in zip(("C0", "C3"), G2):
        n = np.array([0, r["n5"], r["n10"]]); f = (np.array([r["f0"], r["f5"], r["f10"]]) - r["f0"]) / 1e3
        ax[3].plot(n, f, "o-", color=c, label=r"%s, $V_{rel}$=%+.2f mV: $K_2$=%.0f Hz, $K_5$=%.0f Hz" % (r["tag"][3:], r["Vr"], r["K2"], r["K5"]))
        ax[3].plot(4 * r["n5"], f[2], "o", mfc="none", color=c)
    ax[3].set(xlabel=r"$n_d$ (open: 10 mV with amplitude $\propto$ drive)", ylabel=r"$f_{pk}-f_0^{th}$ (kHz)",
              title="(d) v8 g2=-3.735 V: thermal f0, 5 mV, 10 mV")
    ax[3].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "figs", "backbone_soft.png"), dpi=140)
    print("wrote figs/backbone_soft.png")
