"""Thermal Kerr fit per slice of one softening series, free and with K held >= 0 (example_fits.sign_fit): K against
position both ways, the chi^2 cost of forcing, and example slices with the free fit, the forced fit and K = 0."""
import os, sys, pickle, multiprocessing, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from scipy.constants import h, k as kB
from kerr_fit import fit_thermal_kerr_cached, _kerr_scaled
import backbone_soft as B

HERE = os.path.dirname(os.path.abspath(__file__))
SEEDS = (-5, -2.5, -1.2, -0.5, 0.0, 0.5, 1.2, 2.5, 5)
COL = ["C0", "C1", "C2", "C4", "C5", "C6", "C8", "C9"]


def one(job):
    from example_fits import sign_fit, rss_of
    (tg, x, y), T, fmin = job
    r = fit_thermal_kerr_cached(tg, x, y, seeds=SEEDS, **({} if fmin is None else dict(floor_min=fmin)))
    cf, rb = h * r["f0"] / (kB * T), rss_of(r, x, y)
    o = dict(K=r["beta"] * cf, dK=r["perr"][2] * r["Gamma"] * cf, G=r["Gamma"], Kp=r["beta"] * cf, dKp=r["perr"][2] * r["Gamma"] * cf,
             Rp=1.0, zero=False, R0=np.nan, pf=None, p0=None)
    if r["eta"] < 0:
        q = sign_fit(r, x, y, +1, fmin)
        if q:
            p, rss, pc = q
            o.update(Kp=p[2] * p[1] * 1e3 * cf, dKp=np.sqrt(abs(pc[2, 2])) * p[1] * 1e3 * cf, Rp=rss / rb, zero=p[2] < 1e-3, pf=p)
    l = sign_fit(r, x, y, 0, fmin)
    if l:
        o.update(R0=l[1] / rb, p0=l[0])
    return o


def run(tag, T0, vr=(-np.inf, np.inf), fmin=None):         # fmin: lower bound on the fitted floor (fW/Hz)
    sfx = "" if fmin is None else "_f%g" % fmin
    th = B.thermal(tag, T0)
    mp = np.load(os.path.join(HERE, "cache", tag + "_map.npz"))
    T = float(mp["T"])
    z = np.loadtxt(os.path.join(HERE, "rowdata", tag + ".csv"), delimiter=",")
    ok = np.isfinite(z[:, 3]) & (z[:, 4] < 3 * abs(z[:, 3]) + 50) & (z[:, 5] < 1e4)
    jobs = pickle.load(open(os.path.join(HERE, "cache", "softjobs_%s.pkl" % tag.split("_", 1)[1]), "rb"))
    ks = [k for k in np.where(ok & (z[:, 0] >= vr[0]) & (z[:, 0] <= vr[1]))[0] if k in jobs]
    cf = os.path.join(HERE, "cache", "thermal_forced_%s%s.pkl" % (tag, sfx))
    C = pickle.load(open(cf, "rb")) if os.path.exists(cf) else {}
    todo = [k for k in ks if k not in C]
    if todo:
        with multiprocessing.Pool(6) as pool:
            C.update(zip(todo, pool.map(one, [(jobs[k], T, fmin) for k in todo])))
        pickle.dump(C, open(cf, "wb"))
    res = [C[k] for k in ks]
    for r in res:                     # forced fit better than the 'free' one: the free fit sat in a local minimum
        r["local"] = r["Rp"] < 1
    V = z[ks, 0]
    g = lambda q: np.array([r[q] for r in res], float)
    K, dK, Kp, dKp, Rp, R0, zero, loc = g("K"), g("dK"), g("Kp"), g("dKp"), g("Rp"), g("R0"), g("zero").astype(bool), g("local").astype(bool)
    K, dK = np.where(loc, Kp, K), np.where(loc, dKp, dK)       # the K >= 0 solution is the global best there
    neg = K < 0
    if loc.any():
        print("free fit in a local minimum (forced fit better) at V =", V[loc], "chi2 ratio", Rp[loc])
    top = th["top"]
    ex = []                                                     # 4 slices per side, evenly spread in position
    for side in (V < top, V > top):
        i = np.where(side)[0]
        ex += list(i[np.round(np.linspace(0.08, 0.92, min(4, len(i))) * (len(i) - 1)).astype(int)]) if len(i) else []

    # overview: map, K free, K forced >= 0, chi^2 cost
    fig, ax = plt.subplots(1, 4, figsize=(19, 6.2), sharey=True, gridspec_kw=dict(width_ratios=[1.5, 1, 1, 1]))
    x, Vm, sm, fref = mp["x"], mp["V"], mp["sm"], float(mp["fref"])
    dV = np.median(np.diff(Vm)); vmin = np.nanpercentile(sm[sm > 0], 30)
    im = ax[0].imshow(np.clip(sm, vmin, None), aspect="auto", origin="lower", interpolation="nearest", cmap="Greens",
                      norm=LogNorm(vmin, np.nanmax(sm)), extent=[(x[0] - fref) * 1e3, (x[-1] - fref) * 1e3, Vm[0] - dV / 2, Vm[-1] + dV / 2])
    plt.colorbar(im, ax=ax[0], label="fW/Hz (smoothed)", pad=0.01)
    ax[0].set(xlabel="f - %.4f MHz (kHz)" % fref, ylabel="V_ch06 (mV)", title="thermal PSD vs sensor position")
    ax[1].errorbar(K, V, xerr=dK, fmt="o", ms=3.5, color="C3", ecolor="0.6", elinewidth=0.8, label="free fit")
    ax[2].errorbar(Kp[~neg], V[~neg], xerr=dKp[~neg], fmt="o", ms=3.5, color="C3", ecolor="0.6", elinewidth=0.8, label="free fit already $\\geq$ 0")
    f = neg & ~zero
    ax[2].errorbar(Kp[f], V[f], xerr=dKp[f], fmt="s", ms=4, color="k", ecolor="0.4", elinewidth=0.8, label="free < 0, forced")
    if (neg & zero).any():
        ax[2].plot(Kp[neg & zero], V[neg & zero], "s", mfc="none", color="k", ms=5, label="free < 0, forced fit at K = 0")
    if loc.any():
        for a, q in ((ax[1], K), (ax[2], Kp)):
            a.plot(q[loc], V[loc], "x", color="m", ms=9, mew=2, label="free fit re-converged to the $K\geq0$ solution")
    ax[3].plot(100 * (Rp[neg] - 1), V[neg], "s", color="k", ms=4, label=r"forcing $K\geq0$ (free $K<0$ only)")
    ax[3].plot(100 * (R0 - 1), V, "o", mfc="none", color="0.5", ms=4, label="K = 0 (no skew), all slices")
    ax[3].set_xscale("symlog", linthresh=1); ax[3].set_xlim(0, max(500, np.nanmax(100 * (R0 - 1)) * 1.5))
    ax[3].set(xlabel=r"$\chi^2$ increase (%)", title=r"cost of forcing $K\geq0$, and of $K=0$")
    kl = np.percentile(np.r_[K, Kp], [3, 97]); pad = 0.15 * (kl[1] - kl[0]) + 5
    for a, t in ((ax[1], "thermal Kerr fit per slice, free (T = %.0f mK)" % (T * 1e3)), (ax[2], r"same, with $K\geq0$ forced")):
        a.set(xlabel=r"$K_{th}$ (Hz)", title=t, xlim=(min(kl[0], 0) - pad, kl[1] + pad))
        a.axvline(0, color="0.6", lw=0.6)
    for i, k in enumerate(ex):
        c = COL[i]
        for a in ax:
            a.axhline(V[k], color=c, lw=0.9, alpha=0.8)
        ax[0].text((x[0] - fref) * 1e3 + 2, V[k] + 0.006, "abcdefgh"[i], color=c, fontsize=11, fontweight="bold")
        ax[1].plot(K[k], V[k], "o", color=c, ms=8, zorder=5)
        ax[2].plot(Kp[k], V[k], "s" if neg[k] else "o", color=c, ms=8, zorder=5)
    for a in ax:
        a.axhline(top, color="0.3", ls="--", lw=0.8)
    ax[0].set_ylim(max(vr[0], Vm[0]) - 0.05, min(vr[1], Vm[-1]) + 0.05)
    for a in ax[1:]:
        a.legend(fontsize=7.5, loc="lower left")
    lo, up = V < top, V > top
    fig.suptitle("%s (T = %.0f mK): thermal Kerr fits, free and forced K $\\geq$ 0. Negative free fits: %d of %d below the top "
                 "(dashed), %d of %d above; a-h: the example slices, fitted separately" % (tag.replace("_", " "), T * 1e3, (neg & lo).sum(), lo.sum(),
                                                                                (neg & up).sum(), up.sum()), fontsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "figs", "thermal_forced_%s%s.png" % (tag.split("_", 1)[1], sfx)), dpi=130); plt.close(fig)

    # example slices: data, free fit, forced K >= 0, K = 0
    fig, ax = plt.subplots(2, 4, figsize=(19, 9.4))
    for a in ax.ravel()[len(ex):]:
        a.set_axis_off()
    for i, (k, a) in enumerate(zip(ex, ax.ravel())):
        c, (tg, xx, yy), r0 = COL[i], jobs[ks[k]], res[k]
        r = fit_thermal_kerr_cached(tg, xx, yy, seeds=SEEDS, **({} if fmin is None else dict(floor_min=fmin)))
        df0, G = r["popt_scaled"][:2]
        dd = (xx * 1e6 - r["pivot"]) / 1e3; zz = yy * 1e15; w = abs(dd - df0) < 10 * G
        a.plot(dd[w] - df0, np.convolve(zz, np.ones(5) / 5, "same")[w], ".", color="0.6", ms=2.5, label="data (5-bin avg.)")
        fg = np.linspace(dd[w][0], dd[w][-1], 800)
        a.plot(fg - df0, _kerr_scaled(fg, *r["popt_scaled"]), "-", color=c, lw=1.8, label=r"free: $K_{th}$ = %+.1f $\pm$ %.1f Hz" % (K[k], dK[k]))
        if r0["pf"] is not None:
            a.plot(fg - df0, _kerr_scaled(fg, *r0["pf"]), "--", color="k", lw=1.2,
                   label=r"forced $K\geq0$: %s, $\chi^2$ +%.0f%%" % ("K = 0" if zero[k] else r"%.1f $\pm$ %.1f Hz" % (Kp[k], dKp[k]), 100 * (Rp[k] - 1)))
        else:
            a.plot([], [], " ", label=r"forced $K\geq0$: same as free")
        if r0["p0"] is not None:
            a.plot(fg - df0, _kerr_scaled(fg, *r0["p0"]), ":", color="0.3", lw=1.1, label=r"$K$ = 0: $\chi^2$ +%.0f%%" % (100 * (R0[k] - 1)))
        a.set_title("%s: V_ch06 = %.3f mV (%+.3f from top), $\\Gamma$ = %.2f kHz" % ("abcdefgh"[i], V[k], V[k] - top, r["Gamma"] / 1e3),
                    color=c, fontsize=10)
        a.set(xlabel="f - f$_0$ (kHz), f$_0$ = zero-amplitude frequency of the free fit")
        a.legend(fontsize=7.5, loc="upper right")
    for a in ax[:, 0]:
        a.set_ylabel("thermal PSD (fW/Hz)")
    fig.suptitle("%s (T = %.0f mK): example slices, up to four below the top of the sensor peak and four above, in order of "
                 "position (offset from the top in each title)" % (tag.replace("_", " "), T * 1e3), fontsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "figs", "thermal_slices_%s%s.png" % (tag.split("_", 1)[1], sfx)), dpi=130); plt.close(fig)

    for lab, m in (("below top", lo), ("above top", up)):
        print("%s: %d slices, %d free < 0 (%d forced to 0); median K free %.0f, forced %.0f Hz; chi2 cost of forcing (free<0): "
              "median %.0f%%, range %.0f-%.0f%%" % (lab, m.sum(), (neg & m).sum(), (neg & m & zero).sum(), np.median(K[m]), np.median(Kp[m]),
              100 * np.median(Rp[neg & m] - 1) if (neg & m).any() else 0, 100 * np.min(Rp[neg & m] - 1) if (neg & m).any() else 0,
              100 * np.max(Rp[neg & m] - 1) if (neg & m).any() else 0))
    print("examples:", " ".join("%s %.3f K %.0f/%.0f" % ("abcdefgh"[i], V[k], K[k], Kp[k]) for i, k in enumerate(ex)))


if __name__ == "__main__":
    if len(sys.argv) > 1:                                     # e.g. softening_v39_16 0.2 [vmin vmax]
        for tg in sys.argv[1].split(","):
            run(tg, float(sys.argv[2]), tuple(map(float, sys.argv[3:5])) if len(sys.argv) > 4 else (-np.inf, np.inf))
    else:
        run("softening_v8_1490", 0.1365, (871.2, 872.4))      # outside this range there is barely a thermal line
