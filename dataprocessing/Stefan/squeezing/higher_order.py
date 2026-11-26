"""Higher-order thermal term: shell centres f(eps) = f0 + eta1*Gamma*eps + eta2*Gamma*eps^2,
the lineshape analogue of the quartic backbone term of [Hu, Eq. 11].  Fits every undriven spectrum
with the 1- and 2-parameter forms, compares by AIC, and plots both against the data together with
f(eps) itself.  Reproduces the table restored to the memo."""
import os, sys, csv, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import kerr_fit as K

EPS, W = K._EPS_GRID, K._W_EPS
# Gamma as used everywhere else in the memo: from the satellites (results table), not the free
# thermal fit.  Both the 1- and 2-parameter fits below are pinned to it.
GSAT = {"1": 0.470, "3": 0.377, "4": 0.400, "5": 0.450, "6": 0.450,
        "7": 0.135, "9": 2.699, "10": 0.775}


def shape2(df, df0, G, e1, e2, A, fl):
    c = df0 + G * (e1 * EPS + e2 * EPS ** 2)
    d = df[:, None] - c[None, :]
    lor = (G / np.pi) / (d * d + G * G)
    return fl + A * np.trapz(W[None, :] * lor, EPS, axis=1)


def shape1(df, df0, G, e1, A, fl):
    return shape2(df, df0, G, e1, 0.0, A, fl)


def aic(resid, k):
    n = resid.size
    rss = float(np.sum(resid ** 2))
    return n * np.log(rss / n) + 2 * k, rss


def run(lab, plot=True):
    d = [x for x in K.DATASETS if x[0].startswith(lab + " ")][0]
    _, db, bg, ids, th_id, grp, opts = d
    x, spec, drives, x_th, y_th, ts = K.cached(os.path.basename(db)[:-3], db, bg, list(ids), th_id)
    Gfix = GSAT[lab]
    th = K.fit_thermal_kerr_cached(d[0], x_th, y_th, G_fix_kHz=Gfix)   # 1p, Gamma as in the memo
    xb, yb = K.th_bin(d[0], x_th, y_th)                                # the spectrum that fit was made on
    piv = th["pivot"]
    df = (xb * 1e6 - piv) / 1e3
    y = yb * 1e15
    df0, G, e1, A, fl = th["popt_scaled"]
    m = np.abs(df - df0) < 40 * G
    if m.sum() < 200:
        m = np.ones_like(df, bool)
    xx, yy = df[m], y[m]

    r1 = yy - shape1(xx, df0, G, e1, A, fl)
    a1, rss1 = aic(r1, 5)

    best = None
    for s2 in (-1.0, -0.3, -0.1, -0.03, 0.03, 0.1, 0.3, 1.0):
        try:
            p, _ = curve_fit(shape2, xx, yy, p0=[df0, Gfix, e1, s2 * abs(e1), A, fl],
                             bounds=([df0 - 0.3 * abs(df0) - 5 * G, Gfix * 0.999, -50, -50,
                                      0.1 * A, -abs(fl) * 5 - 1],
                                     [df0 + 0.3 * abs(df0) + 5 * G, Gfix * 1.001, 50, 50,
                                      10 * A, abs(fl) * 5 + 1]),
                             maxfev=40000)
        except Exception:
            continue
        rr = yy - shape2(xx, *p)
        a2, rss2 = aic(rr, 6)
        if best is None or a2 < best[0]:
            best = (a2, p, rss2)
    if best is None:
        print("%-13s 2p fit failed" % d[0]); return None
    a2, p2, rss2 = best
    T_lo, T_hi = K.temp_range_K(ts)
    Tm = 0.5 * (T_lo + T_hi)
    f0_hz = piv + p2[0] * 1e3
    kth1 = (e1 * G * 1e3) * K.h * th["f0"] / (K.kB * Tm)
    kth2 = (p2[2] * p2[1] * 1e3) * K.h * f0_hz / (K.kB * Tm)
    print("%-13s  K_th(1p)=%9.4g  K_th(2p lead)=%9.4g  eta1=%7.3f eta2=%7.3f  dAIC=%9.4g"
          % (d[0], kth1, kth2, p2[2], p2[3], a1 - a2))

    if plot:
        fig, ax = plt.subplots(1, 2, figsize=(11, 4))
        ax[0].plot(xx - df0, yy, ".", ms=1.5, color="0.6", label="data")
        ax[0].plot(xx - df0, shape1(xx, df0, G, e1, A, fl), "-", lw=1.3, label="thermal fit, 1 param.")
        ax[0].plot(xx - df0, shape2(xx, *p2), "-", lw=1.3, label=r"thermal fit, 2 param. ($\Delta$AIC=%.3g)" % (a1 - a2))
        ax[0].set_xlabel("f - f0 (kHz)"); ax[0].set_ylabel("PSD (fW/Hz)")
        ax[0].legend(fontsize=8); ax[0].set_title("%s  undriven thermal spectrum, higher-order thermal fit" % d[0], fontsize=10)
        e = np.linspace(0, 8, 200)
        ax[1].plot(e, e1 * G * e, lw=1.3, label=r"1p: $\eta_1\Gamma\varepsilon$")
        ax[1].plot(e, p2[2] * p2[1] * e + p2[3] * p2[1] * e ** 2, lw=1.3,
                   label=r"2p: $\eta_1\Gamma\varepsilon+\eta_2\Gamma\varepsilon^2$")
        ax[1].axhline(0, color="k", lw=0.5)
        ax[1].set_xlabel(r"$\varepsilon = E/k_BT$"); ax[1].set_ylabel(r"$f(\varepsilon)-f_0$ (kHz)")
        ax[1].legend(fontsize=8)
        ax[1].set_title(r"$\eta_1$=%.3f, $\eta_2$=%.3f" % (p2[2], p2[3]), fontsize=10)
        plt.tight_layout()
        pth = os.path.join(K.FIGS, "higher_%s.png" % d[0].replace(" ", "_"))
        plt.savefig(pth, dpi=130); plt.close(fig)
    return dict(ds=lab, kth1=kth1, kth2=kth2, e1=p2[2], e2=p2[3], dAIC=a1 - a2)


if __name__ == "__main__":
    rows = [r for r in (run(l) for l in (sys.argv[1:] or ["1", "3", "4", "5", "6", "7", "9", "10"])) if r]
    if rows:
        with open(os.path.join(K.HERE, "higher_order.csv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader()
            for r in rows:
                w.writerow(r)
        print("\nwrote higher_order.csv")
