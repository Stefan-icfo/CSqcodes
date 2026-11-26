"""Worked examples for the per-position K, at the positions a-d marked on the comparison figure (compare_soft.py):
thermal slice (best Kerr fit, the best fit forced to the other sign, K = 0), driven trace (Kerr/Duffing fit, K = 0, and
the fit forced to K >= 0 where the free one is negative) and the chi^2 profile of the driven fit."""
import os, sys, pickle, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit, least_squares
from scipy.constants import h, k as kB
import driven_map as D, backbone_soft as B, duffing_fit as DF
from kerr_fit import fit_thermal_kerr_cached, _kerr_scaled
from compare_soft import CONF, COL, pick, calib

HERE = os.path.dirname(os.path.abspath(__file__))
SEEDS = (-5, -2.5, -1.2, -0.5, 0.0, 0.5, 1.2, 2.5, 5)


def sign_fit(r, x, y, sign, fmin=None):                      # fmin: lower bound on the floor (fW/Hz)
    """thermal Kerr fit with eta held to one sign (0: eta = 0, the Lorentzian), same window and weights as kerr_fit"""
    df0, G, eta, A, fl = r["popt_scaled"]
    d = (x * 1e6 - r["pivot"]) / 1e3; z = y * 1e15
    m = abs(d - df0) < 40 * G; d, z = d[m], z[m]
    w = 1 + 2 * np.exp(-((d - df0) / (2 * G)) ** 2)
    lo = [df0 - 10 * G, G / 4, -15 if sign < 0 else -1e-9, A / 10, -abs(fl) * 3 - 1 if fmin is None else fmin]
    hi = [df0 + 10 * G, G * 4, 15 if sign > 0 else 1e-9, A * 10, abs(fl) * 3 + 1]
    best = None
    for e0 in ((0.3, 1, 3) if sign > 0 else (-0.3, -1, -3) if sign < 0 else (0,)):
        try:
            p, pc = curve_fit(_kerr_scaled, d, z, p0=np.clip([df0, G, e0, A, fl], lo, hi), bounds=(lo, hi), sigma=1 / w, maxfev=20000)
        except Exception:
            continue
        rss = np.sum(((z - _kerr_scaled(d, *p)) * w) ** 2)
        if best is None or rss < best[1]:
            best = (p, rss, pc)
    return best


def rss_of(r, x, y):
    df0, G = r["popt_scaled"][:2]
    d = (x * 1e6 - r["pivot"]) / 1e3; z = y * 1e15
    m = abs(d - df0) < 40 * G; d, z = d[m], z[m]
    w = 1 + 2 * np.exp(-((d - df0) / (2 * G)) ** 2)
    return np.sum(((z - _kerr_scaled(d, *r["popt_scaled"])) * w) ** 2)


def thermal_fit_panel(ax, job, T, col, title):
    """one thermal slice: data, best Kerr fit, best fit with the other sign, K = 0"""
    tg, xx, yy = job
    r = fit_thermal_kerr_cached(tg, xx, yy, seeds=SEEDS)
    cfac = h * r["f0"] / (kB * T)
    opp, lor, rb = sign_fit(r, xx, yy, -np.sign(r["eta"])), sign_fit(r, xx, yy, 0), rss_of(r, xx, yy)
    df0, G = r["popt_scaled"][:2]
    dd = (xx * 1e6 - r["pivot"]) / 1e3; zz = yy * 1e15; w = abs(dd - df0) < 12 * G
    ax.plot(dd[w] - df0, np.convolve(zz, np.ones(5) / 5, "same")[w], ".", color="0.55", ms=2, label="data (5-bin avg.)")
    fg = np.linspace(dd[w][0], dd[w][-1], 600)
    ax.plot(fg - df0, _kerr_scaled(fg, *r["popt_scaled"]), "-", color=col, lw=1.6, label=r"best: $K_{th}$ = %+.1f Hz" % (r["beta"] * cfac))
    if opp:
        ax.plot(fg - df0, _kerr_scaled(fg, *opp[0]), "--", color="k", lw=1,
                label=r"forced $K%s0$: %+.1f Hz, $\chi^2$ %+.0f%%" % (r"\leq" if r["eta"] > 0 else r"\geq", opp[0][2] * opp[0][1] * 1e3 * cfac, 100 * (opp[1] / rb - 1)))
    if lor:
        ax.plot(fg - df0, _kerr_scaled(fg, *lor[0]), ":", color="0.3", lw=1, label=r"$K$ = 0: $\chi^2$ +%.0f%%" % (100 * (lor[1] / rb - 1)))
    ax.set(xlabel="f - f$_0$ (kHz)", title=title % r["Gamma"])
    ax.title.set_color(col); ax.title.set_fontsize(9.5)
    ax.legend(fontsize=7, loc="upper right")
    return r["beta"] * cfac


def driven_fit_panels(ax, ax2, ff, rr, c2, col, title):
    """one driven trace: data, profiled Kerr (Duffing) fit, K = 0 fit; below it the chi^2 profile in K"""
    p = DF.fit_profiled(ff, rr)
    w = (ff >= p["win"][0]) & (ff <= p["win"][1])
    ax.plot((ff[w] - p["f0"]) / 1e3, rr[w], ".", color="0.55", ms=3, label="data")
    fg = np.linspace(ff[w][0], ff[w][-1], 1500)
    ax.plot((fg - p["f0"]) / 1e3, DF.model([p[n] for n in ("f0", "G", "b", "s", "fl")], fg), "-", color=col, lw=1.6,
            label=r"best: K = %.1f $\pm$ %.1f Hz" % (p["kap"] * c2, p["dkap"] * c2))
    res0 = least_squares(lambda u: DF.model([u[0], u[1], 0, u[2], u[3]], ff[w]) - rr[w], [p["f0"] + p["b"] * p["G"], p["G"], p["s"], p["fl"]],
                         bounds=([ff[w][0], 1, 1e-6, 0], [ff[w][-1], np.inf, np.inf, np.inf]), x_scale="jac")
    ax.plot((fg - p["f0"]) / 1e3, DF.model([res0.x[0], res0.x[1], 0, res0.x[2], res0.x[3]], fg), ":", color="0.3", lw=1,
            label=r"K = 0: $\chi^2$ +%.0f%%" % (100 * (res0.cost / p["cost"] - 1)))
    if p["kap"] < 0:                       # forced hardening
        q = DF.fit_positive(ff, rr, p)
        ax.plot((fg - p["f0"]) / 1e3, DF.model([q["f0"], q["G"], q["kap"] * q["s"] / q["G"], q["s"], q["fl"]], fg), "--", color="k", lw=1,
                label=r"forced $K\geq0$: %.1f Hz, $\chi^2$ %+.0f%%" % (q["kap"] * c2, 100 * (q["ratio"] - 1)))
    ax.axvline(0, color=col, lw=0.6, ls="--")
    ax.set(xlabel="drive f - fitted f$_0$ (kHz)", title=title % (p["G"], p["b"]))
    ax.title.set_color(col); ax.title.set_fontsize(9.5)
    ax.legend(fontsize=7, loc="upper left")
    ax2.plot(p["grid"] * c2, p["dchi"], ".-", color=col, ms=3, lw=0.8, label=r"$\chi^2$ profile")
    kk = np.linspace(p["grid"][0], p["grid"][-1], 200)
    ax2.plot(kk * c2, ((kk - p["kap"]) / p["dkap"]) ** 2, "--", color="0.3", lw=0.9, label=r"parabola: $\pm$%.1f Hz" % (p["dkap"] * c2))
    ax2.axhline(1, color="0.5", ls=":", lw=0.8)
    ax2.set(xlabel="K (Hz)", ylim=(0, 12), title=r"$\chi^2$ profile in K (covariance would give $\pm$%.1f Hz)" % (p["dkap_cov"] * c2))
    ax2.title.set_fontsize(9); ax2.legend(fontsize=7, loc="upper center")
    return p


def fits_page(key):
    """the fits only, for the examples marked on the comparison figure: thermal slice, driven trace, chi^2 profile"""
    c = CONF[key]; tag, T = c["th"]
    th = B.thermal(tag, T)
    jobs = pickle.load(open(os.path.join(HERE, "cache", "softjobs_%s.pkl" % tag.split("_", 1)[1]), "rb"))
    ver, L = D.load(c["drv"][0]); (r0, r1), d = L[c["drv"][1]]
    Vr = d["V"] - D.top(d["V"], np.where(d["snr"] > 8, d["Rpk"], 0))
    c2all = calib(c, th, Vr, d)
    kt, Vt, kd = pick(c, th, Vr, d)
    fig, ax = plt.subplots(3, 4, figsize=(17, 13), gridspec_kw=dict(height_ratios=[1, 1, 0.8]))
    for i, col in enumerate(COL[:len(kd)]):
        thermal_fit_panel(ax[0, i], jobs[kt[i]], T, col, "%s, thermal: $V_{rel}$ = %+.3f mV, " % ("abcd"[i], Vt[i]) + r"$\Gamma$ = %.0f Hz")
        ok = np.isfinite(d["f"][kd[i]])
        driven_fit_panels(ax[1, i], ax[2, i], d["f"][kd[i]][ok], d["r"][kd[i]][ok] * 1e6, c2all[kd[i]], col,
                          "%s, driven: $V_{rel}$ = %+.3f mV, " % ("abcd"[i], Vr[kd[i]]) + r"$\Gamma$ = %.0f Hz, shift = %.1f $\Gamma$")
    ax[0, 0].set_ylabel("thermal PSD (fW/Hz)"); ax[1, 0].set_ylabel("driven |V_r| (uV)"); ax[2, 0].set_ylabel(r"$\Delta\chi^2$")
    fig.suptitle("%s: example fits at the positions a-d marked in the comparison figure (thermal slice, driven trace, "
                 r"$\chi^2$ profile of the driven fit)" % c["title"], fontsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "figs", "examples_fits_%s.png" % key), dpi=130); plt.close(fig)


if __name__ == "__main__":
    for key in (sys.argv[1:] or ["B", "C"]):
        fits_page(key)
        print("wrote examples_fits_%s.png" % key)
