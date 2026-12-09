"""Thermal Kerr fit per slice of the three narrow-line v39 series with two line shapes, all else identical (window, weights,
bounds, seeds and floor as kerr_fit.fit_thermal_kerr): the quasistatic Gieseler/Quidant superposition [G Eq. 4] and the full
Dykman-Krivoglaz spectrum [DK 1984, Eqs. 2.47-2.48], which includes motional narrowing at R = |alpha| < 1.
Both from their time-domain correlators, g(s), s = Gamma t, alpha = eta/2 (eta = beta/Gamma of kerr_fit):
  QS: g = exp(-s) / (1 + 2i alpha s)^2          DK: g = exp(s) / [cosh(as) + b sinh(as)]^2,  a = sqrt(1+4i alpha), b = (1+2i alpha)/a
  F(z) = Re int_0^inf g(s) exp(izs) ds / pi,  z = (f - f0)/Gamma (HWHM);  area 1, Lorentzian at alpha = 0."""
import os, sys, json, pickle, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from scipy.constants import h, k as kB
from kerr_fit import _guesses, _lorentz_scaled

HERE = os.path.dirname(os.path.abspath(__file__))
SER = [("v39_174", -1.615), ("v39_332", -2.055), ("v39_490", -2.49)]
SEEDS = (-5, -2.5, -1.2, -0.5, 0.0, 0.5, 1.2, 2.5, 5)
N, DS = 2 ** 14, 0.02
S = np.arange(N) * DS
W = np.ones(N); W[0] = 0.5                                              # trapezoid at s = 0
ZG = np.fft.fftshift(np.fft.fftfreq(N, DS)) * 2 * np.pi


def F(z, alpha, kind):
    if kind == "QS":
        g = np.exp(-S) / (1 + 2j * alpha * S) ** 2
    else:
        a = np.sqrt(1 + 4j * alpha); b = (1 + 2j * alpha) / a
        g = 4 * np.exp((1 - 2 * a) * S) / ((1 + b) + (1 - b) * np.exp(-2 * a * S)) ** 2
    spec = np.fft.fftshift((N * np.fft.ifft(g * W)).real) * DS / np.pi
    return np.interp(z, ZG, spec)


def model(kind):
    return lambda d, df0, G, eta, A, fl: fl + A * F((d - df0) / G, eta / 2, kind) / G


def fit(x_MHz, y_WHz, kind, n_fwhm=40, peak_weight=3.0, eta_max=15.0):
    """kerr_fit.fit_thermal_kerr with the line shape exchanged"""
    pivot = float(np.median(x_MHz)) * 1e6
    d, y = (x_MHz * 1e6 - pivot) / 1e3, y_WHz * 1e15
    span = d[-1] - d[0]
    df0_g, G_g, A_g, fl_g = _guesses(d, y)
    m1 = np.abs(d - df0_g) < n_fwhm * G_g
    m1 = m1 if m1.sum() >= 20 else np.ones_like(d, bool)
    fp = abs(fl_g) * 5 + 1
    lo, hi = [df0_g - 0.5 * span, G_g * 0.05, 0.0, -fp], [df0_g + 0.5 * span, G_g * 20, np.inf, fp]
    (df0, G0, A0, fl0), _ = curve_fit(_lorentz_scaled, d[m1], y[m1], p0=np.clip([df0_g, G_g, A_g, fl_g], lo, hi), bounds=(lo, hi), maxfev=20000)
    m2 = np.abs(d - df0) < n_fwhm * G0
    m2 = m2 if m2.sum() >= 20 else np.ones_like(d, bool)
    dw, yw = d[m2], y[m2]
    wt = 1.0 + (peak_weight - 1.0) * np.exp(-((dw - df0) / (2.0 * G0)) ** 2)
    fp = abs(fl0) * 3 + 1
    lo = [df0 - 0.3 * span, G0 * 0.25, -eta_max, A0 * 0.1, -fp]; hi = [df0 + 0.3 * span, G0 * 4.0, eta_max, A0 * 10.0, fp]
    f, best = model(kind), None
    for e0 in SEEDS:
        try:
            p, c = curve_fit(f, dw, yw, p0=np.clip([df0, G0, e0, A0, fl0], lo, hi), bounds=(lo, hi), sigma=1 / wt, maxfev=20000)
        except (RuntimeError, ValueError):
            continue
        rss = float(np.sum(((yw - f(dw, *p)) * wt) ** 2))
        if best is None or rss < best[2]:
            best = (p, c, rss)
    p, c, rss = best
    return dict(f0=pivot + p[0] * 1e3, G=p[1] * 1e3, eta=p[2], deta=np.sqrt(c[2, 2]), A=p[3], fl=p[4], rss=rss, pivot=pivot, p=p)


def one(job):
    tag, V, Kcsv, T, x, y = job
    row = dict(V=V, K_csv=Kcsv)
    for m in ("QS", "DK"):
        q = fit(x, y, m); cf = h * q["f0"] / (kB * T)
        row.update({m + "_K": q["eta"] * q["G"] * cf, m + "_dK": q["deta"] * q["G"] * cf, m + "_G": q["G"], m + "_R": abs(q["eta"]) / 2,
                    m + "_rss": q["rss"]})
    print("%s V %.3f  K csv %6.2f  QS %6.2f (G %4.0f R %.2f)  DK %6.2f (G %4.0f R %.2f)  rss DK/QS %.3f" % (
        tag, V, Kcsv, row["QS_K"], row["QS_G"], row["QS_R"], row["DK_K"], row["DK_G"], row["DK_R"], row["DK_rss"] / row["QS_rss"]), flush=True)
    return row


def series(tag, pool):
    z = np.loadtxt(os.path.join(HERE, "rowdata", "softening_%s.csv" % tag), delimiter=",")
    T = float(np.load(os.path.join(HERE, "cache", "softening_%s_map.npz" % tag))["T"])
    jobs = pickle.load(open(os.path.join(HERE, "cache", "softjobs_%s.pkl" % tag), "rb"))
    ok = np.isfinite(z[:, 3]) & (z[:, 4] < 3 * abs(z[:, 3]) + 50) & (z[:, 5] < 1e4)
    J = [(tag, z[k, 0], z[k, 3], T, jobs[k][1], jobs[k][2]) for k in np.flatnonzero(ok) if k in jobs]
    return dict(T=T, rows=pool.map(one, J))


def check():
    z = np.linspace(-20, 40, 60001)
    for al in (0.0, 0.1, 0.25, 0.5, 0.75):
        s = []
        for kind in ("DK", "QS"):
            y = F(z, al, kind); i = np.argmax(y); hm = z[y >= y[i] / 2]
            s.append("%s area %.4f FWHM %.3f peak %.2f" % (kind, np.trapz(y, z), hm[-1] - hm[0], z[i]))
        print("alpha %.2f  " % al + " | ".join(s))
    print("alpha 0: max |F - Lorentzian| = %.1e" % np.max(abs(F(z, 0, "DK") - 1 / np.pi / (1 + z ** 2))))


def plot():
    res = json.load(open(os.path.join(HERE, "rowdata", "dk_compare.json")))
    fig, ax = plt.subplots(1, 3, figsize=(13, 4.9))
    for a, (t, g2) in zip(ax, SER):
        R = res[t]["rows"]; V = np.array([r["V"] for r in R]); med = []
        for m, c, lab in (("QS", "C3", "quasistatic, Gieseler et al. Eq. 4"), ("DK", "C0", "full Dykman-Krivoglaz, Eqs. 2.47-2.48")):
            K, dK = np.array([r[m + "_K"] for r in R]), np.array([r[m + "_dK"] for r in R])
            a.errorbar(K, V, xerr=dK, fmt="o", ms=3.5, color=c, ecolor=c, elinewidth=0.6, alpha=0.9, label=lab)
            med.append(np.median(K))
        a.axvline(0, color="0.6", lw=0.6)
        a.set(xlabel=r"$K_{th}$ (Hz)", title="g2 = %.3f V (runs %s-), %.0f mK\nmedian %.1f / %.1f Hz" % (
            g2, t.split("_")[1], res[t]["T"] * 1e3, *med), xlim=(-6, 32))
    ax[0].set_ylabel("V_ch06 (mV)")
    h_, l_ = ax[0].get_legend_handles_labels()
    fig.legend(h_, l_, loc="upper center", ncol=2, fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.93)); fig.savefig(os.path.join(HERE, "memos", "figs", "figs_short_v23", "dk_compare_v39.png"), dpi=130)
    for t, _ in SER:
        R = res[t]["rows"]; q = lambda k: np.array([r[k] for r in R])
        print("%s n %d  K QS %.2f DK %.2f ratio %.2f | G QS %.0f DK %.0f | R QS %.2f DK %.2f | rss DK/QS %.3f" % (
            t, len(R), np.median(q("QS_K")), np.median(q("DK_K")), np.median(q("DK_K") / q("QS_K")), np.median(q("QS_G")),
            np.median(q("DK_G")), np.median(q("QS_R")), np.median(q("DK_R")), np.median(q("DK_rss") / q("QS_rss"))))


if __name__ == "__main__":
    if "check" in sys.argv:
        check(); sys.exit()
    if "plot" not in sys.argv:
        import multiprocessing
        with multiprocessing.Pool(8) as pool:
            res = {t: series(t, pool) for t, _ in SER}
        json.dump(res, open(os.path.join(HERE, "rowdata", "dk_compare.json"), "w"), indent=1, default=float)
    plot()
