# -*- coding: utf-8 -*-
"""Are the satellites Lorentzian, as [H, Eq. 11] requires?

Each valid row's satellites are cut out, background-subtracted, aligned on their own fitted centre
and stacked, giving one high-SNR composite lineshape per dataset.  That composite is fitted with a
Lorentzian and with a Gaussian and the two compared by AIC; the fitted half-width is also checked
against the bare Gamma, which [H, Eq. 11] says it should equal.  Diagnostic only -- not in the memo."""
import os, csv, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import kerr_fit as K

ROW = os.path.join(K.HERE, "rowdata")
SETS = [("1 v2 951", "rows_1_v2_951.csv"), ("3 v4 29", "rows_3_v4_29.csv"),
        ("4 v4 152", "rows_4_v4_152.csv"), ("5 v5 4", "rows_5_v5_4.csv"),
        ("6 v5 66", "rows_6_v5_66.csv"), ("7 v8 1074", "rows_7_v8_1074.csv"),
        ("9 v8 1708", "rows_9_v8_1708.csv"), ("10 v11 2948", "rows_10_v11_2948.csv")]


def lor(x, A, x0, g, c, c1):
    return c + c1 * x + A * g * g / ((x - x0) ** 2 + g * g)


def gau(x, A, x0, s, c, c1):
    return c + c1 * x + A * np.exp(-0.5 * ((x - x0) / s) ** 2)


def gen(x, A, x0, g, b, c, c1):
    """generalised: b = 1 is Lorentzian, larger b falls off faster"""
    return c + c1 * x + A / (1.0 + ((x - x0) / g) ** 2) ** b


def half_of(g):
    return float(np.max(np.abs(g)))


def aic(res, k):
    n = res.size
    return n * np.log(np.sum(res ** 2) / n) + 2 * k


def stack(lab, f):
    d = [x for x in K.DATASETS if x[0] == lab][0]
    x, spec, drives, x_th, y_th, ts = K.cached(os.path.basename(d[1])[:-3], d[1], d[2],
                                               list(d[3]), d[4])
    hdr = open(os.path.join(ROW, f)).readline()
    G = float(hdr.split("Gamma=")[1].split()[0])            # bare Gamma, kHz
    rows = [r for r in csv.DictReader(open(os.path.join(ROW, f)).readlines()[1:])
            if r["valid"] == "1"]
    fF, _ = K.find_tone(x, spec)
    df = (x - fF) * 1e3                                     # kHz from the tone
    dbin = df[1] - df[0]
    # everything below uses the tracker's own wsat and peak heights: re-finding the peak in the
    # noisy cut would align on a noise spike and manufacture a sharp composite
    use = [r for r in rows if float(r["wsat_kHz"]) > 4 * float(r["Gsat_kHz"])]
    if not use:
        return np.array([0.0]), np.array([0.0]), 0, G
    # window adapts to the dataset: 6 Gamma, but never more than a third of the way to the tone
    half = max(min(6 * G, 0.35 * np.median([float(r["wsat_kHz"]) for r in use])), 8 * dbin)
    grid = np.arange(-half, half + dbin / 2, dbin)
    # a row whose fitted satellite height collapsed to ~0 would dominate the normalised stack
    hs = [float(r[k]) for r in use for k in ("I_plus_fW", "I_minus_fW")
          if np.isfinite(float(r[k])) and float(r[k]) > 0]
    hmin = 0.05 * np.median(hs) if hs else 0.0
    acc, n = np.zeros_like(grid), 0
    for r in use:
        w, gs = float(r["wsat_kHz"]), float(r["Gsat_kHz"])
        if w < 2.2 * half:
            continue
        for s, key in ((+1, "I_plus_fW"), (-1, "I_minus_fW")):
            h = float(r[key])
            if not np.isfinite(h) or h <= hmin:
                continue
            m = np.abs(df - s * w) < half
            if m.sum() < 30:
                continue
            j = int(np.argmin(np.abs(drives - float(r["drive_uV"]))))
            xx, yy = df[m] - s * w, spec[j][m] * 1e15
            # no background pre-subtraction: at 6*Gamma a Lorentzian is still 3% of its peak, so
            # flattening the edges would erase exactly the tail under test.  The fits carry their
            # own linear background instead.
            acc += np.interp(grid, xx, yy / h, left=np.nan, right=np.nan)
            n += 1
    return grid, acc / max(n, 1), n, G


print("%-13s %5s %9s %9s %8s %8s %11s %s" %
      ("dataset", "sats", "HWHM Hz", "bare G", "HWHM/G", "dAIC", "exponent b", "verdict"))
res = {}
for lab, f in SETS:
    g, y, n, G = stack(lab, f)
    ok = np.isfinite(y)
    if n < 2 or ok.sum() < 40 or np.nanmax(y) <= 0:
        print("%-13s   too few usable satellites" % lab); continue
    g, y = g[ok], y[ok]
    try:
        pl, _ = curve_fit(lor, g, y, p0=[y.max(), 0.0, G, 0.0, 0.0], maxfev=40000)
        pg, _ = curve_fit(gau, g, y, p0=[y.max(), 0.0, G, 0.0, 0.0], maxfev=40000)
        pb, cb = curve_fit(gen, g, y, p0=[y.max(), 0.0, G, 1.0, 0.0, 0.0],
                           bounds=([0, -half_of(g), 1e-4, 0.2, -np.inf, -np.inf],
                                   [np.inf, half_of(g), np.inf, 6.0, np.inf, np.inf]),
                           maxfev=60000)
        be = float(np.sqrt(np.diag(cb))[3])
    except Exception as e:
        print("%-13s   fit failed: %s" % (lab, e)); continue
    dA = aic(y - gau(g, *pg), 5) - aic(y - lor(g, *pl), 5)   # >0 favours Lorentzian
    v = "Lorentzian" if dA > 10 else ("Gaussian" if dA < -10 else "indistinct")
    res[lab] = dict(g=g, y=y, pl=pl, pg=pg, pb=pb, dA=dA, n=n, G=G)
    print("%-13s %5d %9.0f %9.0f %8.2f %8.4g %5.2f+-%.2f  %s"
          % (lab, n, abs(pl[2]) * 1e3, G * 1e3, abs(pl[2]) / G, dA, pb[3], be, v))

fig, ax = plt.subplots(2, 4, figsize=(19, 8))
for a, (lab, f) in zip(ax.ravel(), SETS):
    if lab not in res:
        a.set_visible(False); continue
    r = res[lab]
    g, y = r["g"], r["y"]
    a.plot(g, y, ".", ms=2.5, color="0.55", label="stacked (%d satellites)" % r["n"])
    fg = np.linspace(g.min(), g.max(), 1500)
    a.plot(fg, lor(fg, *r["pl"]), "-", lw=1.4, color="C0",
           label=r"Lorentzian, HWHM=%.0f Hz" % (abs(r["pl"][2]) * 1e3))
    a.plot(fg, gau(fg, *r["pg"]), "--", lw=1.2, color="C3",
           label=r"Gaussian ($\Delta$AIC=%.0f)" % r["dA"])
    a.plot(fg, gen(fg, *r["pb"]), "-.", lw=1.1, color="C2",
           label=r"free tail, $b$=%.2f" % r["pb"][3])
    a.axvline(-r["G"], color="g", ls=":", lw=1.0)
    a.axvline(r["G"], color="g", ls=":", lw=1.0, label=r"bare $\Gamma$")
    a.set_yscale("log")
    a.set_ylim(max(y.max() * 2e-3, 1e-6), y.max() * 2)
    a.set_xlabel(r"$f-(f_F\pm\omega_j)$ (kHz)"); a.set_ylabel("normalised PSD")
    a.legend(fontsize=6.5); a.set_title(lab, fontsize=10)
fig.suptitle("Are the satellites Lorentzian?  Composite lineshape per dataset, log scale "
             "(tails are the discriminator)", fontsize=11)
fig.tight_layout()
p = os.path.join(K.FIGS, "satellite_lineshape.png")
fig.savefig(p, dpi=130)
print("\nwrote", p)
