"""Undriven line shapes, probe below (#1, run 1185) vs probe above (#3, run 117): fit (f-fe)^p exp(-(f-fe)/kappa) (x) Lorentzian
on f - f0 = 0.5..70 kHz (FE_FILTER: ..40; p = 1: thermal self-Kerr line; p = 0: a frequency distribution with a sharp edge). Right: strong sideband of
#1 and #3 at the same drive (2.37 mV, w_j 6.1 kHz), excess/peak vs distance from the sideband. Writes sb1_undriven.png."""
import os, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from scipy.signal import fftconvolve
import sb_dk_fit as SB
DG = 0.02; fg = np.arange(-30, 150, DG); kg = np.arange(-40, 40 + DG / 2, DG)
def model(dd, fe, kap, p, G, A, N0):
    s = np.where(fg > fe, np.clip((fg - fe) / kap, 0, None) ** p * np.exp(-np.clip(fg - fe, 0, None) / kap), 0.0)
    return N0 + A * np.interp(dd, fg, fftconvolve(s, G / np.pi / (kg ** 2 + G ** 2), mode="same") * DG)
def b70(d, y):                                                                       # bin to ~70 Hz (v4 has 3.35 Hz bins, v2 70 Hz)
    n = max(1, int(round(0.07 / np.median(np.diff(d))))); m = len(y) // n * n
    return d[:m].reshape(-1, n).mean(1), np.nanmean(y[:m].reshape(-1, n), 1)
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
for LAB, nm, c in (("1 v2 951", "#1, run 1185 (probe below)", "0.3"), ("3 v4 29", "#3, run 117 (probe above)", "C0")):
    _, db, bg, ids, tid, _, _ = [d for d in SB.KF.DATASETS if d[0] == LAB][0]
    x_th, y_th = SB.KF.cached(os.path.basename(db)[:-3], db, bg, ids, tid)[3:5]
    f0 = SB.rows_csv(LAB)[0]["f0"]; d, y = b70((np.asarray(x_th) - f0) * 1e3, np.asarray(y_th) * 1e15); y = y - np.nanmedian(y[np.abs(d) > 90])
    h = np.nanmax(np.convolve(y, np.ones(7) / 7, "same")[(d > -5) & (d < 10)]); mm = (d > -10) & (d < 60)
    ax[0].plot(d[mm], y[mm] / h, color=c, lw=0.6, label=nm)
    if LAB.startswith("1"):
        m = (d > 0.5) & (d < (SB.SUMW or 70)) & np.isfinite(y); sg = np.abs(y[m]) + 0.3   # filter mode: fit within 40 kHz
        for pfix, cc in ((1.0, "C2"), (None, "C3")):
            f = model if pfix is None else (lambda dd, fe, kap, G, A, N0: model(dd, fe, kap, 1.0, G, A, N0))
            p0, lo, hi = ([1, 10, 0.5, 0.3, 10, 0], [-6, 0.2, 0, 0.03, 0, -5], [10, 200, 3, 1.5, 1e3, 5]) if pfix is None else \
                         ([0, 10, 0.3, 10, 0], [-6, 0.2, 0.03, 0, -5], [10, 200, 1.5, 1e3, 5])
            P, _ = curve_fit(f, d[m], y[m], p0=p0, sigma=sg, bounds=(lo, hi), maxfev=8000)
            ch = np.sum(((y[m] - f(d[m], *P)) / sg) ** 2); kap = P[1]; pp = P[2] if pfix is None else 1.0
            print("%s %s: fe %+.2f kHz, kappa %.1f kHz, p %.2f, G %.2f kHz, chi2 (rel.) %.0f" % (nm, "p free" if pfix is None else "p = 1", P[0], kap, pp, P[-3], ch))
            ax[0].plot(d[mm], f(d[mm], *P) / h, color=cc, lw=1.1, ls="--" if pfix else "-",
                       label="fit p = 1 (thermal Kerr), $\\kappa$ = %.0f kHz" % kap if pfix else "fit p free: p = %.2f, $\\kappa$ = %.0f kHz" % (pp, kap))
    x, spec, drives, fF, gt, excl = SB.load(LAB); df = (x - fF) * 1e3
    k = int(np.argmin(np.abs(drives - 2374))); ys = spec[k] * 1e15
    for a_, b_ in excl:
        ys = np.where((df > a_ - 0.3) & (df < b_ + 0.3), np.nan, ys)
    df, ys = b70(df, ys); ys = ys - np.nanmedian(ys[np.abs(df + (fF - f0) * 1e3) > 90])
    w = df[np.argmax(np.where(np.abs(df - 6.1) < 1.2, ys, -np.inf))]; xo = df - w
    mm = (xo > -6) & (xo < 25)
    ax[1].plot(xo[mm], ys[mm] / np.interp(w, df, ys), color=c, lw=0.6, label="%s, %.2f mV" % (nm.split(",")[0], drives[k] / 1e3))
ax[0].set(yscale="log", ylim=(3e-3, 2), xlabel=r"$f-f_0$ (kHz)", ylabel="undriven PSD / peak", title="undriven lines, 34 mK")
ax[1].set(yscale="log", ylim=(3e-3, 1.5), xlabel="outward from the strong sideband (kHz)", ylabel="driven PSD / sideband peak",
          title=r"driven, $\omega_j\approx6.1$ kHz, 34 mK")
for a in ax:
    a.legend(fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(SB.HERE, "sb1_undriven.png"), dpi=120); plt.close(fig)
for LAB in SB.LABELS:                                                                 # all references (#4, #5: own rows <= 30 uV)
    _, db, bg, ids, tid, _, _ = [d for d in SB.KF.DATASETS if d[0] == LAB][0]
    x_th, y_th = SB.KF.cached(os.path.basename(db)[:-3], db, bg, ids, tid)[3:5]
    f0 = SB.rows_csv(LAB)[0]["f0"]; d, y = b70((np.asarray(x_th) - f0) * 1e3, np.asarray(y_th) * 1e15); y = y - np.nanmedian(y[np.abs(d) > 0.8 * np.nanmax(np.abs(d))])
    pk = d[np.nanargmax(np.where((d > -10) & (d < 10), y, -np.inf))]; h = np.nanmax(y[(d > -10) & (d < 10)])
    lv = lambda a_: np.nanmean(y[np.abs(d - pk - a_) < 0.5]) / h
    s = "%-12s level/peak at +5, +10, +20 kHz from the peak: %.2f %.2f %.2f" % (LAB, lv(5), lv(10), lv(20))
    if LAB.split()[0] in ("3", "4", "5", "6"):
        m = ((d > pk - 6) if LAB.startswith("3") else (d > 0.5)) & (d < 70) & np.isfinite(y)   # #3: no pedestal below f0, fit its rise too
        P, _ = curve_fit(model, d[m], y[m], p0=[1, 10, 0.5, 0.3, h, 0], sigma=np.abs(y[m]) + 0.03 * h,
                         bounds=([-6, 0.2, 0, 0.03, 0, -5 * h], [10, 200, 3, 1.5, 1e3 * h, 5 * h]), maxfev=8000)
        s += " | p free: p %.2f, kappa %.1f kHz, fe %+.2f kHz" % (P[2], P[1], P[0])
    print(s)
# how much unjittered ("quiet") part can #1's undriven line hide? edge-exponential (p = 0) + a Lorentzian of fixed area at the edge
_, db, bg, ids, tid, _, _ = [d for d in SB.KF.DATASETS if d[0] == "1 v2 951"][0]
x_th, y_th = SB.KF.cached(os.path.basename(db)[:-3], db, bg, ids, tid)[3:5]
f0 = SB.rows_csv("1 v2 951")[0]["f0"]; d = (np.asarray(x_th) - f0) * 1e3; y = np.asarray(y_th) * 1e15; y = y - np.nanmedian(y[np.abs(d) > 90])
Wt = np.sum(y[np.abs(d) < (SB.SUMW or 80)]) * np.median(np.diff(d)) * 1e3; m = (d > -3) & (d < (SB.SUMW or 70)) & np.isfinite(y); sg = np.abs(y[m]) + 0.3   # Wt, fit: 40 kHz in filter mode
for Gc in (0.35, 1.0, 2.5):
    res = []
    for fr in (0, 0.02, 0.05, 0.1, 0.16, 0.25):
        f = lambda dd, fe, kap, G, A, N0, c: N0 + model(dd, fe, kap, 0.0, G, A, 0) + fr * Wt * Gc / np.pi / ((dd - c) ** 2 + Gc * Gc) / 1e3
        P, _ = curve_fit(f, d[m], y[m], p0=[2, 17, 0.6, 9, 0, 2.5], sigma=sg, bounds=([-3, 2, 0.03, 0, -5, 0.5], [6, 100, 3, 100, 5, 5]), maxfev=8000)
        res.append((fr, np.sum(((y[m] - f(d[m], *P)) / sg) ** 2)))
    c0 = min(r_[1] for r_ in res) / (m.sum() - 6)
    print("#1 undriven + quiet part of HWHM %.2f kHz, fraction: dchi2 (errors scaled to chi2/dof = 1) " % Gc + "  ".join("%.2f: %+.0f" % (fr, (ch - res[0][1]) / c0) for fr, ch in res))
