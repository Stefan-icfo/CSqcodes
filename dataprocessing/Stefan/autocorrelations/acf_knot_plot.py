# -*- coding: utf-8 -*-
"""Plots acf_knot_psd.npz: true-sample spectra per set, signal / background ratio with a folded-Lorentzian fit, and the
true-sample field ACF.  Writes acf_knot_psd.png."""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from acf_knot_psd import SETS, FK, NS, NC, CACHE

Z = np.load(CACHE)
f = (np.arange(NS) - NS // 2) * FK / NS
def lorf(f, a, f0, g, b): return b + a * sum(1 / (1 + ((f - f0 - m * FK) / g) ** 2) for m in range(-4, 5))
M = {}
for lab, (db, runs) in SETS.items():
    ks = ["%s_%d" % (db, r) for r in runs if "%s_%d_P" % (db, r) in Z]
    if ks:
        M[lab] = dict(P=np.mean([Z[k + "_P"] for k in ks], 0), sP=np.std([Z[k + "_P"] for k in ks], 0) / np.sqrt(len(ks)),
                      C=np.mean([Z[k + "_C"] for k in ks], 0), n=len(ks))
fig, ax = plt.subplots(1, 3, figsize=(16, 4.2))
for i, (lab, m) in enumerate(M.items()):
    ax[0].plot(f, m["P"] * FK, "-", color="C%d" % i, lw=1, label="%s (%d runs)" % (lab, m["n"]))
    ax[2].plot(np.arange(1, NC) / FK * 1e3, np.abs(m["C"][1:]), "o-", color="C%d" % i, ms=3, lw=0.8, label=lab)
    for b in (-np.argmax(m["P"]),):
        pass
    try:
        p, cv = curve_fit(lorf, f, m["P"] * FK, p0=(0.05, f[np.argmax(m["P"])], 300, 1), sigma=m["sP"] * FK + 1e-3, maxfev=20000,
                          bounds=([0, -FK, 10, 0], [10, FK, 5000, 10]))
        e = np.sqrt(np.diag(cv))
        print("%-38s line: f0 %+7.1f Hz  Gamma %6.1f +- %5.1f Hz  peak/floor %.3f  share beta %.3f" % (
            lab, (p[1] + FK / 2) % FK - FK / 2, p[2], e[2], p[0] / p[3], p[0] * np.pi * p[2] / FK / (p[0] * np.pi * p[2] / FK + p[3])))
        M[lab]["fit"] = p
    except Exception as ex:
        print(lab, "fit failed", ex)
sig, bg = "v3 380-385 autocorr 138 MHz", "v3 388-391 backg 130 MHz"
if sig in M and bg in M:
    R = M[sig]["P"] / M[bg]["P"]
    sR = R * np.hypot(M[sig]["sP"] / M[sig]["P"], M[bg]["sP"] / M[bg]["P"])
    ax[1].errorbar(f, R, sR, fmt=".", ms=3, color="C0", elinewidth=0.5, label="v3 signal / v3 background")
    p, cv = curve_fit(lorf, f, R, p0=(0.05, f[np.argmax(R)], 300, 1), sigma=sR, maxfev=20000, bounds=([0, -FK, 10, 0], [10, FK, 5000, 10]))
    e = np.sqrt(np.diag(cv))
    ax[1].plot(f, lorf(f, *p), "C3-", label=r"folded Lorentzian: $\Gamma$=%.0f$\pm$%.0f Hz, f$_0$=%+.0f Hz" % (p[2], e[2], p[1]))
    print("ratio fit: f0 %+.1f Hz  Gamma %.1f +- %.1f Hz  amp %.4f +- %.4f  floor %.4f  chi2/dof %.2f" % (
        p[1], p[2], e[2], p[0], e[0], p[3], np.sum(((R - lorf(f, *p)) / sR) ** 2) / (len(f) - 4)))
ax[0].set_title("true-sample spectra (folded into $\\pm$858 Hz), normalised to variance", fontsize=9)
ax[0].set_ylabel("PSD $\\times f_s$ / variance"); ax[0].legend(fontsize=7)
ax[1].set_title("signal / background", fontsize=9); ax[1].legend(fontsize=7)
ax[2].set_title("true-sample field ACF $|\\rho_k|$", fontsize=9); ax[2].set_xlabel("lag (ms)"); ax[2].legend(fontsize=7)
for a in ax[:2]:
    a.set_xlabel(r"$f-f_\mathrm{demod}$ (mod 1716.6 Hz)")
for a in ax:
    a.grid(alpha=0.3)
fig.tight_layout(); fig.savefig("acf_knot_psd.png", dpi=140)
