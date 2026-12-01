# -*- coding: utf-8 -*-
"""Signal (v3 380-385) vs background (v3 388-391 at 130 MHz; v7 45-94) traces.  (1) Quadrature ACF of the stored traces
(acf_energy_raw.npz) with the usual exp fit.  (2) Upper bound on a folded Lorentzian (Gamma fixed) in the true-sample
spectrum ratio signal/background (acf_knot_psd.npz), scanned over its folded position.  Writes acf_bg_compare.png."""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from acf_knot_psd import FK, NS

R = np.load("acf_energy_raw.npz"); K = np.load("acf_knot_psd.npz")
DT, lag = 9.1022e-6, np.arange(1500) * 9.1022e-6
G = {"v3 380-385 autocorr (138 MHz)": ("CD12_B5_F4v3.db", range(380, 386)),
     "v3 388, 389, 391 background (130 MHz)": ("CD12_B5_F4v3.db", (388, 389, 391)),
     "v7 45-94 'background'": ("CD12_B5_F4v7.db", range(45, 95))}
def m_exp(t, a, s, c): return a * np.exp(-t / abs(s)) + c
fig, ax = plt.subplots(1, 2, figsize=(12, 4.2))
for i, (lab, (db, runs)) in enumerate(G.items()):
    c = np.mean([np.abs(R["%s_%d_C" % (db, r)]) / np.abs(R["%s_%d_C" % (db, r)][0]) for r in runs if "%s_%d_C" % (db, r) in R], 0)
    m = lag <= 12e-3
    p, _ = curve_fit(m_exp, lag[m], c[m], p0=(1, 4e-4, 0))
    print("%-40s quadrature ACF exp fit: tau %.4f ms  Gamma %.0f Hz" % (lab, abs(p[1]) * 1e3, 1 / (2 * np.pi * abs(p[1]))))
    z = lag <= 3e-3
    ax[0].plot(lag[z] * 1e3, c[z], "-", color="C%d" % i, lw=2 if i == 0 else 1.2, alpha=0.6 if i == 0 else 1,
               label=r"%s: $\tau$=%.3f ms, $\Gamma$=%.0f Hz" % (lab, abs(p[1]) * 1e3, 1 / (2 * np.pi * abs(p[1]))))
ax[0].set_xlabel("lag (ms)"); ax[0].set_ylabel(r"$|g_1(\tau)|$, stored trace"); ax[0].legend(fontsize=7)
ax[0].set_title("quadrature ACF as stored: signal and background", fontsize=9)

f = (np.arange(NS) - NS // 2) * FK / NS
P = {k: np.array([K["CD12_B5_F4v3.db_%d_P" % r] for r in rr]) for k, rr in (("s", range(380, 386)), ("b", (388, 389, 391)))}
Rt = P["s"].mean(0) / P["b"].mean(0)
sR = Rt * np.hypot(P["s"].std(0) / np.sqrt(len(P["s"])) / P["s"].mean(0), P["b"].std(0) / np.sqrt(len(P["b"])) / P["b"].mean(0))
w = 1 / sR ** 2
ax[1].errorbar(f, Rt, sR, fmt=".", ms=3, elinewidth=0.5, color="0.5", label="v3 signal / v3 background")
for Gm, col in ((427.0, "C3"), (150.0, "C1")):
    best = []
    for f0 in np.arange(-FK / 2, FK / 2, 10):
        L = sum(1 / (1 + ((f - f0 - m * FK) / Gm) ** 2) for m in range(-4, 5))
        A_ = np.vstack([L, np.ones_like(f)]).T
        cov = np.linalg.inv(A_.T @ (A_ * w[:, None])); a, b = cov @ (A_.T @ (w * Rt))
        best.append((a + 2 * np.sqrt(cov[0, 0]), a, np.sqrt(cov[0, 0]), f0, b))
    ub = max(best)
    beta = ub[0] * np.pi * Gm / FK / (1 + ub[0] * np.pi * Gm / FK)
    print("Gamma %.0f Hz: worst-case 2-sigma bound on peak/floor %.3f (at f0 %+.0f Hz)  ->  mode share beta < %.3f" % (Gm, ub[0], ub[3], beta))
    L = sum(1 / (1 + ((f - ub[3] - m * FK) / Gm) ** 2) for m in range(-4, 5))
    ax[1].plot(f, ub[4] + ub[0] * L, "-", color=col, lw=1.2, label=r"largest allowed line, $\Gamma$=%.0f Hz (2$\sigma$): $\beta<$%.3f" % (Gm, beta))
ax[1].set_xlabel(r"$f-f_\mathrm{demod}$ (mod 1716.6 Hz)"); ax[1].legend(fontsize=7)
ax[1].set_title("true-sample spectrum ratio, signal / background", fontsize=9)
for a in ax:
    a.grid(alpha=0.3)
fig.tight_layout(); fig.savefig("acf_bg_compare.png", dpi=140)
