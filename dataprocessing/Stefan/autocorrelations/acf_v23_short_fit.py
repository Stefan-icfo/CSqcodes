# -*- coding: utf-8 -*-
"""Fit of the v23 band-limited energy ACF (acf_v23_short.png data).  Thermal (Gaussian) field: g_E = 1 + c + A|g1|^2,
g1 = FT of [line + white floor] x Gaussian band filter (-0.9 kHz, sigma 3 kHz, as in acf_v23.py).  Line area / floor and f0
fixed from the spectrum fit (acf_v23.json); Gamma, A, c free.  Dashed: band filter alone (no line).  Writes acf_v23_short_fit.png."""
import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

C, J = np.load("acf_v23.npz"), json.load(open("acf_v23.json"))
STEPS = [(1, range(55, 60)), (3, range(87, 92)), (5, range(116, 121)), (7, range(151, 156))]
FC, SG = -900.0, 3000.0
lag = np.arange(1500) * float(C["55_dt"]); z = lag <= 1e-3; t = lag[z]
f = np.arange(-40e3, 40e3, 5.0); H = np.exp(-((f - FC) / SG) ** 2); E = np.exp(2j * np.pi * np.outer(t, f))
g1sq = lambda S: np.abs(E @ S / S.sum()) ** 2
fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
for i, (s, runs) in enumerate(STEPS):
    j = J[str(s)]; wL = j["peak_over_floor"] * np.pi * j["Gamma_spec_Hz"]
    S = lambda G: (wL * (G / np.pi) / ((f - j["f0_Hz"]) ** 2 + G ** 2) + 1) * H
    m = lambda t_, G, A, c: 1 + c + A * g1sq(S(G))
    y = np.mean([C["%d_FGE" % r] / C["%d_FME2" % r] for r in runs], 0)[z]
    p, cv = curve_fit(m, t, y, p0=(700, 1, 0.03), bounds=([50, 0.5, -0.1], [5e3, 1.5, 0.2]))
    beta = 1 - H.sum() / S(p[0]).sum()
    print("step %d: Gamma %.0f +- %.0f Hz (tau_E = 1/4piGamma = %.3f ms)  line share in band %.2f  A %.3f  plateau %.3f   [Gamma_q %.0f, Gamma_spec %.0f Hz]"
          % (s, p[0], np.sqrt(cv[0, 0]), 1e3 / (4 * np.pi * p[0]), beta, p[1], p[2], j["Gamma_q_Hz"], j["Gamma_spec_Hz"]))
    ax[0].plot(t * 1e3, y, ".", ms=3, color="C%d" % i)
    ax[0].plot(t * 1e3, m(t, *p), "-", color="C%d" % i, lw=1.2,
               label=r"step %d: $\Gamma$=%.0f$\pm$%.0f Hz, line share %.2f" % (s, p[0], np.sqrt(cv[0, 0]), beta))
    ax[1].plot(t * 1e3, y - m(t, *p), "-", color="C%d" % i, lw=1)
ax[0].plot(t * 1e3, 1 + g1sq(H), "k--", lw=1, label="band filter alone (no line)")
ax[0].axhline(1, color="0.5", ls=":", lw=0.8); ax[0].legend(fontsize=7)
ax[0].set_ylabel(r"$\langle E(t)E(t+\tau)\rangle/\langle E\rangle^2$")
ax[0].set_title(r"v23, 175 mK, band-limited ($-0.9\pm3$ kHz): fit $1+c+A|g_1|^2$, line/floor from spectrum", fontsize=8)
ax[1].axhline(0, color="0.5", lw=0.8); ax[1].set_title("data $-$ fit", fontsize=9)
for a in ax:
    a.set_xlabel("lag (ms)"); a.grid(alpha=0.3)
fig.tight_layout(); fig.savefig("acf_v23_short_fit.png", dpi=150)
