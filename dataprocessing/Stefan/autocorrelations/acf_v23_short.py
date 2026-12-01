# -*- coding: utf-8 -*-
"""v23 short-lag energy ACF (true 110 kSa/s samples), band-limited -0.9 +- 3 kHz, data vs Gaussian prediction, from
the acf_v23.npz cache.  Writes acf_v23_short.png."""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

C = np.load("acf_v23.npz")
STEPS = [(1, range(55, 60)), (3, range(87, 92)), (5, range(116, 121)), (7, range(151, 156))]
lag = np.arange(1500) * float(C["55_dt"])
fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
z = lag <= 1e-3
for i, (s, runs) in enumerate(STEPS):
    G = {k: np.mean([C["%d_F%s" % (r, k)] for r in runs], 0) for k in ("GE", "PE", "ME2")}
    ax[0].plot(lag[z] * 1e3, (G["GE"] / G["ME2"])[z], ".", ms=3, color="C%d" % i, label="step %d" % s)
    ax[0].plot(lag[z] * 1e3, (G["PE"] / G["ME2"])[z], ":", color="C%d" % i, lw=1.2)
    ax[1].plot(lag[z][1:] * 1e3, ((G["GE"] - G["PE"]) / G["ME2"])[z][1:], "-", color="C%d" % i, lw=1)
ax[0].plot([], [], "k:", label="Gaussian predictions"); ax[0].axhline(1, color="0.5", ls="--", lw=0.8)
ax[0].set_ylabel(r"$\langle E(t)E(t+\tau)\rangle/\langle E\rangle^2$"); ax[0].legend(fontsize=7)
ax[0].set_title(r"v23, 175 mK, band-limited ($-0.9\pm3$ kHz), every point a true sample", fontsize=9)
ax[1].axhline(0, color="0.5", lw=0.8); ax[1].set_ylabel(r"/ $\langle E\rangle^2$")
ax[1].set_title(r"data $-$ Gaussian prediction", fontsize=9)
for a in ax:
    a.set_xlabel("lag (ms)"); a.grid(alpha=0.3)
fig.tight_layout(); fig.savefig("acf_v23_short.png", dpi=150)
