# -*- coding: utf-8 -*-
"""Figure: the autocorr traces are linear interpolations of the 1716.6 Sa/s demod-4 stream.

(a) raw x(t) of one burst over a few knot intervals: straight segments with kinks every 64
    samples (1/1716.6 s).
(b) Re C_z of three runs against the cubic B-spline B3(tau/T), T = 1/1716.6 s -- the ACF of
    white noise linearly interpolated between knots.  No free parameter.
(c) the residual, in percent.
"""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import acf_core as A
import acf_filter as F

RUNS = [("CD12_B5_F4v3.db", 380, "v3 380 signal"), ("CD12_B5_F4v3.db", 383, "v3 383 signal"),
        ("CD12_B5_F4v7.db", 45, "v7 45 backg.")]


def b3(u):
    u = np.abs(u)
    return np.where(u < 1, 2 / 3 - u ** 2 + u ** 3 / 2, np.where(u < 2, (2 - u) ** 3 / 6, 0.0))


fig, ax = plt.subplots(1, 3, figsize=(16, 4.4), gridspec_kw=dict(width_ratios=[1.25, 1, 1]))
for j, (db, run, lab) in enumerate(RUNS):
    d = A.load_fast(db, run, maxsamp=1200000)
    rate = F.demod_settings(A.DB_DIR, db, run, ch=4)["rate"]
    T = 1 / rate
    k = int(round(T / d["dt"]))
    if j == 2:
        i0, i1 = d["bursts"][0]
        x = d["x"][i0:i0 + 3 * k + 20] * 1e6
        t = np.arange(len(x)) * d["dt"] * 1e3
        d2 = np.abs(np.diff(x, 2))
        kinks = np.flatnonzero(d2 > 1e-2 * d2.max()) + 1
        ax[0].plot(t, x, ".-", ms=3.5, lw=0.8, color="C0", label="stored samples (dt = %.1f $\\mu$s)"
                   % (d["dt"] * 1e6))
        for n, kk in enumerate(kinks[::2]):
            ax[0].axvline(t[kk], color="C3", ls=":", lw=1.1,
                          label="kink every %d samples = 1/%.1f s" % (k, rate) if n == 0 else None)
        ax[0].set_xlabel("time (ms)", fontsize=10); ax[0].set_ylabel(r"$x$ ($\mu$V)", fontsize=10)
        ax[0].set_title("(a) %s: raw x(t) is piecewise linear" % lab, fontsize=10)
        ax[0].legend(fontsize=8); ax[0].grid(alpha=0.3)
    C = A.acf_stack(d["x"] + 1j * d["y"], d["bursts"], 3000).mean(0).real
    lag = np.arange(3000) * d["dt"]
    g = C / C[1] * b3(lag[1] / T) / b3(0)
    pred = b3(lag / T) / b3(0)
    m = lag <= 1.5e-3
    ax[1].plot(lag[m] * 1e3, g[m], ".", ms=2.5, color="C%d" % (j + 1), label=lab)
    ax[2].plot(lag[m] * 1e3, 100 * (g[m] - pred[m]), "-", lw=1.1, color="C%d" % (j + 1), label=lab)
    print("%-14s k=%d  max |data - B3| = %.4f" % (lab, k, np.max(np.abs(g[m] - pred[m]))))
tt = np.linspace(0, 1.5e-3, 400)
ax[1].plot(tt * 1e3, b3(tt / T) / b3(0), "-", color="k", lw=1.6,
           label=r"cubic B-spline $B_3(\tau/T)$, $T=1/1716.6$ s" "\n(no free parameter)")
ax[1].axvline(2 * T * 1e3, color="0.5", ls=":", lw=1)
ax[1].set_xlabel("lag (ms)", fontsize=10); ax[1].set_ylabel(r"Re $C_z$ (normalised)", fontsize=10)
ax[1].set_title("(b) measured ACF = interpolation kernel", fontsize=10)
ax[1].legend(fontsize=7.5); ax[1].grid(alpha=0.3)
ax[2].axhline(0, color="0.5", lw=1)
ax[2].set_ylim(-1.5, 1.5)
ax[2].set_xlabel("lag (ms)", fontsize=10); ax[2].set_ylabel("data $-$ B-spline (%)", fontsize=10)
ax[2].set_title("(c) residual", fontsize=10)
ax[2].legend(fontsize=7.5); ax[2].grid(alpha=0.3)
fig.tight_layout(); fig.savefig("acf_interp_fig.png", dpi=150)
print("wrote acf_interp_fig.png")
