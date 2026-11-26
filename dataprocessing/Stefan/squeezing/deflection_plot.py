"""Illustration of the static-deflection model (memo sec. kf0): K against f0/f00, with the v8/v9 data normalised by the
fitted K_g0, and the deflection, f0 shift and K against gate voltage for a plane gate (d 1.5 nm, L 0.8 um, f00 130.9 MHz)."""
import os, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import brentq
import nonlin_origin as N

HERE = os.path.dirname(os.path.abspath(__file__))
F00, KS, KF = 130.93, 152.16, 66.65                            # k_vs_f0.py fit
r = np.linspace(1, 1.25, 500); q = r ** -2
fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))
a = ax[0]
a.plot(r, q * (10 * q - 7) / 3, "-", color="C3", lw=2, label=r"$K/K_{g0}=q(10q-7)/3$")
a.plot(r, (10 * q - 7) / 3, "--", color="C1", lw=1.5, label=r"$K/K_{\rm geom}(f_0)=(10q-7)/3$")
a.plot(r, q, ":", color="0.4", label=r"tension only: $K/K_{g0}=q$")
for x, s in ((1.085, "half"), (np.sqrt(10 / 7), "zero, 1.195")):
    a.axvline(x, color="0.6", lw=0.7, ls=":"); a.text(x + 0.002, 0.9, s, fontsize=8, color="0.3")
a.axhline(0, color="k", lw=0.6)
for f, K, m, Kg in ((141.801, 73.4, "o", KS), (141.837, 79.1, "o", KS), (151.197, 14.2, "o", KS), (138.818, 57.1, "s", KF), (141.801, 19.4, "s", KF),
                    (151.197, 7.59, "s", KF), (155.196, 1.85, "s", KF), (155.199, 1.57, "s", KF), (155.213, 2.35, "s", KF)):
    a.plot(f / F00, K / Kg, m, color="C3", mfc="none", ms=7)
a.plot([], [], "o", color="C3", mfc="none", label="v8/v9 satellites"); a.plot([], [], "s", color="C3", mfc="none", label="v8/v9 foldover")
a.set(xlabel=r"$f_0/f_{00}$", ylabel="K (normalised)", ylim=(-0.6, 1.05), title="(a) Kerr against $f_0/f_{00}$")
a.legend(fontsize=7.5, loc="lower left")
p = N.dev(1.5e-9, F00 * 1e6); k1, k3 = p["k1"], p["k3"]
V = np.linspace(0, 3, 300); tw = ax[1].twinx()
for h, c in ((100e-9, "C0"), (200e-9, "C2"), (300e-9, "C4")):
    F = 0.5 * N.cder(h, p["d"], 1) * 2 * N.L / np.pi
    X = np.array([brentq(lambda x: k1 * x + k3 * x ** 3 - F * v ** 2, 0, 1e-6) if v > 0 else 0 for v in V])
    rr = np.sqrt(1 + 3 * k3 * X ** 2 / k1); qq = rr ** -2
    ax[1].plot(V, X * 1e9, color=c, label="h = %.0f nm" % (h * 1e9))
    ax[2].plot(V, qq * (10 * qq - 7) / 3, color=c, label="h = %.0f nm" % (h * 1e9))
    tw.plot(V, rr, ":", color=c)
ax[1].axhline(np.sqrt(k1 / (7 * k3)) * 1e9, color="0.5", lw=0.8, ls="--"); ax[1].text(0.05, np.sqrt(k1 / (7 * k3)) * 1e9 + 0.1, "K = 0", fontsize=8)
ax[1].set(xlabel="gate voltage relative to the tube (V)", ylabel="static deflection $x_s$ (nm)",
          title="(b) deflection (solid) and $f_0/f_{00}$ (dotted)")
tw.set_ylabel(r"$f_0/f_{00}$"); tw.axhline(np.sqrt(10 / 7), color="0.5", lw=0.6, ls=":")
ax[2].axhline(0, color="k", lw=0.6)
ax[2].set(xlabel="gate voltage relative to the tube (V)", ylabel=r"$K/K_{g0}$", ylim=(-1, 1.05),
          title="(c) Kerr against gate voltage")
for a in ax[1:]:
    a.legend(fontsize=8)
fig.suptitle("Static-deflection model: d = 1.5 nm, L = 0.8 um, f00 = 130.9 MHz", fontsize=11)
fig.tight_layout(); fig.savefig(os.path.join(HERE, "figs", "deflection_model.png"), dpi=130)
