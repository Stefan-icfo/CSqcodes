# -*- coding: utf-8 -*-
"""Why the v3 380-385 energy ACF (clock-phase variance divided out) is not exponential.  Demod 4 filter: TC 162 ns,
order 3 (bandwidth ~MHz), irrelevant on ms scales.  Model: true samples z_n every D = 1/1716.6 Hz with field correlation
rho_k, linearly interpolated, variance divided out per phase; Gaussian field -> g_E(tau) = 1 + <|c(t,t+tau)|^2>_t.
Reads acf_energy_ripple.npz.  Writes acf_energy_clean.png, acf_energy_shape.png."""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

C, RUNS, FK, DT = np.load("acf_energy_ripple.npz"), range(380, 386), 109863.28125 / 64, 9.1022e-6
D = 1 / FK
G = {k: np.mean([C["%d_%s" % (r, k)] for r in RUNS], 0) for k in ("NGE", "NME2", "KGE", "KPE", "KME2")}
lag = np.arange(len(G["NGE"])) * DT
g = G["NGE"] / G["NME2"]


def model(rho, tau, nu=64):
    """rho(k) for k = 0..: knot field correlation.  Linear interpolation, phase-normalised, averaged over start phase."""
    r = lambda k: rho(np.abs(k))
    out = np.zeros_like(tau)
    for u in (np.arange(nu) + .5) / nu:
        s = u + tau / D; m = np.floor(s); v = s - m
        w1, w2 = np.array([1 - u, u]), np.array([1 - v, v])
        c = sum(w1[a] * w2[b] * r(m + b - a) for a in (0, 1) for b in (0, 1))
        va = (1 - u) ** 2 + u ** 2 + 2 * u * (1 - u) * r(1)
        vb = (1 - v) ** 2 + v ** 2 + 2 * v * (1 - v) * r(1)
        out += c ** 2 / (va * vb)
    return 1 + out / nu


rk = np.sqrt(np.clip(G["KPE"] / G["KME2"] - 1, 0, None))                 # |rho_k| at the true samples (Gaussian part)
print("true-sample |rho_k|, k=0..4:", np.round(rk[:5], 3))
t = lag[lag <= 3e-3]
M = {"exponential field, tau_q=0.37 ms (Gamma 427 Hz)": lambda k: np.exp(-k * D / 0.373e-3),
     "true-sample correlations as measured": lambda k: np.interp(k, np.arange(len(rk)), rk),
     "uncorrelated true samples": lambda k: (k == 0).astype(float)}
fig, ax = plt.subplots(figsize=(6, 4))
from scipy.optimize import curve_fit
def m_exp(t, a, s, c): return a * np.exp(-t / abs(s)) + c
mf = (lag > 0) & (lag <= 12e-3)
pf, _ = curve_fit(m_exp, lag[mf], g[mf], p0=(1, 3e-4, 1))
ax.plot(lag[lag <= 3e-3] * 1e3, g[lag <= 3e-3], "-", color="C0", lw=1.5, label="data")
ax.plot(t[1:] * 1e3, m_exp(t[1:], *pf), "--", color="C3", lw=1.3,
        label=r"exp fit (0-12 ms): $\tau_E$=%.3f ms, $\Gamma_E=1/4\pi\tau_E$=%.0f Hz" % (abs(pf[1]) * 1e3, 1 / (4 * np.pi * abs(pf[1]))))
ax.axhline(1, color="0.5", ls="--", lw=0.8); ax.legend(fontsize=7)
ax.set_xlabel("lag (ms)"); ax.set_ylabel(r"$\langle E(t)E(t+\tau)\rangle/\langle E\rangle^2$")
ax.set_title("v3 380-385, 34 mK, clock-phase variance divided out", fontsize=9); ax.grid(alpha=0.3)
fig.tight_layout(); fig.savefig("acf_energy_clean.png", dpi=150)

fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
ax[0].plot(t * 1e3, g[:len(t)], "-", color="C0", lw=2.2, alpha=0.5, label="data")
for (lb, f), c in zip(M.items(), ("C3", "k", "C2")):
    gm = model(f, t)
    ax[0].plot(t * 1e3, gm, "--" if c != "k" else ":", color=c, lw=1.3, label=lb)
    ax[1].plot(t * 1e3, g[:len(t)] - gm, "-", color=c, lw=1, label=lb)
    print("%-50s rms(data - model) 0-3 ms: %.4f" % (lb, np.std(g[:len(t)] - gm)))
for a in ax:
    a.set_xlabel("lag (ms)"); a.grid(alpha=0.3)
    for k in range(1, 6):
        a.axvline(k * D * 1e3, color="0.8", lw=0.6)
ax[0].axhline(1, color="0.5", ls="--", lw=0.8); ax[0].legend(fontsize=7)
ax[0].set_title("linear interpolation between true samples (grey lines), Gaussian field", fontsize=9)
ax[0].set_ylabel(r"$g_E(\tau)$"); ax[1].axhline(0, color="0.5", lw=0.8); ax[1].set_title("data $-$ model", fontsize=9)
fig.tight_layout(); fig.savefig("acf_energy_shape.png", dpi=150)

for tq in (0.02, 0.05, 0.08, 0.1, 0.12, 0.15, 0.2, 0.25, 0.3, 0.37):
    gm = model(lambda k, tq=tq: np.exp(-k * D / (tq * 1e-3)), t)
    print("tau_q %.2f ms (Gamma %5.0f Hz, rho_1 %.3f): rms(data - model) %.4f" % (tq, 1 / (2 * np.pi * tq * 1e-3), np.exp(-D / (tq * 1e-3)), np.std(g[:len(t)] - gm)))
