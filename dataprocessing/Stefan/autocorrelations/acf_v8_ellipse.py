# -*- coding: utf-8 -*-
"""Fluctuation ellipses about the driven state, v8 27kk (runs 1858-1861), satellite band |f| = w_j +- 1.2 kHz,
and the Duffing prediction in the same axes (par = coherent response = amplitude, perp = phase).

Prediction: da/dt = [-G + i(D - k|a|^2)] a - i f + noise, linearised about the stable state a0 numerically,
stationary covariance from the Lyapunov equation with isotropic noise, rotated to arg(a0).  k is set so
that the fluctuation frequency is w_j = 29.7 kHz at D = 0 (undriven line at the drive frequency)."""
import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
from scipy.linalg import solve_continuous_lyapunov
from scipy.optimize import brentq
import acf_core as A

DB, RUNS = "CD12_B5_F4v8.db", (1858, 1859, 1860, 1861)
SMOOTH_MS, TRIM, WJ, HB = 20.0, 0.30, 29.70e3, 1.2e3


def segments(d):
    z = d["x"] + 1j * d["y"]
    n = max(1, int(SMOOTH_MS * 1e-3 / d["dt"]))
    a = np.convolve(np.abs(z), np.ones(n) / n, "same")
    hi = a > 0.5 * (np.percentile(a, 5) + np.percentile(a, 95))
    e = np.flatnonzero(np.diff(hi.astype(int)) != 0) + 1
    out = {"driven": [], "undriven": []}
    for s, t in zip(np.r_[0, e], np.r_[e, len(z)]):
        w = int((t - s) * TRIM)
        if t - s >= 5000 and t - s - 2 * w >= 2000:
            out["driven" if hi[(s + t) // 2] else "undriven"].append(z[s + w:t - w])
    return out


def bp(z, dt):
    F, f = np.fft.fft(z), np.fft.fftfreq(len(z), dt)
    F[np.abs(np.abs(f) - WJ) > HB] = 0
    F[np.abs(f + 29.71e3) < 30] = 0
    return np.fft.ifft(F)


def duffing(G, D, wj, kappa=1.0):
    """stationary covariance (par, perp) about the stable state for drive frequency offset D, Kerr kappa>0."""
    # on the stable branch, set the amplitude n = |a0|^2 so that w_j matches: w_j^2 = (kn - D)(3kn - D)
    n = brentq(lambda n: (kappa * n - D) * (3 * kappa * n - D) - wj ** 2, max(D / kappa, 0) + 1e-9, 1e12)
    f_drive = np.sqrt(n * (G ** 2 + (D - kappa * n) ** 2))
    a0 = -1j * f_drive / (G - 1j * (D - kappa * n))
    rhs = lambda a: (-G + 1j * (D - kappa * abs(a) ** 2)) * a - 1j * f_drive
    J = np.zeros((2, 2)); h = 1e-6 * abs(a0)
    for j, d in enumerate((h, 1j * h)):
        r = (rhs(a0 + d) - rhs(a0 - d)) / (2 * h)
        J[:, j] = r.real, r.imag
    S = solve_continuous_lyapunov(J, -np.eye(2) * 2 * G)          # thermal variance = 1 per quadrature
    R = np.array([[np.cos(np.angle(a0)), np.sin(np.angle(a0))], [-np.sin(np.angle(a0)), np.cos(np.angle(a0))]])
    S = R @ S @ R.T
    ev = np.linalg.eigvals(J)
    return S, abs(ev.imag).max(), kappa * n


G = 2 * np.pi * 418.0
Sd0, wcheck, u0 = duffing(G, 0.0, 2 * np.pi * WJ)
print("Duffing at D=0: v_par %.3f v_perp %.3f ratio %.3f (w_j check %.0f Hz, K n_d %.0f Hz)"
      % (Sd0[0, 0], Sd0[1, 1], Sd0[0, 0] / Sd0[1, 1], wcheck / 2 / np.pi, u0 / 2 / np.pi))
scan = []
for Dk in np.linspace(-60, 60, 241):
    try:
        S, _, u = duffing(G, 2 * np.pi * Dk * 1e3, 2 * np.pi * WJ)
        scan.append((Dk, S[0, 0] / S[1, 1], u / 2 / np.pi / 1e3))
    except Exception:
        pass
scan = np.array(scan)

P, Cd, Cu, runs_S = [], [], [], []
for run in RUNS:
    d = A.load_fast(DB, run, maxsamp=2000000)
    s = segments(d)
    un = [bp(z - z.mean(), d["dt"]) for z in s["undriven"]]
    dr = [bp(z - z.mean(), d["dt"]) * np.exp(-1j * np.angle(z.mean())) for z in s["driven"]]
    cu = np.mean([np.cov(u.real, u.imag) for u in un], 0)
    cd = np.mean([np.cov(v.real, v.imag) for v in dr], 0)
    Cd.append(cd); Cu.append(cu)
    P.append(np.concatenate(dr)[::7])
    print("run", run, flush=True)
fl = 0.5 * np.trace(np.mean(Cu, 0))
S_runs = [c - np.eye(2) * 0.5 * np.trace(u) for c, u in zip(Cd, Cu)]
Sm = np.mean(Cd, 0) - np.eye(2) * fl
out = dict(duffing_D0=dict(v_par=Sd0[0, 0], v_perp=Sd0[1, 1], ratio=Sd0[0, 0] / Sd0[1, 1], Kn_Hz=u0 / 2 / np.pi),
           measured_ratio=Sm[0, 0] / Sm[1, 1], runs=[s_[0, 0] / s_[1, 1] for s_ in S_runs],
           D_for_measured_kHz=[float(x) for x in scan[np.abs(scan[:, 1] - Sm[0, 0] / Sm[1, 1]) < 0.02, 0]])
print(json.dumps(out, indent=1, default=float))
json.dump(out, open("acf_v8_ellipse.json", "w"), indent=1, default=float)


def ell(ax, C, sc, **kw):
    ev, V = np.linalg.eigh(C)
    ang = np.degrees(np.arctan2(V[1, 1], V[0, 1]))
    for k, ls in ((1, "-"), (2, "--")):
        ax.add_patch(Ellipse((0, 0), 2 * k * np.sqrt(ev[1]) / sc, 2 * k * np.sqrt(ev[0]) / sc, angle=ang, fill=False, ls=ls, **kw))


fig, axs = plt.subplots(1, 3, figsize=(17, 5.6))
a = axs[0]
sc = np.sqrt(fl)
pts = np.concatenate(P) / sc
a.plot(pts.real[::5], pts.imag[::5], ".", ms=1, color="0.6", alpha=0.4)
ell(a, np.mean(Cd, 0), sc, color="C3", lw=2)
ell(a, np.mean(Cu, 0), sc, color="C0", lw=1.5)
a.plot([], [], "-", color="C3", label=r"driven, 1$\sigma$/2$\sigma$ (raw)")
a.plot([], [], "-", color="C0", label=r"undriven, same band = floor only")
a.set_xlim(-3.2, 3.2); a.set_ylim(-3.2, 3.2); a.set_aspect("equal")
a.set_xlabel(r"$\delta x_\parallel$ (along the coherent response)"); a.set_ylabel(r"$\delta x_\perp$")
a.set_title("satellite band, as measured (units: floor rms)", fontsize=10); a.legend(fontsize=8, loc="upper right"); a.grid(alpha=0.3)
a = axs[1]
g = lambda C: np.sqrt(np.sqrt(np.linalg.det(C)))
for s_ in S_runs:
    ell(a, s_, g(s_), color="0.55", lw=0.8)
ell(a, Sm, g(Sm), color="C3", lw=2.2)
ell(a, Sd0, g(Sd0), color="C2", lw=2)
a.add_patch(plt.Circle((0, 0), 1, fill=False, color="k", ls=":", lw=1))
a.plot([], [], "-", color="C3", lw=2.2, label=r"measured, floor subtracted: $v_\parallel/v_\perp$=%.2f" % (Sm[0, 0] / Sm[1, 1]))
a.plot([], [], "-", color="0.55", label="single runs")
a.plot([], [], "-", color="C2", lw=2, label=r"Duffing, $\delta\omega=0$: $v_\parallel/v_\perp$=%.2f" % (Sd0[0, 0] / Sd0[1, 1]))
a.plot([], [], ":", color="k", label="round (no squeezing)")
a.set_xlim(-2.8, 2.8); a.set_ylim(-2.8, 2.8); a.set_aspect("equal")
a.set_xlabel(r"$\delta x_\parallel$ (amplitude)"); a.set_ylabel(r"$\delta x_\perp$ (phase)")
a.set_title(r"fluctuation ellipses, equal area (1$\sigma$ solid, 2$\sigma$ dashed)", fontsize=10); a.legend(fontsize=7.5, loc="upper right"); a.grid(alpha=0.3)
a = axs[2]
a.semilogy(scan[:, 0], scan[:, 1], "-", color="C2", lw=1.8, label=r"Duffing (hardening), $\omega_j$ fixed at 29.7 kHz")
a.axhline(Sm[0, 0] / Sm[1, 1], color="C3", lw=1.5, label="measured")
a.axhline(1, color="0.6", lw=0.8); a.axvline(0, color="C0", ls=":", lw=1.2, label="undriven line: drive on resonance")
a.set_xlabel(r"drive detuning $\delta\omega/2\pi$ (kHz)"); a.set_ylabel(r"$v_\parallel/v_\perp$")
a.set_title("which detuning would give the measured shape", fontsize=10); a.legend(fontsize=8); a.grid(alpha=0.3, which="both")
fig.tight_layout(); fig.savefig("acf_v8_ellipse.png", dpi=130)
print("wrote acf_v8_ellipse.png")
