# -*- coding: utf-8 -*-
"""Time scale of the in-phase excess, v8 27kk (runs 1858-1861): autocorrelations of dx_par and dx_perp
of the driven segments (axis = segment's drive phase) and of the undriven segments, in units of the
undriven variance.  Excess(tau) = C_par - C_perp.  Also the window-variance each ACF implies, to check
against acf_v8_shortwin.json:  v(W) = C(0) - (2/W) int_0^W (1 - t/W) C(t) dt."""
import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import acf_core as A

DB, RUNS = "CD12_B5_F4v8.db", (1858, 1859, 1860, 1861)
SMOOTH_MS, TRIM, SPUR_HZ, SPUR_BW, LAGMS = 20.0, 0.30, 15001.2, 600.0, 60.0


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


def notch(v, dt):
    F, f = np.fft.fft(v), np.fft.fftfreq(len(v), dt)
    F[np.abs(np.abs(f) - SPUR_HZ) < SPUR_BW] = 0
    return np.fft.ifft(F)


acc = {k: [] for k in ("par", "perp", "und")}
for run in RUNS:
    d = A.load_fast(DB, run, maxsamp=2000000)
    dt = d["dt"]
    s = segments(d)
    nl = int(LAGMS * 1e-3 / dt)
    un = [notch(u, dt) for u in s["undriven"]]
    vth = np.mean([np.mean(np.abs(u - u.mean()) ** 2) for u in un]) / 2.0
    for u in un:
        u = u - u.mean()
        acc["und"].append(0.5 * (A._acf(u.real, nl).real + A._acf(u.imag, nl).real) / vth)
    for v in s["driven"]:
        v = notch(v, dt)
        dz = (v - v.mean()) * np.exp(-1j * np.angle(v.mean()))
        acc["par"].append(A._acf(dz.real, nl).real / vth)
        acc["perp"].append(A._acf(dz.imag, nl).real / vth)
C = {k: np.mean(v, 0) for k, v in acc.items()}
lag = np.arange(len(C["par"])) * dt
ex = C["par"] - C["perp"]
def m(t, a, s, c): return a * np.exp(-t / abs(s)) + c
mm = (lag > 3 * dt) & (lag < 40e-3)
pe, ce = curve_fit(m, lag[mm], ex[mm], p0=(0.05, 5e-3, 0.0))
mu = (lag > 3 * dt) & (lag < 15e-3)
pu, cu = curve_fit(m, lag[mu], C["und"][mu], p0=(0.03, 1e-3, 0.0))


def vwin(c, W):
    n = int(W * 1e-3 / dt)
    if n >= len(c):
        return np.nan
    t = np.arange(n)
    return c[0] - (2.0 / n) * np.sum((1 - t / n)[1:] * c[1:n]) - c[0] / n


o = dict(excess_amp=float(pe[0]), excess_tau_ms=abs(pe[1]) * 1e3, excess_tau_err_ms=float(np.sqrt(ce[1, 1])) * 1e3,
         excess_c=float(pe[2]), excess_lag1=float(ex[1]), excess_at_0=float(ex[0]),
         mode_amp=float(pu[0]), mode_tau_ms=abs(pu[1]) * 1e3, mode_tau_err_ms=float(np.sqrt(cu[1, 1])) * 1e3,
         white_und=float(C["und"][0] - C["und"][1]),
         vwin_excess={W: float(vwin(ex, W)) for W in (1, 2, 5, 10, 20, 50)})
print(json.dumps(o, indent=1))
json.dump(o, open("acf_v8_shortwin_acf.json", "w"), indent=1)

fig, axs = plt.subplots(1, 2, figsize=(13, 4.6))
a = axs[0]
z = (lag > 0) & (lag < 30e-3)
a.plot(lag[z] * 1e3, C["par"][z], "-", color="C3", lw=1, label=r"driven $C_\parallel$")
a.plot(lag[z] * 1e3, C["perp"][z], "-", color="C2", lw=1, label=r"driven $C_\perp$")
a.plot(lag[z] * 1e3, C["und"][z], "-", color="C0", lw=1, label="undriven")
a.plot(lag[mu & z] * 1e3, m(lag[mu & z], *pu), "--", color="C0", lw=1.5,
       label=r"undriven exp: $\tau$=%.2f ms" % (o["mode_tau_ms"]))
a.axhline(0, color="0.6", lw=0.8); a.set_ylim(-0.02, 0.2)
a.set_xlabel("lag (ms)"); a.set_ylabel("ACF / undriven variance (lag 0 off scale)")
a.set_title("v8 27kk, 136 mK: quadrature ACFs, driven axis = drive phase", fontsize=10); a.legend(fontsize=8); a.grid(alpha=0.3)
a = axs[1]
a.plot(lag[z] * 1e3, ex[z], "-", color="k", lw=1, label=r"excess $C_\parallel-C_\perp$")
a.plot(lag[mm & z] * 1e3, m(lag[mm & z], *pe), "-", color="C1", lw=1.8,
       label=r"exp: $\tau$=%.1f$\pm$%.1f ms" % (o["excess_tau_ms"], o["excess_tau_err_ms"]))
a.plot(lag[z] * 1e3, C["und"][z] * pe[0] / pu[0], ":", color="C0", lw=1.5, label="undriven ACF, scaled to the same amplitude")
a.axhline(0, color="0.6", lw=0.8)
a.set_xlabel("lag (ms)"); a.set_ylabel("/ undriven variance")
a.set_title("the in-phase excess decays slower than the mode", fontsize=10); a.legend(fontsize=8); a.grid(alpha=0.3)
fig.tight_layout(); fig.savefig("acf_v8_shortwin_acf.png", dpi=130)
print("wrote acf_v8_shortwin_acf.png")
