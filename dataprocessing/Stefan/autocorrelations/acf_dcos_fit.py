# -*- coding: utf-8 -*-
"""Damped-cosine fit of Re C_z, done properly.

The first damped-cosine fit landed on a local minimum with a hump above the data near t = 0.  A
stationary ACF is even in tau, so a smooth one must have ZERO SLOPE at the origin; the natural
form with that property is the damped-oscillator ACF used in autocorr_Stefan_v2.py,

    C(t) = a e^{-t/tau} [cos(w t) + eps sin(w t)] + c,     slope at 0 vanishes for eps = 1/(w tau)

Fitted here:
  osc0     eps = 1/(w tau) enforced: no hump by construction, 4 free parameters
  osc      eps free (equivalent to a free phase), seeded on a dense grid -> the global minimum
  exp      a e^{-t/tau} + c, for reference: Gamma = 1/(2 pi tau) is the linewidth quoted before
Each reports tau, f = w/2pi and the corresponding Gamma = 1/(2 pi tau).
"""
import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import acf_core as A

RUNS = [("CD12_B5_F4v3.db", 380), ("CD12_B5_F4v3.db", 383), ("CD12_B5_F4v3.db", 391),
        ("CD12_B5_F4v7.db", 45), ("CD12_B5_F4v7.db", 48)]
TMAX, NLAG, OUT = 12e-3, 4000, "acf_dcos_fit.json"


def m_exp(t, a, s, c):
    return a * np.exp(-t / abs(s)) + c


def m_osc(t, a, s, f, e, c):
    w = 2 * np.pi * f
    return a * np.exp(-t / abs(s)) * (np.cos(w * t) + e * np.sin(w * t)) + c


def m_osc0(t, a, s, f, c):
    w = 2 * np.pi * abs(f)
    return a * np.exp(-t / abs(s)) * (np.cos(w * t) + np.sin(w * t) / (w * abs(s))) + c


def best(fn, t, y, seeds, c0):
    b = None
    for p0 in seeds:
        try:
            p, _ = curve_fit(fn, t, y, p0=p0, maxfev=20000)
            r = float(np.sqrt(np.mean((y - fn(t, *p)) ** 2)) / c0)
            if np.isfinite(r) and (b is None or r < b[0]):
                b = (r, p)
        except Exception:
            pass
    return b


res, curves = {}, {}
print("%-10s %-6s %8s %9s %9s %10s %8s" % ("run", "model", "rms", "tau(ms)", "f(Hz)",
                                          "Gamma(Hz)", "eps"))
for db, run in RUNS:
    d = A.load(db, run, maxsamp=1200000)
    R = A.acf_stack(d["x"] + 1j * d["y"], d["bursts"], NLAG).mean(0).real
    lag = np.arange(NLAG) * d["dt"]
    m = lag <= TMAX
    t, y = lag[m][1:], R[m][1:]
    k = max(1, len(t) // 700)
    ts, ys, c0 = t[::k], y[::k], R[0]
    tag = "%s/%d" % (db.split("_F4")[1].split(".")[0], run)
    o = {}
    b = best(m_exp, ts, ys, [(c0, 4e-4, 0.0)], c0)
    o["exp"] = dict(rms=b[0], tau=abs(b[1][1]), f=np.nan, eps=np.nan, p=list(b[1]))
    b = best(m_osc0, ts, ys, [(c0, s, f, 0.0) for s in (2e-4, 4e-4, 8e-4)
                              for f in (100.0, 250.0, 400.0, 600.0)], c0)
    o["osc0"] = dict(rms=b[0], tau=abs(b[1][1]), f=abs(b[1][2]),
                     eps=1 / (2 * np.pi * abs(b[1][2]) * abs(b[1][1])), p=list(b[1]))
    b = best(m_osc, ts, ys, [(c0, s, f, e, 0.0) for s in (2e-4, 4e-4, 8e-4)
                             for f in (100.0, 250.0, 400.0, 600.0)
                             for e in (-1.0, 0.0, 0.5, 1.0, 2.0)], c0)
    o["osc"] = dict(rms=b[0], tau=abs(b[1][1]), f=abs(b[1][2]), eps=float(b[1][3]), p=list(b[1]))
    for kk in ("exp", "osc0", "osc"):
        v = o[kk]
        v["Gamma"] = 1 / (2 * np.pi * v["tau"])
        print("%-10s %-6s %8.5f %9.4f %9.1f %10.1f %8.3f"
              % (tag, kk, v["rms"], v["tau"] * 1e3, v["f"], v["Gamma"], v["eps"]))
    res[tag] = {kk: {a_: (float(b_) if not isinstance(b_, list) else b_)
                     for a_, b_ in v.items()} for kk, v in o.items()}
    curves[tag] = (lag, R, d["T_mK"])
    print("")
json.dump(res, open(OUT, "w"), indent=1)

fig, axs = plt.subplots(2, 3, figsize=(16, 8.6))
axs = axs.ravel()
for i, tag in enumerate(curves):
    lag, R, T = curves[tag]
    o = res[tag]
    w = lag <= 2.5e-3
    t_ = lag[w]
    n = R[1]
    a = axs[i]
    a.plot(t_ * 1e3, R[w] / n, ".", ms=3, color="0.35", label="data, Re $C_z$")
    for kk, col, ls, fn in (("osc0", "C0", "-", m_osc0), ("osc", "C3", "--", m_osc),
                            ("exp", "C2", ":", m_exp)):
        v = o[kk]
        name = {"osc0": "oscillator, zero slope", "osc": "oscillator, free phase",
                "exp": "exponential"}[kk]
        extra = (r"$\tau$=%.3f ms, $\Gamma$=%.0f Hz" % (v["tau"] * 1e3, v["Gamma"])
                 + ("" if kk == "exp" else ", f=%.0f Hz" % v["f"]))
        a.plot(t_ * 1e3, fn(t_, *v["p"]) / n, ls, color=col, lw=1.8,
               label="%s\n%s, rms %.4f" % (name, extra, v["rms"]))
    a.axhline(0, color="0.7", lw=0.8); a.set_ylim(-0.08, 1.12)
    a.set_xlabel("lag (ms)", fontsize=10); a.set_ylabel(r"Re $C_z$ (normalised)", fontsize=10)
    a.set_title("%s   %.0f mK" % (tag, T), fontsize=10)
    a.legend(fontsize=6.8); a.grid(alpha=0.3)
a = axs[-1]
tags = list(curves)
x = range(len(tags))
for kk, col, mk, name in (("exp", "C2", "s", "exponential"), ("osc0", "C0", "o", "oscillator, zero slope"),
                          ("osc", "C3", "^", "oscillator, free phase")):
    a.plot(x, [res[g][kk]["Gamma"] for g in tags], mk, color=col, ms=8, label=name)
a.set_xticks(list(x)); a.set_xticklabels(tags, fontsize=8)
a.set_ylabel(r"$\Gamma=1/2\pi\tau$ (Hz)", fontsize=10)
a.set_title(r"$\Gamma$ per run and model", fontsize=10)
a.legend(fontsize=8); a.grid(alpha=0.3)
fig.tight_layout(); fig.savefig("acf_dcos_fit.png", dpi=150)
print("wrote acf_dcos_fit.png,", OUT)
