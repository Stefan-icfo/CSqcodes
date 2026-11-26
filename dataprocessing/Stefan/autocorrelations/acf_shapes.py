# -*- coding: utf-8 -*-
"""Which functional form actually fits the quadrature ACF?

The single exponential fits the overall decay but overshoots at tau -> 0: the data is flat-topped
where an exponential has a cusp, and |C_z| has a null near 1 ms.  A magnitude can only vanish if
the underlying function crosses zero, so the fits are done on Re C_z, which can go negative.

Models (all with a free offset):
  exp        a exp(-t/tau) + c                                  the current model
  exp2       a1 exp(-t/tau1) + a2 exp(-t/tau2) + c              slow + fast, e.g. a filter
  dcos       a exp(-t/tau) cos(2 pi f t + phi) + c              damped cosine alone
  dcos_exp   a exp(-t/tau1) cos(2 pi f t + phi) + b exp(-t/tau2) + c
  gauss      a exp(-t^2/2 sigma^2) + c                          reference, best so far

A damped cosine corresponds to a spectrum with a doublet at +-f rather than a single line; a
sum of decaying exponentials is completely monotone and so is MORE cusped at 0 than a single one,
which is why exp2 can only help if its fast amplitude goes negative.
"""
import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import acf_core as A

RUNS = [("CD12_B5_F4v3.db", 380), ("CD12_B5_F4v3.db", 383),
        ("CD12_B5_F4v7.db", 45), ("CD12_B5_F4v7.db", 48)]
TMAX_MS, NLAG = 12.0, 4000
OUT = "acf_shapes.json"


def m_exp(t, a, s, c):
    return a * np.exp(-t / abs(s)) + c


def m_exp2(t, a1, s1, a2, s2, c):
    return a1 * np.exp(-t / abs(s1)) + a2 * np.exp(-t / abs(s2)) + c


def m_gauss(t, a, s, c):
    return a * np.exp(-0.5 * (t / abs(s)) ** 2) + c


def m_dcos(t, a, s, f, ph, c):
    return a * np.exp(-t / abs(s)) * np.cos(2 * np.pi * f * t + ph) + c


def m_dcos_exp(t, a, s1, f, ph, b, s2, c):
    return (a * np.exp(-t / abs(s1)) * np.cos(2 * np.pi * f * t + ph)
            + b * np.exp(-t / abs(s2)) + c)


def multistart(fn, t, y, seeds, c0):
    best = None
    for p0 in seeds:
        try:
            p, _ = curve_fit(fn, t, y, p0=p0, maxfev=20000)
            r = float(np.sqrt(np.mean((y - fn(t, *p)) ** 2)) / c0)
            if np.isfinite(r) and (best is None or r < best[0]):
                best = (r, p)
        except Exception:
            pass
    return best


res, fits, cache = {}, {}, {}
print("%-11s %-10s %8s %7s %5s  %s" % ("run", "model", "rms", "vs exp", "npar", "parameters"))
for db, run in RUNS:
    d = A.load_fast(db, run, maxsamp=1200000)
    Cz = A.acf_stack(d["x"] + 1j * d["y"], d["bursts"], NLAG).mean(0)
    R = Cz.real
    lag = np.arange(NLAG) * d["dt"]
    cache[(db, run)] = (lag, R)
    m = lag <= TMAX_MS * 1e-3
    t, y = lag[m][1:], R[m][1:]
    k = max(1, len(t) // 700)
    ts, ys = t[::k], y[::k]
    c0 = R[0]
    o = {}

    b = multistart(m_exp, t, y, [(c0, 4e-4, 0.0)], c0)
    o["exp"] = dict(rms=b[0], tau_ms=abs(b[1][1]) * 1e3, npar=3)
    fits[(db, run, "exp")] = (m_exp, b[1])

    seeds = [(c0, 4e-4, s * 0.3 * c0, f * 4e-4, 0.0)
             for s in (1, -1) for f in (0.02, 0.1, 0.3)]
    b = multistart(m_exp2, t, y, seeds, c0)
    if b:
        p = b[1]
        s1, s2, a1, a2 = abs(p[1]), abs(p[3]), p[0], p[2]
        if s2 > s1:
            s1, s2, a1, a2 = s2, s1, a2, a1
        o["exp2"] = dict(rms=b[0], tau1_ms=s1 * 1e3, tau2_ms=s2 * 1e3,
                         a1=float(a1), a2=float(a2), npar=5)
        fits[(db, run, "exp2")] = (m_exp2, p)

    b = multistart(m_gauss, t, y, [(c0, 3.7e-4, 0.0)], c0)
    o["gauss"] = dict(rms=b[0], sigma_ms=abs(b[1][1]) * 1e3, npar=3)
    fits[(db, run, "gauss")] = (m_gauss, b[1])

    seeds = [(c0, tau, f, 0.0)
             for tau in (4e-4, 1e-3) for f in (150.0, 250.0, 400.0, 700.0)]
    seeds = [(a, b_, f, ph, 0.0) for (a, b_, f, ph) in
             [(s[0], s[1], s[2], s[3]) for s in seeds]]
    b = multistart(m_dcos, ts, ys, seeds, c0)
    if b:
        p = b[1]
        o["dcos"] = dict(rms=b[0], tau_ms=abs(p[1]) * 1e3, f_Hz=abs(float(p[2])),
                         phase=float(p[3]), npar=5)
        fits[(db, run, "dcos")] = (m_dcos, p)

    seeds = [(c0, tau, f, 0.0, 0.3 * c0, 5e-5, 0.0)
             for tau in (4e-4, 1e-3) for f in (150.0, 250.0, 400.0)]
    b = multistart(m_dcos_exp, ts, ys, seeds, c0)
    if b:
        p = b[1]
        o["dcos_exp"] = dict(rms=b[0], tau1_ms=abs(p[1]) * 1e3, f_Hz=abs(float(p[2])),
                             tau2_ms=abs(p[5]) * 1e3, a=float(p[0]), b=float(p[4]), npar=7)
        fits[(db, run, "dcos_exp")] = (m_dcos_exp, p)

    tag = "%s/%d" % (db.split("_F4")[1][:4].strip("."), run)
    base = o["exp"]["rms"]
    for k in ("exp", "exp2", "gauss", "dcos", "dcos_exp"):
        if k not in o:
            continue
        v = o[k]
        extra = ", ".join("%s=%.4g" % (a_, b_) for a_, b_ in v.items()
                          if a_ not in ("rms", "npar"))
        print("%-11s %-10s %8.5f %7.2f %5d  %s"
              % (tag, k, v["rms"], v["rms"] / base, v["npar"], extra))
    res[tag] = o
    print("")
json.dump(res, open(OUT, "w"), indent=1)

fig, axs = plt.subplots(2, len(RUNS), figsize=(4.6 * len(RUNS), 7.6))
axs = np.atleast_2d(axs)
for i, (db, run) in enumerate(RUNS):
    lag, R = cache[(db, run)]
    m = lag <= TMAX_MS * 1e-3
    t = lag[m][1:]
    tag = "%s/%d" % (db.split("_F4")[1][:4].strip("."), run)
    for row, xlim in ((0, 2.5), (1, TMAX_MS)):
        ax = axs[row, i]
        w = lag * 1e3 <= xlim
        ax.plot(lag[w] * 1e3, R[w] * 1e12, ".", ms=2.5, color="0.35", label="Re $C_z$")
        for k, col, ls in (("exp", "C2", "--"), ("exp2", "C1", "-"),
                           ("dcos", "C0", "-"), ("dcos_exp", "C3", "-")):
            key = (db, run, k)
            if key not in fits:
                continue
            fn, p = fits[key]
            tt = t[t * 1e3 <= xlim]
            ax.plot(tt * 1e3, fn(tt, *p) * 1e12, ls, color=col, lw=1.5,
                    label="%s (rms %.4f)" % (k, res[tag][k]["rms"]))
        ax.axhline(0, color="0.7", lw=0.8)
        ax.set_xlim(0, xlim)
        ax.set_xlabel("lag (ms)", fontsize=10)
        ax.set_ylabel(r"Re $C_z$ ($\mu$V$^2$)", fontsize=10)
        ax.set_title("%s  %s" % (tag, "zoom" if row == 0 else "full fit window"), fontsize=9)
        ax.grid(alpha=0.3)
        if row == 0 and i == 0:
            ax.legend(fontsize=7)
fig.tight_layout(); fig.savefig("acf_shapes.png", dpi=150)
print("wrote acf_shapes.png,", OUT)
