# -*- coding: utf-8 -*-
"""v8 signal candidates, runs combined per configuration: spectrum (Lorentzian + white floor),
quadrature ACF |C_z| (exponential, lag 0 excluded: white floor) and energy g2 = <EE>/<E>^2,
E = |z - <z>|^2 = dx^2 + dy^2, with the Siegert check 1 + |g1|^2."""
import os, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import acf_core as A

DB = "CD12_B5_F4v8.db"
GROUPS = [("v8 1808-1811, demod 140.585 MHz = osc0", [1808, 1809, 1810, 1811]),
          ("v8 1854-1857, noisy_construction", [1854, 1855, 1856, 1857])]
NL, SEG, CACHE = 1000, 1 << 15, "acf_v8_signal.npz"


def per_run(run):
    d = A.load(DB, run, maxsamp=4000000)
    g2 = g1 = 0
    w = 0
    for i, j in d["bursts"]:
        if j - i < 4 * NL:
            continue
        z = d["x"][i:j] + 1j * d["y"][i:j]
        z = z - z.mean()
        E = np.abs(z) ** 2
        g2 = g2 + (j - i) * A._acf(E, NL).real / E.mean() ** 2
        c = A._acf(z, NL)
        g1, w = g1 + (j - i) * c / c[0].real, w + (j - i)
    zz = np.concatenate([d["x"][i:j] + 1j * d["y"][i:j] - (d["x"][i:j] + 1j * d["y"][i:j]).mean()
                         for i, j in d["bursts"]])
    f, P = A.psd(zz, d["dt"], SEG)
    return dict(g2=g2 / w, g1=g1 / w, P=P, f=f, dt=d["dt"], T=d["T_mK"], var=float(np.mean(np.abs(zz) ** 2)))


C = dict(np.load(CACHE, allow_pickle=True)) if os.path.exists(CACHE) else {}
for _, runs in GROUPS:
    for r in runs:
        if "%d_g2" % r not in C:
            o = per_run(r)
            for k, v in o.items():
                C["%d_%s" % (r, k)] = v
            print("run %d loaded, dt %.3f us, var %.3g" % (r, o["dt"] * 1e6, o["var"]), flush=True)
            np.savez(CACHE, **C)


def lor(f, a, f0, g, b): return a / (1 + ((f - f0) / g) ** 2) + b
def m_exp(t, a, s, c): return a * np.exp(-t / abs(s)) + c


out = {}
fig, axs = plt.subplots(len(GROUPS), 2, figsize=(12, 4.8 * len(GROUPS)))
for gi, (name, runs) in enumerate(GROUPS):
    dt = float(C["%d_dt" % runs[0]])
    f = C["%d_f" % runs[0]]
    P = np.mean([C["%d_P" % r] for r in runs], 0)
    g2 = np.mean([C["%d_g2" % r] for r in runs], 0)
    g1 = np.mean([C["%d_g1" % r] for r in runs], 0)
    T = float(np.mean([C["%d_T" % r] for r in runs]))
    lag = np.arange(NL) * dt
    # spectrum: Lorentzian on a white floor, around the strongest feature
    sm = np.convolve(P, np.ones(31) / 31, "same")
    f0 = f[np.argmax(sm)]
    m = np.abs(f) < 40e3
    fl = np.median(P[m])
    pl, cl = curve_fit(lor, f[m], P[m], p0=(sm.max() - fl, f0, 1e3, fl), maxfev=20000)
    # per-run Lorentzian widths
    gw = []
    for r in runs:
        try:
            q, _ = curve_fit(lor, f[m], C["%d_P" % r][m], p0=pl, maxfev=20000)
            gw.append(abs(q[2]))
        except Exception:
            gw.append(np.nan)
    # quadrature ACF, lag 0 excluded
    mm = (lag > 0) & (lag <= 3e-3)
    pa, _ = curve_fit(m_exp, lag[mm], np.abs(g1[mm]), p0=(0.5, 1e-4, 0.0), maxfev=20000)
    pe, _ = curve_fit(m_exp, lag[mm], g2[mm] - 1, p0=(0.3, 5e-5, 0.0), maxfev=20000)
    o = dict(runs=runs, T_mK=T, f0_Hz=pl[1], Gamma_spec_Hz=abs(pl[2]), Gamma_spec_per_run=gw,
             peak_over_floor=pl[0] / pl[3], g1_lag1=float(np.abs(g1[1])), tau_q_ms=abs(pa[1]) * 1e3,
             Gamma_acf_Hz=1 / (2 * np.pi * abs(pa[1])), g2_0=float(g2[0]), g2_lag1=float(g2[1]),
             tau_E_ms=abs(pe[1]) * 1e3, Gamma_E_Hz=1 / (4 * np.pi * abs(pe[1])))
    out[name] = o
    print(name, json.dumps(o, default=float))
    a = axs[gi, 0]
    a.semilogy(f[m] / 1e3, P[m], lw=0.5, color="0.4", label="PSD, %d runs" % len(runs))
    a.semilogy(f[m] / 1e3, lor(f[m], *pl), color="C3", lw=1.5,
               label="Lorentzian: $f_0$=%+.2f kHz, $\\Gamma$=%.0f Hz (HWHM)\npeak/floor = %.2f"
                     % (pl[1] / 1e3, abs(pl[2]), pl[0] / pl[3]))
    a.set_xlabel("frequency from demod (kHz)"); a.set_ylabel("PSD"); a.legend(fontsize=8); a.grid(alpha=0.3)
    a.set_title("%s   %.0f mK" % (name, T), fontsize=10)
    a = axs[gi, 1]
    z = lag <= 0.6e-3
    a.plot(lag[z] * 1e3, np.abs(g1[z]), ".", ms=4, color="C0", label=r"$|g_1|=|C_z|/C_z(0)$")
    a.plot(lag[z] * 1e3, g1[z].real, "-", lw=0.8, color="0.6", label=r"Re $g_1$")
    a.plot(lag[z & mm] * 1e3, m_exp(lag[z & mm], *pa), "-", color="C3",
           label=r"exp: $\tau$=%.4f ms, $\Gamma=1/2\pi\tau$=%.0f Hz" % (abs(pa[1]) * 1e3, o["Gamma_acf_Hz"]))
    a.set_xlabel("lag (ms)"); a.set_ylabel(r"$g_1$"); a.legend(fontsize=8); a.grid(alpha=0.3)
    a.set_title("quadrature ACF (lag 0 = white floor)", fontsize=10)
fig.tight_layout(); fig.savefig("acf_v8_signal.png", dpi=130)
json.dump(out, open("acf_v8_signal.json", "w"), indent=1, default=float)
print("wrote acf_v8_signal.png")
