# -*- coding: utf-8 -*-
"""Energy autocorrelation g2(tau) = <E(t)E(t+tau)>/<E>^2, E = |z - <z>|^2, computed from E directly.

Runs of one configuration are combined (mean over runs, error = std/sqrt(N)). g2 tends to 1, not 0.
Fits over (0, 12 ms]:
  exp    g2 = 1 + c + A exp(-t/tau_E) + B cos(2 pi f2 t + ph)              Gamma_E = 1/(4 pi tau_E)
  osc2   g2 = 1 + c + A exp(-2t/tau)[cos wt + sin wt/(w tau)]^2 + B cos(..) Gamma = 1/(2 pi tau), f
B cos(..) takes the persistent ~1717 Hz oscillation; PER is the variance periodic at demod 4's rate
1716.6 Hz (linear interpolation of white noise), no free parameter.
the second is the energy form of the zero-slope damped oscillator used for Re C_z (acf_dcos_fit.py).
Siegert check: g2 = 1 + |g1|^2 for Gaussian z; the residual is plotted.
"""
import os, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import acf_core as A

GROUPS = [("v3 380-385 autocorr", "CD12_B5_F4v3.db", range(380, 387)),
          ("v3 388, 389, 391 backg", "CD12_B5_F4v3.db", range(387, 392)),
          ("v7 45-94 backg", "CD12_B5_F4v7.db", range(45, 95))]
DT, NL, TMAX, CACHE = 9.1022e-6, 1500, 12e-3, "acf_energy_page.npz"


def per_run(db, run):
    d = A.load(db, run, maxsamp=1200000)
    k = int(round(DT / d["dt"]))
    g2, g1, w = 0, 0, 0
    for i, j in d["bursts"]:
        if j - i < 4 * NL * k:
            continue
        z = d["x"][i:j] + 1j * d["y"][i:j]
        z = z - z.mean()
        E = np.abs(z) ** 2
        g2 = g2 + (j - i) * A._acf(E, NL * k)[::k].real / E.mean() ** 2
        c = A._acf(z, NL * k)[::k]
        g1, w = g1 + (j - i) * c / c[0].real, w + (j - i)
    return g2 / w, g1 / w, d["T_mK"]


C = dict(np.load(CACHE)) if os.path.exists(CACHE) else {}
for name, db, runs in GROUPS:
    for r in runs:
        if "%s_%d_T" % (db, r) in C:
            continue
        try:
            g2, g1, T = per_run(db, r)
        except Exception as ex:
            print(db, r, "skipped:", ex, flush=True)
            C["%s_%d_T" % (db, r)] = np.nan
            continue
        C["%s_%d_g2" % (db, r)], C["%s_%d_g1" % (db, r)], C["%s_%d_T" % (db, r)] = g2, g1, T
        print(db, r, "g2(0)=%.3f" % g2[0], flush=True)
        np.savez(CACHE, **C)


def cs(t, b, f2, ph): return b * np.cos(2 * np.pi * f2 * t + ph)
def m_exp(t, a, s, c, b, f2, ph): return 1 + c + a * np.exp(-t / abs(s)) + cs(t, b, f2, ph)
def m_osc2(t, a, s, f, c, b, f2, ph):
    w = 2 * np.pi * abs(f)
    return (1 + c + a * np.exp(-2 * t / abs(s)) * (np.cos(w * t) + np.sin(w * t) / (w * abs(s))) ** 2
            + cs(t, b, f2, ph))
def m_osc0(t, a, s, f, c):
    w = 2 * np.pi * abs(f)
    return a * np.exp(-t / abs(s)) * (np.cos(w * t) + np.sin(w * t) / (w * abs(s))) + c
def m_q(t, a, s, c): return a * np.exp(-t / abs(s)) + c


def fit(fn, t, y, seeds):
    b = None
    for p0 in seeds:
        try:
            p, _ = curve_fit(fn, t, y, p0=p0, maxfev=20000)
            r = float(np.sqrt(np.mean((y - fn(t, *p)) ** 2)))
            b = (r, p) if b is None or r < b[0] else b
        except Exception:
            pass
    return b


lag = np.arange(NL) * DT
u = np.linspace(0, 1, 20000, endpoint=False)
sv = (1 - u) ** 2 + u ** 2
TK = 1 / 1716.61376953125
PER = np.array([np.mean(sv * np.roll(sv, -int(round(x / TK % 1 * 20000)))) for x in lag]) / sv.mean() ** 2 - 1
m = (lag > 0) & (lag <= TMAX)
fig, axs = plt.subplots(2, 3, figsize=(16, 8.4))
out = {}
for gi, (name, db, runs) in enumerate(GROUPS):
    runs = [r for r in runs if "%s_%d_g2" % (db, r) in C]
    G2 = np.array([C["%s_%d_g2" % (db, r)] for r in runs])
    G1 = np.array([C["%s_%d_g1" % (db, r)] for r in runs])
    T = np.mean([C["%s_%d_T" % (db, r)] for r in runs])
    g2, e2 = G2.mean(0), G2.std(0) / np.sqrt(len(runs))
    g1 = G1.mean(0)
    sg = 1 + np.abs(g1) ** 2
    t, y = lag[m], g2[m]
    fe = fit(m_exp, t, y, [(1.0, 2e-4, 0.0, 0.05, 1716.6, ph) for ph in (0.0, 3.0)])
    fo = fit(m_osc2, t, y, [(1.0, s, f, 0.0, 0.05, 1716.6, ph) for s in (2e-4, 4e-4, 8e-4)
                            for f in (250., 400., 600.) for ph in (0.0, 3.0)])
    ml = lag > 1.5e-3
    rr = (g2 - sg)[ml]
    fl, cl = curve_fit(cs, lag[ml], rr, p0=(0.045, 1716.6, 0.0))
    qe = fit(m_q, t, g1[m].real, [(1.0, 4e-4, 0.0)])
    qo = fit(m_osc0, t, g1[m].real, [(1.0, s, f, 0.0) for s in (2e-4, 4e-4) for f in (250., 400.)])
    o = dict(nrun=len(runs), T_mK=T, g2_0=g2[0], g2_1=g2[1], tauE=abs(fe[1][1]),
             GammaE=1 / (4 * np.pi * abs(fe[1][1])), rmsE=fe[0], tau_osc2=abs(fo[1][1]),
             Gamma_osc2=1 / (2 * np.pi * abs(fo[1][1])), f_osc2=abs(fo[1][2]), rms_osc2=fo[0],
             tau_q=abs(qe[1][1]), Gamma_q=1 / (2 * np.pi * abs(qe[1][1])),
             Gamma_q_osc0=1 / (2 * np.pi * abs(qo[1][1])), f_q_osc0=abs(qo[1][2]),
             asym=1 + fe[1][2], f2=abs(fe[1][4]), f_long=abs(fl[1]), f_long_err=np.sqrt(cl[1, 1]), B=abs(fe[1][3]), res_max=rr.max(), res_min=rr.min(),
             per_rms=float(np.std((g2 - sg - PER)[lag > 1.5e-3])))
    out[name] = {k: float(v) for k, v in o.items()}
    print(name, json.dumps(out[name]))
    z = lag <= 3e-3
    a = axs[0, gi]
    a.fill_between(lag[z] * 1e3, (g2 - 3 * e2)[z], (g2 + 3 * e2)[z], color="C0", alpha=0.25, lw=0)
    a.plot(lag[z] * 1e3, g2[z], ".", ms=3, color="C0", label=r"data $g_2=\langle EE\rangle/\langle E\rangle^2$")
    a.plot(lag[z & m] * 1e3, m_exp(lag[z & m], *fe[1]), "-", color="C3", lw=1.6,
           label=r"exp: $\tau_E$=%.3f ms, $\Gamma_E=1/4\pi\tau_E$=%.0f Hz, rms %.4f" % (o["tauE"] * 1e3, o["GammaE"], fe[0]))
    a.plot(lag[z & m] * 1e3, m_osc2(lag[z & m], *fo[1]), "--", color="C2", lw=1.6,
           label="osc$^2$: $\\tau$=%.3f ms, $\\Gamma$=%.0f Hz, f=%.0f Hz, rms %.4f"
                 % (o["tau_osc2"] * 1e3, o["Gamma_osc2"], o["f_osc2"], fo[0]))
    a.plot(lag[z] * 1e3, sg[z], ":", color="k", lw=1.2, label=r"Siegert $1+|g_1|^2$ (quadrature)")
    a.axhline(1, color="0.6", lw=0.8)
    a.set_title("%s   %d runs   %.0f mK" % (name, len(runs), T), fontsize=10)
    a.set_xlabel("lag (ms)"); a.set_ylabel(r"$g_2(\tau)$"); a.legend(fontsize=6.8); a.grid(alpha=0.3)
    a = axs[1, gi]
    z = lag <= 12e-3
    a.fill_between(lag[z] * 1e3, (g2 - sg - 3 * e2)[z], (g2 - sg + 3 * e2)[z], color="C1", alpha=0.3, lw=0)
    a.plot(lag[z][1:] * 1e3, (g2 - sg)[z][1:], "-", color="C1", lw=1, label="data")
    a.plot(lag[z] * 1e3, PER[z], "--", color="k", lw=0.8,
           label="variance periodic at 1716.6 Hz, no free parameter")
    a.legend(fontsize=7, loc="upper right"); a.set_ylim(-0.07, 0.15)
    a.axhline(0, color="0.6", lw=0.8)
    a.set_title(r"Siegert residual $g_2-1-|g_1|^2$ ($\pm3\sigma$), %.1f $\pm$ %.1f Hz" % (o["f_long"], o["f_long_err"]), fontsize=10)
    a.set_xlabel("lag (ms)"); a.set_ylabel("residual"); a.grid(alpha=0.3)
fig.tight_layout(); fig.savefig("acf_energy_page.png", dpi=150)
json.dump(out, open("acf_energy_page.json", "w"), indent=1)
print("wrote acf_energy_page.png")
