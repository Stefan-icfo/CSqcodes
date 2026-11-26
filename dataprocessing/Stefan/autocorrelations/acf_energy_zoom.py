# -*- coding: utf-8 -*-
"""Energy ACF zoomed onto the decay, with fits and the linewidth Gamma.

Top row -- v30 same-configuration blocks (no mechanical line): C_E falls from its first-lag value
to the plateau within ONE sample, so no decay is resolvable.  The quoted number is a bound:
the excess above the plateau shrinks by the factor r between lags 1 and 2, so
tau_E < dt / ln(r) and Gamma_E = 1/(4 pi tau_E) exceeds the corresponding value.

Bottom row -- v7 45-94 combined (the traces with the 0.37 ms field decay).  Two fits:
  exp^2     C_E = a exp(-t/tau_E) + c       ->  Gamma = 1/(4 pi tau_E)   (energy decays at 2 Gamma)
  osc^2     C_E = a [e^{-t/tau}(cos wt + sin wt/(w tau))]^2 + c   ->  Gamma = 1/(2 pi tau)
osc^2 is the Siegert square of the zero-slope oscillator fitted to the field, so its Gamma is
directly comparable with the quadrature result.
"""
import json, sys, time, warnings, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import acf_core as A
warnings.filterwarnings("ignore")

V30 = json.load(open("acf_configs.json"))[:3]
V7 = ("CD12_B5_F4v7.db", list(range(45, 95, 2)))
NRUN30, NLAG, TFIT, OUT = 8, 4000, 12e-3, "acf_energy_zoom.json"


def m_exp(t, a, s, c):
    return a * np.exp(-t / abs(s)) + c


def m_osc2(t, a, s, f, c):
    w = 2 * np.pi * abs(f)
    return a * (np.exp(-t / abs(s)) * (np.cos(w * t) + np.sin(w * t) / (w * abs(s)))) ** 2 + c


def energy_acf(db, run):
    d = A.load_fast(db, run, maxsamp=1200000)
    E = d["x"] ** 2 + d["y"] ** 2
    ce = A.acf_stack(E, d["bursts"], NLAG).mean(0).real
    return d["dt"], ce / ce[1]


def fit(fn, t, y, seeds):
    b = None
    for p0 in seeds:
        try:
            p, _ = curve_fit(fn, t, y, p0=p0, maxfev=4000)
            r = float(np.sqrt(np.mean((y - fn(t, *p)) ** 2)))
            if b is None or r < b[0]:
                b = (r, p)
        except Exception:
            pass
    return b


out = {"v30": [], "v7": {}}
fig, axs = plt.subplots(2, 3, figsize=(15.5, 8.6))
t0 = time.time()
for bi, cfg in enumerate(V30):
    db = cfg["db"]
    runs = cfg["runs"][:: max(1, len(cfg["runs"]) // NRUN30)][:NRUN30]
    Y, dt = [], None
    for run in runs:
        try:
            dt, y = energy_acf(db, run)
            Y.append(y)
        except Exception:
            pass
        print("   v30 block %d run %d  (%.1f min)" % (bi, run, (time.time() - t0) / 60), flush=True)
    Y = np.array(Y)
    lag = np.arange(NLAG) * dt
    mu = Y.mean(0)
    plat = float(np.median(mu[3:60]))
    noise = float(np.std(mu[3:60]))
    r = (mu[1] - plat) / max(abs(mu[2] - plat), 3 * noise)
    tau_max = dt / np.log(r)
    gmin = 1 / (4 * np.pi * tau_max)
    out["v30"].append(dict(db=db, ch06=cfg["ch06"], nrun=len(Y), dt=dt, plateau=plat,
                           drop_ratio=float(r), tauE_max_s=float(tau_max),
                           GammaE_min_Hz=float(gmin)))
    print("v30 block %d (%d runs): plateau %.3f, drop x%.0f in one sample -> tau_E < %.2f us, "
          "Gamma_E > %.1f kHz" % (bi, len(Y), plat, r, tau_max * 1e6, gmin / 1e3))
    ax = axs[0, bi]
    w = lag <= 0.15e-3
    for y in Y:
        ax.plot(lag[w] * 1e6, y[w], "-", color="0.8", lw=0.6)
    ax.plot(lag[w] * 1e6, mu[w], "o-", color="C3", ms=4, lw=1.4, label="mean of %d runs" % len(Y))
    tt = np.linspace(lag[1], lag[w][-1], 400)
    ax.plot(tt * 1e6, (mu[1] - plat) * np.exp(-(tt - lag[1]) / tau_max) + plat, "--",
            color="C0", lw=1.6, label=r"slowest decay allowed: $\tau_E<%.1f\,\mu$s" % (tau_max * 1e6))
    ax.axhline(plat, color="0.5", ls=":", lw=1)
    ax.set_ylim(0, 1.08); ax.set_xlim(0, 150)
    ax.set_xlabel(r"lag ($\mu$s)", fontsize=10)
    ax.set_ylabel(r"$C_E$ / $C_E$(lag 1)", fontsize=10)
    ax.set_title("v30, ch06=%.5f V, osc0=%.3f MHz\nno mechanical line: "
                 r"$\Gamma_E=1/4\pi\tau_E>%.0f$ kHz (one sample = %.1f $\mu$s)"
                 % (cfg["ch06"], cfg["osc0"] / 1e6, gmin / 1e3, dt * 1e6), fontsize=8.5)
    ax.legend(fontsize=7.5); ax.grid(alpha=0.3)
    sys.stdout.flush()

db, runs = V7
Y, rows, dt = [], [], None
for run in runs:
    try:
        dt, y = energy_acf(db, run)
        Y.append(y)
    except Exception:
        pass
    print("   v7 run %d  (%.1f min)" % (run, (time.time() - t0) / 60), flush=True)
Y = np.array(Y)
lag = np.arange(NLAG) * dt
m = (lag > 0) & (lag <= TFIT)
k = max(1, int(m.sum()) // 700)
mu0 = Y.mean(0)
pe0 = fit(m_exp, lag[m][::k], mu0[m][::k], [(1.0, 2.7e-4, 0.0)])[1]
po0 = fit(m_osc2, lag[m][::k], mu0[m][::k], [(1.0, s, f, 0.0) for s in (2.5e-4, 3.5e-4, 5e-4)
                                            for f in (250.0, 380.0, 500.0)])[1]
for run, y in zip(runs, Y):
    be = fit(m_exp, lag[m][::k], y[m][::k], [tuple(pe0)])
    bo = fit(m_osc2, lag[m][::k], y[m][::k], [tuple(po0)])
    if be is None or bo is None:
        continue
    rows.append(dict(run=run, tauE=abs(be[1][1]), GammaE=1 / (4 * np.pi * abs(be[1][1])),
                     tau_osc=abs(bo[1][1]), Gamma_osc=1 / (2 * np.pi * abs(bo[1][1])),
                     f_osc=abs(bo[1][2]), rms_exp=be[0], rms_osc=bo[0]))
f_ = lambda k_: np.array([r[k_] for r in rows])
for kk in ("GammaE", "Gamma_osc", "f_osc", "rms_exp", "rms_osc"):
    v = f_(kk)
    out["v7"][kk] = [float(v.mean()), float(v.std())]
out["v7"]["nrun"] = len(rows)
out["v7"]["per_run"] = rows
GE, GO, FO = f_("GammaE"), f_("Gamma_osc"), f_("f_osc")
print("v7 45-94 (%d runs): exp  Gamma_E = 1/4pi tau_E = %.1f +- %.1f Hz (rms %.4f)"
      % (len(rows), GE.mean(), GE.std(), f_("rms_exp").mean()))
print("                    osc^2 Gamma = 1/2pi tau = %.1f +- %.1f Hz, f = %.0f +- %.0f Hz (rms %.4f)"
      % (GO.mean(), GO.std(), FO.mean(), FO.std(), f_("rms_osc").mean()), flush=True)

mu, sd = Y.mean(0), Y.std(0)
m = (lag > 0) & (lag <= TFIT)
k = max(1, int(m.sum()) // 700)
pe, po = pe0, po0
w = lag <= 2e-3
for j, (fn, p, nm, col, lab) in enumerate((
        (m_exp, pe, "exponential", "C2",
         r"$\Gamma_E=1/4\pi\tau_E$ = %.0f $\pm$ %.0f Hz" % (GE.mean(), GE.std())),
        (m_osc2, po, r"squared zero-slope oscillator", "C0",
         r"$\Gamma=1/2\pi\tau$ = %.0f $\pm$ %.0f Hz, f = %.0f Hz" % (GO.mean(), GO.std(), FO.mean())))):
    ax = axs[1, j]
    for y in Y:
        ax.plot(lag[w] * 1e3, y[w], "-", color="0.82", lw=0.5)
    ax.plot(lag[w] * 1e3, mu[w], ".", ms=3.5, color="0.2", label="mean of %d runs" % len(Y))
    ax.plot(lag[w] * 1e3, fn(lag[w], *p), "-", color=col, lw=2.0, label="fit: %s" % nm)
    ax.axhline(0, color="0.6", lw=0.8)
    ax.set_xlim(0, 2.0); ax.set_ylim(-0.1, 1.08)
    ax.set_xlabel("lag (ms)", fontsize=10)
    ax.set_ylabel(r"$C_E$ / $C_E$(lag 1)", fontsize=10)
    ax.set_title("v7 45-94 combined, %s\n%s" % (nm, lab), fontsize=8.5)
    ax.legend(fontsize=7.5); ax.grid(alpha=0.3)
ax = axs[1, 2]
ax.hist(GE, bins=12, alpha=0.75, color="C2", label=r"exp: $1/4\pi\tau_E$")
ax.hist(GO, bins=12, alpha=0.75, color="C0", label=r"osc$^2$: $1/2\pi\tau$")
ax.set_xlabel(r"$\Gamma$ per run (Hz)", fontsize=10); ax.set_ylabel("runs", fontsize=10)
ax.set_title("v7 45-94: per-run linewidth from the energy ACF", fontsize=8.5)
ax.legend(fontsize=8); ax.grid(alpha=0.3)
fig.tight_layout(); fig.savefig("acf_energy_zoom.png", dpi=150)
json.dump(out, open(OUT, "w"), indent=1)
print("wrote acf_energy_zoom.png, %s  (%.1f min)" % (OUT, (time.time() - t0) / 60))
