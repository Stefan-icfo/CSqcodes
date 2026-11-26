# -*- coding: utf-8 -*-
"""Energy autocorrelation of the demodulated mechanical signal.

C_E(tau) = <dE(t) dE(t+tau)> with E = x^2 + y^2.  Additive detector noise enters C_E at lag 0
only.  For an exponential field correlation the energy correlates twice as fast, so
tau_E = tau_quad/2 and Gamma = 1/(4 pi tau_E) -- an independent route to the same linewidth.

Also reported: C_E(0)/C_z(0)^2, which is 1 for thermal (exponentially distributed) energy, and
the residual C_E - |C_z|^2, which vanishes for a Gaussian field.  The residual here oscillates;
its frequency is fitted and printed.
"""
import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import acf_core as A

RUNS = [("CD12_B5_F4v3.db", 380), ("CD12_B5_F4v3.db", 383), ("CD12_B5_F4v3.db", 391),
        ("CD12_B5_F4v7.db", 45), ("CD12_B5_F4v7.db", 48)]
FIT_TMAX_MS = 12.0
NLAG, NC = 4000, 3

out = {}
nr = int(np.ceil((len(RUNS) + 1) / float(NC)))
fig, axs = plt.subplots(nr, NC, figsize=(4.9 * NC, 3.7 * nr))
axs = np.atleast_1d(axs).ravel()
print("%-11s %-24s %6s %9s %9s %10s %8s %9s %9s"
      % ("run", "experiment", "T(mK)", "tau_E(ms)", "tau_q(ms)", "Gamma(Hz)", "ratio",
         "CE0/Ez2", "f_res(Hz)"))
for i, (db, run) in enumerate(RUNS):
    d = A.load(db, run)
    z = d["x"] + 1j * d["y"]
    E = d["x"] ** 2 + d["y"] ** 2
    CE = A.acf_stack(E, d["bursts"], NLAG).mean(0).real
    Cz = np.abs(A.acf_stack(z, d["bursts"], NLAG).mean(0))
    lag = np.arange(NLAG) * d["dt"]
    fE = A.fit_exp(lag, CE, FIT_TMAX_MS * 1e-3)
    fq = A.fit_exp(lag, Cz, FIT_TMAX_MS * 1e-3)
    G = 1 / (4 * np.pi * fE["tau"])
    nz = Cz[0] ** 2
    res = (CE - Cz ** 2) / nz
    m = (lag > 0) & (lag <= 3e-3)
    fr = np.nan
    try:
        fn = lambda t, a, f, ph, c: a * np.cos(2 * np.pi * f * t + ph) + c
        pr, _ = curve_fit(fn, lag[m], res[m], p0=(0.1, 1716.0, 0.0, 0.0), maxfev=60000)
        fr = abs(pr[1])
    except Exception:
        pass
    tag = "%s/%d" % (db.split("_F4")[1][:4].strip("."), run)
    print("%-11s %-24s %6.1f %9.4f %9.4f %10.1f %8.4f %9.3f %9.1f"
          % (tag, d["name"][:24], d["T_mK"], fE["tau"] * 1e3, fq["tau"] * 1e3, G,
             fE["tau"] / fq["tau"], CE[0] / nz, fr))
    out["%s:%d" % (db, run)] = dict(name=d["name"], T_mK=d["T_mK"], nburst=len(d["bursts"]),
                                    tau_E_s=fE["tau"], tau_quad_s=fq["tau"],
                                    Gamma_HWHM_Hz=float(G), tau_ratio=fE["tau"] / fq["tau"],
                                    CE0_over_Ez2=float(CE[0] / nz), rms=fE["rms"],
                                    residual_osc_Hz=float(fr), fit_tmax_ms=FIT_TMAX_MS)
    a = axs[i]
    w = lag <= 3e-3
    a.plot(lag[w] * 1e3, CE[w] / nz, ".", ms=3, color="C0", label=r"Data $C_E$")
    a.plot(lag[w] * 1e3, (Cz[w] / Cz[0]) ** 2, "-", color="k", lw=1.0, label=r"$|C_z|^2$")
    x = lag[(lag > 0) & w]
    a.plot(x * 1e3, A._exp(x, *fE["p"]) / nz, "-", color="C3", lw=1.7,
           label=r"Fit $\tau_E=$" + "%.3f ms\n" % (fE["tau"] * 1e3) + r"$\Gamma=$"
                 + "%.0f Hz (HWHM)\nrms = %.4f" % (G, fE["rms"]))
    a.set_title("%s  %s\n%.0f mK   $\\tau_E/\\tau_q$ = %.3f (expect 0.5)"
                % (tag, d["name"][:26], d["T_mK"], fE["tau"] / fq["tau"]), fontsize=9)
    a.set_xlabel("Time (ms)", fontsize=11)
    a.set_ylabel(r"$C_E(\tau)/C_z(0)^2$", fontsize=11)
    a.legend(fontsize=7); a.grid(True, alpha=0.3)
    axs[-1].plot(lag[w] * 1e3, res[w], "-", lw=1.0, label="%s  %.0f Hz" % (tag, fr))

axs[-1].set_xlim(0, 3.0)
axs[-1].set_xlabel("Time (ms)", fontsize=11)
axs[-1].set_ylabel(r"$[C_E-|C_z|^2]/C_z(0)^2$", fontsize=11)
axs[-1].set_title("residual and its fitted frequency", fontsize=9)
axs[-1].legend(fontsize=7); axs[-1].grid(True, alpha=0.3)
for a in axs[len(RUNS):-1]:
    a.axis("off")
fig.tight_layout(); fig.savefig("acf_energy.png", dpi=150)
json.dump(out, open("acf_energy.json", "w"), indent=1)
print("\nGamma here = 1/(4 pi tau_E): the energy decorrelates at twice the field rate.")
print("wrote acf_energy.png, acf_energy.json")
