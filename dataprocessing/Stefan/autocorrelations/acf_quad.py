# -*- coding: utf-8 -*-
"""Quadrature autocorrelation of the demodulated mechanical signal.

C_z(tau) = <dz*(t) dz(t+tau)> with z = x + iy.  A Lorentzian line of HWHM Gamma gives an
exponential ACF exp(-2 pi Gamma tau), so the fitted decay time gives Gamma = 1/(2 pi tau).
|C_z| is the single-quadrature ACF of the legacy scripts with the detuning oscillation removed;
C_xx is overlaid in grey so the oscillation stays visible.

FIT_TMAX_MS must cover the whole decay down to the floor.  Fitting only the top of the decay
lets the free offset absorb it and returns a meaninglessly long tau.

One panel per run: data, exponential fit, fitted values in the legend.
"""
import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import acf_core as A

RUNS = [("CD12_B5_F4v3.db", 380), ("CD12_B5_F4v3.db", 383), ("CD12_B5_F4v3.db", 391),
        ("CD12_B5_F4v7.db", 45), ("CD12_B5_F4v7.db", 48)]
FIT_TMAX_MS = 12.0
NLAG, NC = 4000, 3

out = {}
nr = int(np.ceil((len(RUNS) + 1) / float(NC)))
fig, axs = plt.subplots(nr, NC, figsize=(4.9 * NC, 3.7 * nr))
axs = np.atleast_1d(axs).ravel()
print("%-11s %-26s %6s %5s %8s %10s %9s %8s"
      % ("run", "experiment", "T(mK)", "brst", "tau(ms)", "Gamma(Hz)", "det(Hz)", "rms"))
for i, (db, run) in enumerate(RUNS):
    d = A.load(db, run)
    z = d["x"] + 1j * d["y"]
    C = A.acf_stack(z, d["bursts"], NLAG).mean(0)
    Cx = A.acf_stack(d["x"], d["bursts"], NLAG).mean(0).real
    lag = np.arange(NLAG) * d["dt"]
    mag = np.abs(C)
    fe = A.fit_exp(lag, mag, FIT_TMAX_MS * 1e-3)
    G = 1 / (2 * np.pi * fe["tau"])
    nph = int(np.searchsorted(lag, fe["tau"]))
    ph = np.polyfit(lag[1:nph + 1], np.unwrap(np.angle(C[1:nph + 1])), 1)[0] / (2 * np.pi)
    tag = "%s/%d" % (db.split("_F4")[1][:4].strip("."), run)
    print("%-11s %-26s %6.1f %5d %8.4f %10.1f %9.1f %8.4f"
          % (tag, d["name"][:26], d["T_mK"], len(d["bursts"]), fe["tau"] * 1e3, G, ph, fe["rms"]))
    out["%s:%d" % (db, run)] = dict(name=d["name"], T_mK=d["T_mK"], dt=d["dt"],
                                    nburst=len(d["bursts"]), tau_s=fe["tau"],
                                    Gamma_HWHM_Hz=float(G), Gamma_FWHM_Hz=float(2 * G),
                                    detuning_Hz=float(ph), rms=fe["rms"],
                                    fit_tmax_ms=FIT_TMAX_MS, white_frac=float(1 - mag[1] / mag[0]))
    a = axs[i]
    m = lag <= FIT_TMAX_MS * 1e-3
    a.plot(lag[m] * 1e3, Cx[m] * 1e12, "-", color="0.75", lw=0.8, label=r"$C_{xx}$ (1 quadrature)")
    a.plot(lag[m] * 1e3, mag[m] * 1e12, ".", ms=3, color="C0", label=r"Data $|C_z|$")
    a.plot(lag[m][1:] * 1e3, A._exp(lag[m][1:], *fe["p"]) * 1e12, "-", color="C3", lw=1.7,
           label=r"Fit $\tau=$" + "%.3f ms\n" % (fe["tau"] * 1e3) + r"$\Gamma=$"
                 + "%.0f Hz (HWHM)\nrms = %.4f" % (G, fe["rms"]))
    a.set_title("%s  %s\n%.0f mK, %d bursts" % (tag, d["name"][:28], d["T_mK"], len(d["bursts"])),
                fontsize=9)
    a.set_xlabel("Time (ms)", fontsize=11)
    a.set_ylabel(r"Auto Correlation ($\mu$V$^2$)", fontsize=11)
    a.legend(fontsize=7); a.grid(True, alpha=0.3)
    axs[-1].plot(lag[m] * 1e3, mag[m] / mag[0], "-", lw=1.0, label="%s  %.0f Hz" % (tag, G))

axs[-1].set_yscale("log"); axs[-1].set_ylim(1e-3, 2); axs[-1].set_xlim(0, 2.5)
axs[-1].set_xlabel("Time (ms)", fontsize=11)
axs[-1].set_ylabel(r"$|C_z|/|C_z(0)|$", fontsize=11)
axs[-1].set_title("all runs, normalised (log)", fontsize=9)
axs[-1].legend(fontsize=7); axs[-1].grid(True, alpha=0.3)
for a in axs[len(RUNS):-1]:
    a.axis("off")
fig.tight_layout(); fig.savefig("acf_quad.png", dpi=150)
json.dump(out, open("acf_quad.json", "w"), indent=1)
print("\nGamma = 1/(2 pi tau) is the HWHM of the corresponding Lorentzian; FWHM is twice that.")
print("wrote acf_quad.png, acf_quad.json")
