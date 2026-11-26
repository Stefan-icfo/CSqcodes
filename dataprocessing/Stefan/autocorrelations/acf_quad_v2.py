# -*- coding: utf-8 -*-
"""Quadrature autocorrelation, v2: the demod filter is read from the snapshot and fitted out.

v1 fits a plain exponential, which assumes the measured ACF is the mode's alone.  Here the model
is a Lorentzian of HWHM Gamma seen through the actual demod filter (order-n RC cascade, time
constant from the QCoDeS snapshot, demod channel 3 as set by the acquisition scripts):

    PSD_meas(f) = |H(f)|^2 * Lorentzian(f; Gamma)      ->      ACF = FT^-1 of that product

Gamma is found by golden search, amplitude and offset by linear least squares at each step.
Both fits are reported so the size of the filter correction is visible.
"""
import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import acf_core as A
import acf_filter as F

RUNS = [("CD12_B5_F4v3.db", 380), ("CD12_B5_F4v3.db", 383), ("CD12_B5_F4v3.db", 391),
        ("CD12_B5_F4v7.db", 45), ("CD12_B5_F4v7.db", 48)]
FIT_TMAX_MS = 12.0
NLAG, NC = 4000, 3

out = {}
nr = int(np.ceil((len(RUNS) + 1) / float(NC)))
fig, axs = plt.subplots(nr, NC, figsize=(4.9 * NC, 3.7 * nr))
axs = np.atleast_1d(axs).ravel()
print("%-11s %-22s %6s %9s %6s %9s %11s %11s %8s"
      % ("run", "experiment", "T(mK)", "tc(us)", "order", "BW(kHz)", "G_exp(Hz)",
         "G_filt(Hz)", "rms"))
for i, (db, run) in enumerate(RUNS):
    d = A.load(db, run)
    s = F.demod_settings(A.DB_DIR, db, run)
    z = d["x"] + 1j * d["y"]
    C = np.abs(A.acf_stack(z, d["bursts"], NLAG).mean(0))
    lag = np.arange(NLAG) * d["dt"]
    fe = A.fit_exp(lag, C, FIT_TMAX_MS * 1e-3)
    G_exp = 1 / (2 * np.pi * fe["tau"])
    ff = F.fit_gamma(lag, C, FIT_TMAX_MS * 1e-3, d["dt"], s["tc"], s["order"])
    bw = F.bw_3db(s["tc"], s["order"])
    tag = "%s/%d" % (db.split("_F4")[1][:4].strip("."), run)
    print("%-11s %-22s %6.1f %9.3f %6d %9.1f %11.1f %11.1f %8.4f"
          % (tag, d["name"][:22], d["T_mK"], s["tc"] * 1e6, s["order"], bw * 1e-3,
             G_exp, ff["gamma"], ff["rms"]))
    out["%s:%d" % (db, run)] = dict(name=d["name"], T_mK=d["T_mK"], dt=d["dt"],
                                    demod_ch=s["ch"], tc_s=s["tc"], order=s["order"],
                                    sinc=s["sinc"], demod_rate_Hz=s["rate"],
                                    filter_BW_Hz=float(bw), Gamma_exp_Hz=float(G_exp),
                                    Gamma_filtered_Hz=ff["gamma"], rms_filtered=ff["rms"],
                                    rms_exp=fe["rms"], tau_exp_s=fe["tau"],
                                    fit_tmax_ms=FIT_TMAX_MS)
    a = axs[i]
    m = lag <= FIT_TMAX_MS * 1e-3
    x = lag[m][1:]
    mod = ff["amp"] * F.model_acf(int(m.sum()), d["dt"], ff["gamma"], s["tc"], s["order"])[1:] \
        + ff["off"]
    a.plot(lag[m] * 1e3, C[m] * 1e12, ".", ms=3, color="C0", label=r"Data $|C_z|$")
    a.plot(x * 1e3, A._exp(x, *fe["p"]) * 1e12, "--", color="C2", lw=2.6, zorder=5,
           label=r"Exp: $\Gamma=$" + "%.0f Hz\nrms = %.4f" % (G_exp, fe["rms"]))
    a.plot(x * 1e3, mod * 1e12, "-", color="C3", lw=4.0, alpha=0.45, zorder=4,
           label=r"Lorentz $\otimes$ filter" + "\n" + r"$\Gamma=$" + "%.0f Hz (HWHM)\nrms = %.4f"
                 % (ff["gamma"], ff["rms"]))
    a.set_title("%s  %s\n%.0f mK   filter %.0f kHz (tc %.2f $\mu$s, order %d)"
                % (tag, d["name"][:24], d["T_mK"], bw * 1e-3, s["tc"] * 1e6, s["order"]),
                fontsize=8.5)
    a.set_xlabel("Time (ms)", fontsize=11)
    a.set_ylabel(r"Auto Correlation ($\mu$V$^2$)", fontsize=11)
    a.legend(fontsize=7); a.grid(True, alpha=0.3)
    axs[-1].plot(lag[m] * 1e3, C[m] / C[0], "-", lw=1.0,
                 label="%s  %.0f Hz" % (tag, ff["gamma"]))

axs[-1].set_yscale("log"); axs[-1].set_ylim(1e-3, 2); axs[-1].set_xlim(0, 2.5)
axs[-1].set_xlabel("Time (ms)", fontsize=11)
axs[-1].set_ylabel(r"$|C_z|/|C_z(0)|$", fontsize=11)
axs[-1].set_title("all runs, normalised (log)", fontsize=9)
axs[-1].legend(fontsize=7); axs[-1].grid(True, alpha=0.3)
for a in axs[len(RUNS):-1]:
    a.axis("off")
fig.tight_layout(); fig.savefig("acf_quad_v2.png", dpi=150)
json.dump(out, open("acf_quad_v2.json", "w"), indent=1)
print("\nG_exp is the v1 number (no filter); G_filt deconvolves the demod response.")
print("wrote acf_quad_v2.png, acf_quad_v2.json")
