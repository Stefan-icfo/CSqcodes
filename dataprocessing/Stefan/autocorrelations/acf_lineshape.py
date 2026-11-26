# -*- coding: utf-8 -*-
"""What shape is the line?  Measured PSD against Lorentzian and Gaussian, same data as the ACF.

The ACF is flat-topped at tau = 0, which a Lorentzian cannot produce (its ACF has a cusp).  The
demod filter is 50-100 kHz (snapshot + filter_bw in the acquisition script), far too wide to be
responsible, so the shape is in the signal.  This plots the spectrum directly so the lineshape
can be read off instead of inferred from the ACF model.
"""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import acf_core as A
import acf_filter as F

RUNS = [("CD12_B5_F4v3.db", 380), ("CD12_B5_F4v7.db", 45)]
fig, axs = plt.subplots(1, 2 * len(RUNS), figsize=(5.0 * 2 * len(RUNS), 4.0))
print("%-8s %9s %9s %9s %10s %10s" % ("run", "f(Hz)", "meas/P0", "Lorentz", "Gauss", "which"))
for j, (db, run) in enumerate(RUNS):
    d = A.load(db, run)
    s = F.demod_settings(A.DB_DIR, db, run)
    z = d["x"] + 1j * d["y"] - (d["x"].mean() + 1j * d["y"].mean())
    f, P = A.psd(z, d["dt"], seg=1 << 16)
    S = np.convolve(P, np.ones(9) / 9, "same")
    P0 = S[np.argmin(np.abs(f))]
    C = np.abs(A.acf_stack(z, d["bursts"], 4000).mean(0))
    lag = np.arange(4000) * d["dt"]
    G = 1 / (2 * np.pi * A.fit_exp(lag, C, 12e-3)["tau"])          # exponential-fit HWHM
    sg = A.fit_shape(lag, C)["gauss"]["scale"]
    sf = 1 / (2 * np.pi * sg)                                      # Gaussian sigma in Hz
    lor = 1 / (1 + (f / G) ** 2)
    gau = np.exp(-0.5 * (f / sf) ** 2)
    for fq in (200, 500, 1000, 2000, 5000):
        print("%-8d %9d %9.3g %9.3g %10.3g %10s"
              % (run, fq, np.interp(fq, f, S) / P0, np.interp(fq, f, lor),
                 np.interp(fq, f, gau),
                 "between" if np.interp(fq, f, gau) < np.interp(fq, f, S) / P0
                 < np.interp(fq, f, lor) else "-"))
    for k, (lo, hi, sc) in enumerate(((-2500, 2500, "linear"), (-30000, 30000, "log"))):
        a = axs[2 * j + k]
        m = (f > lo) & (f < hi)
        a.plot(f[m] * 1e-3, S[m] / P0, "-", color="C0", lw=1.0, label="measured")
        a.plot(f[m] * 1e-3, lor[m], "--", color="C2", lw=1.4,
               label=r"Lorentz $\Gamma=%.0f$ Hz" % G)
        a.plot(f[m] * 1e-3, gau[m], "-.", color="C3", lw=1.4,
               label=r"Gauss FWHM$=%.0f$ Hz" % (2.355 * sf))
        a.axvline(F.bw_3db(s["tc"], s["order"]) * 1e-3, color="k", lw=1.0, ls=":",
                  label="demod filter %.0f kHz" % (F.bw_3db(s["tc"], s["order"]) * 1e-3))
        if sc == "log":
            a.set_yscale("log"); a.set_ylim(1e-8, 3)
        else:
            a.set_ylim(0, 1.15)
        a.set_xlabel("frequency (kHz)", fontsize=11)
        a.set_ylabel("PSD / PSD(0)", fontsize=11)
        a.set_title("run %d  %s\n%.0f mK, %s" % (run, d["name"][:22], d["T_mK"], sc), fontsize=9)
        a.legend(fontsize=7); a.grid(True, alpha=0.3)
fig.tight_layout(); fig.savefig("acf_lineshape.png", dpi=150)
print("\nwrote acf_lineshape.png")
