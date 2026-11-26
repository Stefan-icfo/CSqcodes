# -*- coding: utf-8 -*-
"""v8 autocorr runs, one per configuration: quadrature ACF with exponential fit, and the spectrum."""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import acf_core as A

DB = "CD12_B5_F4v8.db"
RUNS = [(1170, "demod 1.25 MHz, gates A"), (1472, "demod 143.75 MHz"), (1793, "demod 1.25 MHz, gates B"),
        (1808, "demod 140.585 MHz = osc0"), (1854, "noisy_construction"), (1857, "noisy_construction")]
fig, axs = plt.subplots(4, 3, figsize=(15, 13))
for i, (run, lab) in enumerate(RUNS):
    d = A.load(DB, run, maxsamp=1200000)
    z = d["x"] + 1j * d["y"]
    Cz = np.abs(A.acf_stack(z, d["bursts"], 1500).mean(0))
    lag = np.arange(1500) * d["dt"]
    f = A.fit_exp(lag, Cz, 12e-3)
    a = axs[2 * (i // 3), i % 3]
    w = lag <= 0.5e-3
    a.plot(lag[w] * 1e3, Cz[w] / Cz[0], ".", ms=4, color="C0", label=r"$|C_z|$")
    a.plot(lag[w][1:] * 1e3, A._exp(lag[w][1:], *f["p"]) / Cz[0], "-", color="C3",
           label=r"exp: $\tau$=%.4f ms, $\Gamma$=%.0f Hz, rms %.4f" % (f["tau"] * 1e3, 1 / (2 * np.pi * f["tau"]), f["rms"]))
    a.set_title("v8/%d  %s  %.0f mK" % (run, lab, d["T_mK"]), fontsize=10)
    a.set_xlabel("lag (ms)"); a.set_ylabel(r"$|C_z|$ (norm.)"); a.legend(fontsize=8); a.grid(alpha=0.3)
    fr, P = A.psd(z - z.mean(), d["dt"])
    a = axs[2 * (i // 3) + 1, i % 3]
    m = np.abs(fr) <= 20e3
    a.semilogy(fr[m] / 1e3, P[m], lw=0.6)
    for k in (-1, 1):
        a.axvline(k * 13732.91 / 2e3, color="0.5", ls=":", lw=1)
    a.set_title("v8/%d spectrum (dotted: demod-4 Nyquist)" % run, fontsize=10)
    a.set_xlabel("frequency (kHz)"); a.set_ylabel("PSD"); a.grid(alpha=0.3)
fig.tight_layout(); fig.savefig("acf_v8_look.png", dpi=110)
print("wrote acf_v8_look.png")
