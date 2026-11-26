# -*- coding: utf-8 -*-
"""Why the damped cosine reproduces both the flat top and the 1 ms null.

With the fitted phase phi ~ -1.06 rad the cosine RISES from cos(phi) = 0.50 towards 1 at
t = -phi/(2 pi f) while the exponential falls, so their product is flat-topped; the cosine then
crosses zero at t = (pi/2 - phi)/(2 pi f), which lands on the observed null.  A Gaussian
reproduces the flat top but has no zero crossing at all.
"""
import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import acf_core as A

DB, RUN, NLAG, TMAX = "CD12_B5_F4v7.db", 45, 4000, 2.5e-3
S = json.load(open("acf_shapes.json"))["v7.d/45"]
tau, f, ph = S["dcos"]["tau_ms"] * 1e-3, S["dcos"]["f_Hz"], S["dcos"]["phase"]
sig = S["gauss"]["sigma_ms"] * 1e-3
tau_e = S["exp"]["tau_ms"] * 1e-3

d = A.load_fast(DB, RUN, maxsamp=1200000)
Cz = A.acf_stack(d["x"] + 1j * d["y"], d["bursts"], NLAG).mean(0).real
lag = np.arange(NLAG) * d["dt"]
m = lag <= TMAX
t, y = lag[m], Cz[m]
A0 = y[1] / (np.exp(-lag[1] / tau) * np.cos(2 * np.pi * f * lag[1] + ph))

fig, ax = plt.subplots(1, 2, figsize=(12.5, 4.4))
a = ax[0]
env = A0 * np.exp(-t / tau)
cos = np.cos(2 * np.pi * f * t + ph)
a.plot(t * 1e3, env * 1e12, "-", color="C1", lw=1.4, label=r"envelope $e^{-t/\tau}$")
a.plot(t * 1e3, -env * 1e12, "-", color="C1", lw=1.4)
a.plot(t * 1e3, env * cos * 1e12, "-", color="C0", lw=2.0, label="product = damped cosine")
a.plot(t * 1e3, y * 1e12, ".", ms=2.5, color="0.35", label=r"data, Re $C_z$")
tz = (np.pi / 2 - ph) / (2 * np.pi * f)
tp = -ph / (2 * np.pi * f)
a.axvline(tz * 1e3, color="C3", ls=":", lw=1.6)
a.axvline(tp * 1e3, color="C2", ls=":", lw=1.4)
a.annotate("cosine peaks\nt = %.2f ms" % (tp * 1e3), (tp * 1e3, 0.72 * y.max() * 1e12),
           fontsize=8, color="C2", ha="left")
a.annotate("zero crossing\nt = %.2f ms" % (tz * 1e3), (tz * 1e3, 0.35 * y.max() * 1e12),
           fontsize=8, color="C3", ha="left")
a.axhline(0, color="0.7", lw=0.8)
a.set_xlabel("lag (ms)", fontsize=11); a.set_ylabel(r"Re $C_z$ ($\mu$V$^2$)", fontsize=11)
a.set_title(r"$\tau$ = %.3f ms, $f$ = %.0f Hz, $\varphi$ = %.2f rad" % (tau * 1e3, f, ph),
            fontsize=10)
a.legend(fontsize=8); a.grid(alpha=0.3)

a = ax[1]
nrm = y[1]
a.plot(t * 1e3, y / nrm, ".", ms=3, color="0.35", label="data")
a.plot(t * 1e3, A0 * np.exp(-t / tau) * np.cos(2 * np.pi * f * t + ph) / nrm, "-",
       color="C0", lw=1.8, label="damped cosine (rms %.4f)" % S["dcos"]["rms"])
a.plot(t * 1e3, np.exp(-0.5 * (t / sig) ** 2), "-", color="C4", lw=1.6,
       label="Gaussian (rms %.4f)" % S["gauss"]["rms"])
a.plot(t * 1e3, np.exp(-t / tau_e), "--", color="C2", lw=1.4,
       label="exponential (rms %.4f)" % S["exp"]["rms"])
a.axhline(0, color="0.7", lw=0.8)
a.set_ylim(-0.08, 1.08)
a.set_xlabel("lag (ms)", fontsize=11); a.set_ylabel(r"Re $C_z$ (normalised)", fontsize=11)
a.set_title("only the damped cosine crosses zero", fontsize=10)
a.legend(fontsize=8); a.grid(alpha=0.3)
fig.tight_layout(); fig.savefig("acf_dcos_explain.png", dpi=150)
print("zero crossing predicted at %.3f ms; cosine peak at %.3f ms" % (tz * 1e3, tp * 1e3))
print("wrote acf_dcos_explain.png")
