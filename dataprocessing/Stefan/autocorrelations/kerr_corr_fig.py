# -*- coding: utf-8 -*-
"""Figure and summary for the energy-frequency (model-free Kerr) test: kerr_corr.png, kerr_corr.json."""
import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import kerr_corr_fit as F, kerr_corr_core as Q

GE = 1036.0                                                      # group C energy decay (acf_v8_signal.json)
tau, xs, gs, es, fe, ne, p = F.data_curves("C")
nh, gl, us = p["nh"], p["g"], tau * 1e6
A, dA = F.fit(tau, xs, gs, gl, 1025.0)[:2]
R = F.fit(*F.sim("C", 400.0)[:3], gl, 1025.0)[0] / 400.0
K, dK = A / R / nh, dA / R / nh
SIMS = [(0.0, "K = 0", "0.5", "-"), (K, "K = %+.0f (fit)" % K, "C3", "-"), (79.0, "K = +79 (K$^+$ sat. #9)", "C0", "--"),
        (-82.4, "K = $-$82 (K$_{th}$ #9)", "C1", "--"), (-140.0, "K = $-$140 (K$^-$ sat. #9)", "C4", ":")]

fig, ax = plt.subplots(2, 2, figsize=(11, 8.6))
a = ax[0, 0]
m = us <= 200
a.errorbar(us[m], xs.mean(0)[m], xs.std(0)[m] / np.sqrt(len(xs)), fmt="o", ms=3.5, color="k", label="data", zorder=5)
for k, lab, c, ls in SIMS:
    ts, x = F.sim("C", round(k * nh, 1))[:2]
    a.plot(ts[m] * 1e6, x.mean(0)[m], ls, color=c, lw=1.6, label="simulated, " + lab)
a.axhline(0, color="0.7", lw=0.8)
a.set(xlabel=r"$\tau$ ($\mu$s)", ylabel=r"Im $X(\tau)/\varepsilon^2$",
      title="group C (v8 1808-1811, #9 gates, same day), %.0f mK\nenergy-frequency cumulant" % p["T"])
a.legend(fontsize=7.5, loc="upper right")

a = ax[0, 1]
xc = 0.5 * (Q.EB[1:] + Q.EB[:-1])
def fmean(fe, ne):
    w = ne.sum(0)
    mu = (fe * ne).sum(0) / np.maximum(w, 1)
    return np.where(w > 2000, mu - (fe * ne).sum() / w.sum(), np.nan), fe.std(0) / np.sqrt(len(fe))
mu, se = fmean(fe, ne)
a.errorbar(xc, mu, se, fmt="o", ms=4, color="k", label="data", zorder=5)
for k, lab, c, ls in SIMS[:3]:
    o = F.sim("C", round(k * nh, 1))
    a.plot(xc, fmean(o[4], o[5])[0], ls, color=c, lw=1.6, label="simulated, " + lab)
a.axhline(0, color="0.7", lw=0.8)
a.set(xlabel=r"$E/\langle E\rangle$ (band energy)", ylabel=r"$\langle f\,|\,E\rangle-\langle f\rangle$ (Hz)",
      title="instantaneous frequency vs instantaneous energy\n(lag %d sample, %.1f $\\mu$s), group C, %.0f mK"
            % (int(F.D["C_1808_m0"]), p["dt"] * 1e6, p["T"]))
a.legend(fontsize=7.5)

a = ax[1, 0]
r = xs.mean(0) / gs.mean(0)
mm = (us > 0) & (us <= 100)
a.plot(us[mm], r[mm], "o", ms=4, color="k", label="group C, %.0f mK" % p["T"])
a.plot(us[mm], A * (1 - np.exp(-4 * np.pi * GE * tau[mm])) / GE, "-", color="C3",
       label=r"Kerr: $\propto 1-e^{-2\Gamma_E\tau}$, $\Gamma_E$ = %.2f kHz (energy ACF)" % (GE / 1e3))
for key, c in (("v23_1", "C2"), ("v23_7", "C9")):
    t2, x2, g2, _, _, _, p2 = F.data_curves(key)
    r2 = x2.mean(0) / g2.mean(0)
    k2 = (t2 > 0) & (t2 <= 300e-6)
    a.plot(t2[k2] * 1e6, r2[k2], "s", ms=3, color=c, label="v23 step %s (175 mK, other gates)" % key[-1])
a.set(xlabel=r"$\tau$ ($\mu$s)", ylabel=r"Im $X/(\varepsilon^2|g_1|)$", xlim=(0, 300),
      title="time dependence: Kerr saturates at the energy decay,\na slow gain-frequency drift grows linearly")
a.legend(fontsize=7.5, loc="upper left")

a = ax[1, 1]
def psd(key):
    q = F.setpar(key)
    P = [F.D["%s_%d_P" % (key, r)] for r in q["runs"]]
    n = max(set(map(len, P)), key=[len(v) for v in P].count)
    f = [F.D["%s_%d_f" % (key, r)] for r in q["runs"] if len(F.D["%s_%d_P" % (key, r)]) == n][0]
    return f, np.mean([v for v in P if len(v) == n], 0), q
fa, Pa, qa = psd("A")
fb, Pb, qb = psd("A_bg")
k = np.abs(fa) < 5e3
sc = np.median(Pa[k] / np.interp(fa[k], fb, Pb))
a.semilogy(fa[k] / 1e3, Pa[k], "-", color="k", lw=1.2, label="v3 380-385, demod 137.99 MHz (group A gates)")
a.semilogy(fb[np.abs(fb) < 5e3] / 1e3, sc * Pb[np.abs(fb) < 5e3], "--", color="C1", lw=1.2,
           label="v3 388-391, demod 130 MHz, $\\times$%.2f" % sc)
KA = F.fit(*F.data_curves("A")[:3], qa["g"], qa["g"])[:2]
KB = F.fit(*F.data_curves("A_bg")[:3], qa["g"], qa["g"])[:2]
RA = F.fit(*F.sim("A", 86.0)[:3], qa["g"], qa["g"])[0] / 86.0
a.text(0.03, 0.04, "K from X: %.2f $\\pm$ %.2f Hz (signal), %.2f $\\pm$ %.2f Hz (130 MHz)\nclaimed for group A: 469-2796 Hz"
       % (KA[0] / RA / qa["nh"], KA[1] / RA / qa["nh"], KB[0] / RA / qa["nh"], KB[1] / RA / qa["nh"]), transform=a.transAxes, fontsize=8)
a.set(xlabel="offset from demod frequency (kHz)", ylabel=r"PSD (V$^2$/Hz)", ylim=(1e-18, 3e-11),
      title="group A traces, %.0f mK: signal runs and\n130 MHz background have the same spectrum" % qa["T"])
a.legend(fontsize=7.5, loc="upper right")
fig.tight_layout()
fig.savefig("kerr_corr.png", dpi=150)

out = dict(C=dict(K=K, dK_stat=dK, A=A, dA=dA, response=R, nbar_half=nh, G_L=gl, T_mK=p["T"], nburst=len(xs)),
           A=dict(K=KA[0] / RA / qa["nh"], dK=KA[1] / RA / qa["nh"], response=RA, bg_K=KB[0] / RA / qa["nh"],
                  bg_dK=KB[1] / RA / qa["nh"], psd_signal_over_bg=sc))
json.dump(out, open("kerr_corr.json", "w"), indent=1)
print(json.dumps(out, indent=1))
