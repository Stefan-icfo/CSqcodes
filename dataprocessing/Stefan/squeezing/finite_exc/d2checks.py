"""Handoff Sec. 6 checks of d2model before any fit (n_T = 1 units, kHz): (1) undriven, K = K2 = 0: <|a|^2> = 1, spectrum integrates to the
fluctuation variance, Lorentzian HWHM = gamma; (2) sign: hardening, resonantly driven, small fluctuations -> stronger sideband above the
drive; (3) local limit: simulated spectrum at small noise vs the linearised full-Jacobian spectrum and Eq. 13, with K2 != 0; (4) orbit
Fourier: Parseval and vanishing harmonics for small orbits; (5) weak anharmonicity, undriven: Lorentzian shifted by 2 k1 (Hartree);
(6) convergence in dt, predictor-corrector and seed, in the regime of the data (k1 ~ 20 kHz, n_s ~ 0.1). usage: python d2checks.py
-> out_v1/checks.json, checks.png"""
import os, json, time, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import d2model as D

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out_v1"); res = {}; fig, ax = plt.subplots(2, 3, figsize=(16, 8.5)); ax = ax.flat
lor = lambda x, A, x0, g: A / np.pi * g / ((x - x0) ** 2 + g * g)

# (1) normalisation
t0 = time.time(); s = D.simulate(0.0, 0.0, 0.0, 0.3, 0.0, ntraj=500); dt_run = time.time() - t0
x = s["f"] / 1e3; integ = np.sum(s["S"]) * (s["f"][1] - s["f"][0]); m = np.abs(x) < 5
p, _ = curve_fit(lor, x[m], s["S"][m] * 1e3, p0=[1, 0, 0.3])
res["1_norm"] = dict(n2=s["n2"], integral=float(integ), var=s["var"], hwhm=float(p[2]), centre=float(p[1]), runtime_s=dt_run)
a = ax[0]; a.semilogy(x, s["S"] * 1e3, color="0.5", lw=0.6, label="simulated"); a.semilogy(x, lor(x, 1, 0, 0.3), "k--", lw=1, label="Lorentzian, HWHM 0.3 kHz")
a.set(xlim=(-5, 5), ylim=(1e-3, 3), xlabel="x (kHz)", ylabel="S (per kHz)", title="(1) undriven, K = K2 = 0: <|a|^2> = %.3f, integral %.3f, HWHM %.3f" % (s["n2"], integ, p[2]))
a.legend(fontsize=7); a.title.set_fontsize(8)
print("(1)", res["1_norm"], flush=True)

# (2)+(3) small fluctuations: n_s >> 1 (n_T = 1): k1 = 0.05 kHz per n_T, drive so that n_s ~ 60; with and without K2
for j, (k2, lab) in enumerate(((0.0, "K2 = 0"), (0.0008, "K2 > 0"))):
    k1, g, dl = 0.05, 0.1, 0.0
    e = np.sqrt(60 * (g ** 2 + (k1 * 60 + k2 * 3600 - dl) ** 2)); fp = D.fixed_points(dl, k1, k2, g, e)[0]
    s = D.simulate(dl, k1, k2, g, e, ntraj=400, T_rec=0.1136, dt=2e-6); x = s["f"] / 1e3
    LL = D.local_limit(fp["n"], dl, k1, k2); xs = np.linspace(-15, 15, 6001); SL = D.linear_spectrum(xs, dl, k1, k2, g, e, fp)
    ip, im = np.argmax(np.where(x > 0.5, s["S"], 0)), np.argmax(np.where(x < -0.5, s["S"], 0))
    ipl, iml = np.argmax(np.where(xs > 0.5, SL, 0)), np.argmax(np.where(xs < -0.5, SL, 0))
    Ap = s["S"][(x > 0.5) & (x < 15)].sum(); Am = s["S"][(x < -0.5) & (x > -15)].sum(); ApL = SL[(xs > 0.5)].sum(); AmL = SL[(xs < -0.5)].sum()
    res["2_3_%d" % j] = dict(k2=k2, n_s=fp["n"], sim_peaks=[float(x[ip]), float(x[im])], lin_peaks=[float(xs[ipl]), float(xs[iml])], eq13_wj=float(LL["wj"]),
                             R_sim=float(Ap / Am), R_lin=float(ApL / AmL), R_eq13=float(LL["R"]), strong_side="upper" if Ap > Am else "lower")
    a = ax[1 + j]; a.semilogy(x, s["S"] * 1e3, color="0.5", lw=0.6, label="simulated"); a.semilogy(xs, SL * 1e3, "C3", lw=1, label="linearised (full Jacobian)")
    for sg in (1, -1):
        a.axvline(sg * LL["wj"], color="k", ls=":", lw=0.8)
    a.set(xlim=(-15, 15), ylim=(1e-4, None), xlabel="x (kHz)", title="(2,3) %s, n_s = %.0f: peaks sim %+.2f/%+.2f, lin %+.2f/%+.2f, Eq.13 %.2f\nR sim %.2f, lin %.2f, Eq.13 %.2f" % (
        lab, fp["n"], x[ip], x[im], xs[ipl], xs[iml], LL["wj"], Ap / Am, ApL / AmL, LL["R"])); a.title.set_fontsize(8); a.legend(fontsize=7)
    print("(2,3)", res["2_3_%d" % j], flush=True)

# (4) orbit Fourier: around the fixed point of a driven state, growing orbits
k1, k2, dl, g = 20.0, 0.0, 0.1, 0.3; e = 1.0; fp = D.fixed_points(dl, k1, k2, g, e); c0 = D.fixed_points(dl, k1, k2, 1e-6, e)[0]["a"]
orb = []
for r_ in (0.01, 0.03, 0.1, 0.2, 0.35):
    o = D.orbit(dl, k1, k2, e, c0 + r_ * abs(c0) + 0j, c0)
    if o:
        orb.append(dict(r=r_, nu=o["nu_kHz"], parseval=o["parseval"], dH=o["dH"], closure=o["closure"], P=o["P"]))
res["4_orbits"] = [dict(r=o["r"], nu=o["nu"], parseval=o["parseval"], dH=o["dH"], closure=o["closure"], ratio2=o["P"][2] / o["P"][1], ratio_m1=o["P"][-1] / o["P"][1]) for o in orb]
a = ax[3]
for mm, c in ((-1, "C0"), (2, "C3"), (-2, "C2"), (3, "C1")):
    a.semilogy([o["r"] for o in orb], [o["P"][mm] / o["P"][1] for o in orb], "o-", color=c, label="|c_%+d|^2 / |c_+1|^2" % mm)
a.set(xlabel="orbit start offset / |a_s|", title="(4) orbit harmonics (k1 20, e 1, delta 0.1); Parseval %s" % ", ".join("%.4f" % o["parseval"] for o in orb))
a.title.set_fontsize(8); a.legend(fontsize=7)
print("(4)", res["4_orbits"], flush=True)

# (5) weak anharmonicity, undriven: k1 << gamma
s = D.simulate(0.0, 0.03, 0.0, 0.3, 0.0, ntraj=500); x = s["f"] / 1e3; m = np.abs(x) < 5
p, _ = curve_fit(lor, x[m], s["S"][m] * 1e3, p0=[1, 0.06, 0.3])
res["5_weak"] = dict(centre=float(p[1]), expected=2 * 0.03, hwhm=float(p[2]))
a = ax[4]; a.plot(x, s["S"] * 1e3, color="0.5", lw=0.6); a.plot(x, lor(x, *p), "k--", lw=1)
a.set(xlim=(-2, 2), xlabel="x (kHz)", title="(5) undriven, k1 = 0.03 << gamma = 0.3: centre %+.3f (Hartree 2 k1 = %+.3f), HWHM %.3f" % (p[1], 0.06, p[2]))
a.title.set_fontsize(8)
print("(5)", res["5_weak"], flush=True)

# (6) convergence in the data regime
k1, k2, dl, g, e = 20.0, 0.0, 0.1, 0.3, 0.45; xb = np.arange(-30, 30, 0.0704)
conv = {}
for nm, kw in (("dt2_pc", dict(dt=2e-6)), ("dt1_pc", dict(dt=1e-6, T_rec=0.1136)), ("dt4_pc", dict(dt=4e-6)), ("dt2_nopc", dict(dt=2e-6, pc=False)),
               ("dt2_pc_seed1", dict(dt=2e-6, seed=1))):
    t0 = time.time(); s = D.simulate(dl, k1, k2, g, e, ntraj=500, **kw); conv[nm] = dict(S=D.to_bins(s, xb, 70.4), mean=s["mean"], n2=s["n2"], t=time.time() - t0)
    print("(6) %s: |<a>|^2 %.4f <|a|^2> %.4f  %.1f s" % (nm, abs(s["mean"]) ** 2, s["n2"], conv[nm]["t"]), flush=True)
ref = conv["dt1_pc"]["S"]; band = np.abs(xb) < 20
res["6_conv"] = {nm: dict(rms_rel_vs_dt1=float(np.sqrt(np.mean(((c["S"] - ref)[band] / ref[band]) ** 2))), coh=abs(c["mean"]) ** 2, n2=c["n2"], runtime_s=c["t"]) for nm, c in conv.items()}
res["6_conv"]["seed_rms"] = float(np.sqrt(np.mean(((conv["dt2_pc_seed1"]["S"] - conv["dt2_pc"]["S"])[band] / conv["dt2_pc"]["S"][band]) ** 2)) / np.sqrt(2))
a = ax[5]
for nm, c in conv.items():
    a.semilogy(xb, c["S"] * 1e3, lw=0.7, label=nm)
a.set(xlim=(-20, 30), xlabel="x (kHz)", title="(6) k1 20, gamma 0.3, delta 0.1, e 0.45: rms vs dt = 1 us: " + ", ".join(
    "%s %.3f" % (k, v["rms_rel_vs_dt1"]) for k, v in res["6_conv"].items() if isinstance(v, dict)) + "; seed %.3f" % res["6_conv"]["seed_rms"])
a.title.set_fontsize(7); a.legend(fontsize=7)
print("(6)", {k: (v if not isinstance(v, dict) else {kk: vv for kk, vv in v.items()}) for k, v in res["6_conv"].items()}, flush=True)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "checks.png"), dpi=110); plt.close(fig)
json.dump(res, open(os.path.join(OUT, "checks.json"), "w"), indent=1, default=lambda o: str(o) if isinstance(o, complex) else float(o))
