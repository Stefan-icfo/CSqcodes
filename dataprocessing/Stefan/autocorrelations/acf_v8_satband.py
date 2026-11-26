# -*- coding: utf-8 -*-
"""Squeezing test in the satellite band, v8 27kk (runs 1858-1861, 37.5 mV drive, 135 mK).

Complex spectra of driven (coherent response removed) and undriven segments; Lorentzian fit of the
+omega_j satellite, bound on a broad -omega_j partner; then z restricted to |f| = omega_j +- HB, undriven
floor subtracted per quadrature, axes referenced to the drive: v_par / v_perp of the fluctuations
about the driven state.  [H]: I-/I+ = tanh^2 phi, variance ratio exp(4 phi).
"""
import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import acf_core as A

DB, RUNS = "CD12_B5_F4v8.db", (1858, 1859, 1860, 1861)
SMOOTH_MS, TRIM, SEGN, WJ = 20.0, 0.30, 1 << 14, 29.70e3
VARIANTS = [("+-1.2 kHz, -29.71 kHz line removed", 1.2e3, [-29.71e3], False),
            ("+-1.2 kHz, also +-30.0 kHz and spikes", 1.2e3, [-29.71e3, 30.0e3, -30.0e3], True),
            ("+-0.6 kHz, also +-30.0 kHz and spikes", 0.6e3, [-29.71e3, 30.0e3, -30.0e3], True)]


def segments(d):
    z = d["x"] + 1j * d["y"]
    n = max(1, int(SMOOTH_MS * 1e-3 / d["dt"]))
    a = np.convolve(np.abs(z), np.ones(n) / n, "same")
    hi = a > 0.5 * (np.percentile(a, 5) + np.percentile(a, 95))
    e = np.flatnonzero(np.diff(hi.astype(int)) != 0) + 1
    out = {"driven": [], "undriven": []}
    for s, t in zip(np.r_[0, e], np.r_[e, len(z)]):
        w = int((t - s) * TRIM)
        if t - s >= 5000 and t - s - 2 * w >= 2000:
            out["driven" if hi[(s + t) // 2] else "undriven"].append(z[s + w:t - w])
    return out


def bp(z, dt, hb, kill, spikes):
    F, f = np.fft.fft(z), np.fft.fftfreq(len(z), dt)
    F[np.abs(np.abs(f) - WJ) > hb] = 0
    for fk in kill:
        F[np.abs(f - fk) < 30] = 0
    if spikes:
        P = np.abs(F) ** 2
        F[P > 8 * np.median(P[P > 0])] = 0
    return np.fft.ifft(F)


segs, Pd, Pu = [], 0, 0
for run in RUNS:
    d = A.load_fast(DB, run, maxsamp=2000000)
    s = segments(d)
    segs.append((d["dt"], s))
    for z in s["driven"]:
        f, p = A.psd(z - z.mean(), d["dt"], SEGN); Pd = Pd + p
    for z in s["undriven"]:
        f, p = A.psd(z - z.mean(), d["dt"], SEGN); Pu = Pu + p
    print("run", run, flush=True)
df = f[1] - f[0]
fl = np.median(Pu[np.abs(f) > 45e3])
Pd, Pu = Pd / fl, Pu / fl
x = Pd - Pu
L = lambda f, a, f0, g, b, s: a / (1 + ((f - f0) / g) ** 2) + b + s * (f - f0)
m = (f > 25e3) & (f < 34e3)
ps, cs = curve_fit(L, f[m], x[m], p0=(1.0, WJ, 400, 0, 0), maxfev=20000)
m0 = np.abs(f) < 2e3
mode_area = (Pu[m0] - np.median(Pu[(np.abs(f) > 1.5e3) & (np.abs(f) < 3e3)])).sum() * df
pu, _ = curve_fit(lambda f, a, g, b: a / (1 + (f / g) ** 2) + b, f[np.abs(f) < 4e3], Pu[np.abs(f) < 4e3], p0=(5, 400, 5))
on = (np.abs(f + WJ) < 0.9e3) & (np.abs(f + WJ) > 30)
off = (np.abs(f + WJ) > 1.5e3) & (np.abs(f + WJ) < 3.5e3)
k = np.polyfit(f[off], x[off], 1)
a_m = (x[on] - np.polyval(k, f[on])).sum() * df
a_m_err = np.std(x[off] - np.polyval(k, f[off])) * np.sqrt(on.sum() * 15) * df
a_p = np.pi * ps[0] * abs(ps[2])
r_min = a_p / (a_m + 2 * a_m_err)
o = dict(sat_center_kHz=ps[1] / 1e3, sat_hwhm_Hz=abs(ps[2]), sat_hwhm_err_Hz=float(np.sqrt(cs[2, 2])),
         sat_area_over_mode=a_p / mode_area, mode_hwhm_Hz=abs(pu[1]), minus_area_over_plus=a_m / a_p,
         minus_area_err_over_plus=a_m_err / a_p, Iplus_over_Iminus_min_2sigma=r_min,
         phi_max=float(np.arctanh(1 / np.sqrt(r_min))), variants={})
for name, hb, kill, spikes in VARIANTS:
    Cd, Cu = [], []
    for dt, s in segs:
        cd = [np.cov(*(lambda b: (b.real, b.imag))(bp(z - z.mean(), dt, hb, kill, spikes) * np.exp(-1j * np.angle(z.mean()))))
              for z in s["driven"]]
        cu = [np.cov(*(lambda b: (b.real, b.imag))(bp(z - z.mean(), dt, hb, kill, spikes))) for z in s["undriven"]]
        Cd.append(np.mean(cd, 0)); Cu.append(np.mean(cu, 0))
    flq = 0.5 * np.trace(np.mean(Cu, 0))
    S = [c - np.eye(2) * flq for c in Cd]
    Sm = np.mean(S, 0)
    per = [c[0, 0] / c[1, 1] for c in S]
    rat = Sm[0, 0] / Sm[1, 1]
    o["variants"][name] = dict(ratio=float(rat), runs=[float(v) for v in per], err=float(np.std(per) / np.sqrt(len(per))),
                               corr=float(Sm[0, 1] / np.sqrt(Sm[0, 0] * Sm[1, 1])), phi=float(np.log(rat) / 4),
                               minus_over_plus_needed=float(np.tanh(np.log(rat) / 4) ** 2),
                               floor_over_signal=float(flq / (0.5 * np.trace(Sm))))
print(json.dumps(o, indent=1))
json.dump(o, open("acf_v8_satband.json", "w"), indent=1)

sm = lambda p: np.convolve(p, np.ones(31) / 31, "same")
fig, axs = plt.subplots(1, 3, figsize=(17, 4.6))
a = axs[0]
mm = np.abs(f) < 40e3
a.semilogy(f[mm] / 1e3, sm(Pu)[mm], color="C0", lw=0.8, label="undriven")
a.semilogy(f[mm] / 1e3, sm(Pd)[mm], color="C3", lw=0.8, label="driven, coherent response removed")
a.axvline(WJ / 1e3, color="0.5", ls=":", lw=0.8); a.axvline(-WJ / 1e3, color="0.5", ls=":", lw=0.8)
a.set_xlabel("frequency in the drive frame (kHz)"); a.set_ylabel("PSD / floor")
a.set_title("v8 27kk, 37.5 mV, 135 mK: complex spectrum of z", fontsize=10); a.legend(fontsize=8); a.grid(alpha=0.3)
a = axs[1]
for sgn, c in ((1, "C3"), (-1, "C0")):
    mm = (sgn * f > 26e3) & (sgn * f < 33.5e3)
    a.plot(sgn * f[mm] / 1e3, sm(x)[mm], color=c, lw=1, label=("+" if sgn > 0 else "-") + r"$\omega_j$ side (mirrored)")
mm = (f > 26e3) & (f < 33.5e3)
a.plot(f[mm] / 1e3, L(f[mm], *ps), color="k", lw=1.2,
       label=r"Lorentzian: %.2f kHz, HWHM %.0f Hz" % (ps[1] / 1e3, abs(ps[2])))
a.axhline(0, color="0.6", lw=0.8)
a.set_xlabel(r"$|f|$ (kHz)"); a.set_ylabel("driven $-$ undriven (floor units)")
a.set_title(r"satellite at $+\omega_j$ only: $I_+/I_-\geq%.1f$ ($2\sigma$)" % r_min, fontsize=10)
a.legend(fontsize=8); a.grid(alpha=0.3)
a = axs[2]
for i, (name, *_ ) in enumerate(VARIANTS):
    v = o["variants"][name]
    a.plot([i] * 4, v["runs"], "o", color="0.6", ms=5)
    a.errorbar(i, v["ratio"], v["err"], fmt="s", color="C3", ms=8, capsize=4)
a.axhline(1, color="0.6", lw=0.8)
a.axhline(1 / 3, color="C2", ls="--", lw=1, label=r"Duffing, $\delta\omega=0$: $v_\parallel/v_\perp=\omega^{(1)}/\omega^{(2)}=1/3$")
a.set_xticks(range(len(VARIANTS))); a.set_xticklabels(["$\\pm$1.2 kHz", "$\\pm$1.2 kHz,\nlines removed", "$\\pm$0.6 kHz,\nlines removed"], fontsize=8)
a.set_ylabel(r"$v_\parallel/v_\perp$ in the satellite band (floor subtracted)")
a.set_title("fluctuation ellipse about the driven state (grey: runs)", fontsize=10); a.legend(fontsize=8); a.grid(alpha=0.3)
a.set_ylim(0.2, 1.7)
fig.tight_layout(); fig.savefig("acf_v8_satband.png", dpi=130)
print("wrote acf_v8_satband.png")
