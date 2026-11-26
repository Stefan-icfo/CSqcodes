# -*- coding: utf-8 -*-
"""Driven-blob variances with z restricted to a band around the drive, v8 27kk (runs 1858-1861).

Band: Gaussian, sigma = BAND around 0 in the drive frame (the mode sits there, HWHM ~ 400 Hz), so the
mode carries most of the in-band power instead of ~5 %.  Variants:
  A  band only
  B  band, and the slow 0-60 Hz region and the +-300 Hz mains lines removed (same for the control)
Driven segments are referenced to their coherent response (segment mean) before filtering; variances
in units of the identically filtered undriven variance.  Fixed axes (par = drive) and principal axes,
full segments and windows; errors = run-to-run spread / sqrt(4).
"""
import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import acf_core as A

DB, RUNS = "CD12_B5_F4v8.db", (1858, 1859, 1860, 1861)
SMOOTH_MS, TRIM, SPUR_HZ, SPUR_BW = 20.0, 0.30, 15001.2, 600.0
BAND, WMS, NL = 1000.0, (5, 20, 100, 1e9), 300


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


def filt(z, dt, variant):
    F, f = np.fft.fft(z), np.fft.fftfreq(len(z), dt)
    F[np.abs(np.abs(f) - SPUR_HZ) < SPUR_BW] = 0
    F *= np.exp(-0.5 * (f / BAND) ** 2)
    if variant == "B":
        F[np.abs(f) < 60] = 0
        F[np.abs(np.abs(f) - 300) < 20] = 0
    return np.fft.ifft(F)


def cov_win(dz, n):
    """mean covariance over windows of n samples, each window referenced to its own mean."""
    m = min(n, len(dz))
    Cs = []
    for k in range(len(dz) // m):
        w = dz[k * m:(k + 1) * m]
        w = w - w.mean()
        Cs.append(np.cov(w.real, w.imag))
    return np.mean(Cs, 0)


res = {v: {W: [] for W in WMS} for v in "AB"}
acf = {v: {"par": [], "perp": [], "und": []} for v in "AB"}
for run in RUNS:
    d = A.load_fast(DB, run, maxsamp=2000000)
    dt = d["dt"]
    s = segments(d)
    for v in "AB":
        un = [filt(u - u.mean(), dt, v) for u in s["undriven"]]
        dr = []
        for z in s["driven"]:
            mu = z.mean()
            dr.append(filt(z - mu, dt, v) * np.exp(-1j * np.angle(mu)))
        for W in WMS:
            n = int(W * 1e-3 / dt)
            Cu = np.mean([cov_win(u, n) for u in un], 0)
            vth = 0.5 * (Cu[0, 0] + Cu[1, 1])
            Cd = np.mean([cov_win(z, n) for z in dr], 0) / vth
            ev = np.linalg.eigvalsh(Cd)
            evu = np.linalg.eigvalsh(Cu / vth)
            _, V = np.linalg.eigh(Cd)
            ang = (np.degrees(np.arctan2(V[1, 1], V[0, 1])) + 90) % 180 - 90
            res[v][W].append((Cd[0, 0], Cd[1, 1], ev[0], ev[1], ang, Cu[0, 0] / vth, Cu[1, 1] / vth, evu[0], evu[1]))
        vth = np.mean([np.mean(np.abs(u) ** 2) for u in un]) / 2
        for z in dr:
            acf[v]["par"].append(A._acf(z.real - z.real.mean(), NL).real / vth)
            acf[v]["perp"].append(A._acf(z.imag - z.imag.mean(), NL).real / vth)
        for u in un:
            acf[v]["und"].append(0.5 * (A._acf(u.real, NL).real + A._acf(u.imag, NL).real) / vth)
    print("run", run, flush=True)

names = ("v_par", "v_perp", "lam_min", "lam_max", "angle", "und_par", "und_perp", "und_lam_min", "und_lam_max")
out = {}
for v in "AB":
    for W in WMS:
        q = np.array(res[v][W])
        key = "%s %s" % (v, "full" if W > 1e8 else "%g ms" % W)
        out[key] = {nm: [float(q[:, i].mean()), float(q[:, i].std() / np.sqrt(len(q)))] for i, nm in enumerate(names)}
        o = out[key]
        print("%-10s v_par %.3f+-%.3f  v_perp %.3f+-%.3f  lam %.3f/%.3f  angle %+.0f | undriven lam %.3f/%.3f"
              % (key, *o["v_par"], *o["v_perp"], o["lam_min"][0], o["lam_max"][0], o["angle"][0],
                 o["und_lam_min"][0], o["und_lam_max"][0]))
json.dump(out, open("acf_v8_band.json", "w"), indent=1)

lag = np.arange(NL) * dt
fig, axs = plt.subplots(1, 3, figsize=(16, 4.6))
for a, v in zip(axs[:2], "AB"):
    for k, c, lb in (("par", "C3", r"driven $C_\parallel$"), ("perp", "C2", r"driven $C_\perp$"), ("und", "C0", "undriven")):
        a.plot(lag * 1e3, np.mean(acf[v][k], 0), "-", color=c, lw=1.2, label=lb)
    a.axhline(0, color="0.6", lw=0.8)
    a.set_xlabel("lag (ms)"); a.set_ylabel("ACF / undriven variance (band)")
    a.set_title("v8 27kk, 136 mK, band $\\pm$%.0f kHz%s" % (BAND / 1e3, "" if v == "A" else ", 0-60 Hz and 300 Hz removed"),
                fontsize=9)
    a.legend(fontsize=8); a.grid(alpha=0.3)
a = axs[2]
x = np.arange(len(WMS))
for v, mk in (("A", "o"), ("B", "s")):
    for nm, c in (("v_par", "C3"), ("v_perp", "C2")):
        y = [out["%s %s" % (v, "full" if W > 1e8 else "%g ms" % W)][nm] for W in WMS]
        a.errorbar(x + (0.08 if v == "B" else -0.08), [p[0] for p in y], [p[1] for p in y], fmt=mk + "-", color=c,
                   mfc="none" if v == "B" else c, label="%s %s" % (nm.replace("v_", "v "), v))
a.axhline(1, color="0.6", lw=0.8)
a.set_xticks(x); a.set_xticklabels(["%g" % W if W < 1e8 else "full" for W in WMS]); a.set_xlabel("window W (ms)")
a.set_ylabel("variance / undriven (same band)"); a.set_title("A: band only (filled), B: + slow and 300 Hz removed (open)", fontsize=9)
a.legend(fontsize=7, ncol=2); a.grid(alpha=0.3)
fig.tight_layout(); fig.savefig("acf_v8_band.png", dpi=130)
print("wrote acf_v8_band.png")
