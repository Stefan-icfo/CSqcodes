# -*- coding: utf-8 -*-
"""Where does the mode sit in the complex spectrum of z, v8 27kk (runs 1858-1861)?  Driven segments
(mean = coherent response removed) and undriven segments, two-sided PSD, in units of the undriven floor."""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import acf_core as A
DB, RUNS = "CD12_B5_F4v8.db", (1858, 1859, 1860, 1861)
SMOOTH_MS, TRIM, SPUR_HZ, SPUR_BW, LAGMS = 20.0, 0.30, 15001.2, 600.0, 60.0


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


def notch(v, dt):
    F, f = np.fft.fft(v), np.fft.fftfreq(len(v), dt)
    F[np.abs(np.abs(f) - SPUR_HZ) < SPUR_BW] = 0
    return np.fft.ifft(F)

SEG = 1 << 14
P = {"driven": 0, "undriven": 0}
for run in RUNS:
    d = A.load_fast(DB, run, maxsamp=2000000)
    s = segments(d)
    for k in P:
        for z in s[k]:
            z = notch(z, d["dt"])
            f, p = A.psd(z - z.mean(), d["dt"], SEG)
            P[k] = P[k] + p
fl = np.median(P["undriven"][np.abs(f) > 30e3])
for k in P:
    P[k] = P[k] / fl
sm = lambda p: np.convolve(p, np.ones(9) / 9, "same")
for k in P:
    m = (np.abs(f) < 40e3) & (np.abs(np.abs(f) - 15001) > 800) & (np.abs(f) > 30)
    i = np.argsort(sm(P[k])[m])[::-1][:6]
    print(k, "top (Hz, level):", [(round(f[m][j]), round(sm(P[k])[m][j], 2)) for j in i])
fig, axs = plt.subplots(2, 1, figsize=(12, 7))
for a, xr in zip(axs, (40e3, 5e3)):
    m = np.abs(f) < xr
    for k, c in (("undriven", "C0"), ("driven", "C3")):
        a.semilogy(f[m] / 1e3, sm(P[k])[m], color=c, lw=0.8, label=k)
    a.set_xlabel("frequency in the drive frame (kHz)"); a.set_ylabel("PSD / undriven floor"); a.grid(alpha=0.3); a.legend()
axs[0].set_title("v8 27kk, 136 mK: complex spectrum of z, mean removed, 15 kHz spur notched", fontsize=10)
fig.tight_layout(); fig.savefig("acf_v8_band_look.png", dpi=120)
print("wrote acf_v8_band_look.png")
