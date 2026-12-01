# -*- coding: utf-8 -*-
"""v3 380-385: the 1716.6 Hz ripple in the energy ACF.  Demod 4 delivers 1716.6 Sa/s; the stored 110 kSa/s trace is
filled in between, so the variance of z is periodic in the sample clock.  Per burst: clock-phase profile p(phi) of
|dz|^2; energy ACF and Gaussian prediction (as acf_energy_raw.py) for (a) the trace as stored, (b) dz divided by
sqrt(p(phi)) (option 1), (c) true samples only (acf_energy_knots.py).  Also PSD of z.  Writes acf_energy_ripple_*.png."""
import os, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import acf_core as A

DB, RUNS, FK, NB, DT, NL, NK = "CD12_B5_F4v3.db", range(380, 386), 109863.28125 / 64, 64, 9.1022e-6, 1320, 21
CACHE, KEYS = "acf_energy_ripple.npz", ("GE", "PE", "ME2", "NGE", "NPE", "NME2", "KGE", "KPE", "KME2", "prof", "P")


def xc(a, b, nlag):
    n = 1 << (2 * len(a) - 1).bit_length()
    return np.fft.ifft(np.conj(np.fft.fft(a, n)) * np.fft.fft(b, n))[:nlag] / (len(a) - np.arange(nlag))


def stats(z, n, k=1):
    z0 = z.mean(); dz = z - z0; E = np.abs(z) ** 2
    C, D = xc(dz, dz, n)[::k], xc(np.conj(dz), dz, n)[::k]
    return xc(E, E, n)[::k].real, E.mean() ** 2 + np.abs(C) ** 2 + np.abs(D) ** 2 + 2 * abs(z0) ** 2 * C.real \
        + 2 * (np.conj(z0) ** 2 * D).real, E.mean() ** 2


def per_run(r):
    d = A.load(DB, r, maxsamp=1200000)
    k = int(round(DT / d["dt"])); S, w, wk, nb = dict.fromkeys(KEYS, 0), 0, 0, 0
    for i, j in d["bursts"]:
        if j - i < 4 * NL * k:
            continue
        z = d["x"][i:j] + 1j * d["y"][i:j]; z0 = z.mean()
        b = ((np.arange(j - i) * d["dt"] * FK) % 1 * NB).astype(int)
        p = np.bincount(b, np.abs(z - z0) ** 2, NB) / np.bincount(b, None, NB); p /= p.mean()
        kn = np.round((np.arange(int((j - i) * d["dt"] * FK) - 1) + (np.argmax(p) + .5) / NB) / (FK * d["dt"])).astype(int)
        zk = z[kn[kn < j - i]]
        for pre, zz, n, kk, ww in (("", z, NL * k, k, j - i), ("N", z0 + (z - z0) / np.sqrt(p[b]), NL * k, k, j - i),
                                   ("K", zk, NK, 1, len(zk))):
            for key, v in zip(("GE", "PE", "ME2"), stats(zz, n, kk)):
                S[pre + key] = S[pre + key] + ww * v
        S["prof"] = S["prof"] + p; nb += 1; w += j - i; wk += len(zk)
    o = {key: S[key] / (wk if key.startswith("K") else nb if key == "prof" else w) for key in KEYS if key != "P"}
    f, P = A.psd(d["x"] + 1j * d["y"] - (d["x"] + 1j * d["y"]).mean(), d["dt"])
    o["P"] = np.interp(np.arange(-8000, 8001, 10.0), np.sort(f), P[np.argsort(f)])
    return o


C = dict(np.load(CACHE)) if os.path.exists(CACHE) else {}
for r in RUNS:
    if "%d_GE" % r not in C:
        C.update({"%d_%s" % (r, kk): v for kk, v in per_run(r).items()}); np.savez(CACHE, **C); print("run", r, flush=True)
G = {kk: np.mean([C["%d_%s" % (r, kk)] for r in RUNS if r != 380 or kk != "P"], 0) for kk in KEYS}
lag, lk = np.arange(NL) * DT, np.arange(NK) / FK
def m_exp(t, a, s, c): return a * np.exp(-t / abs(s)) + c
fits = {}
for pre in ("", "N"):
    m = (lag > 0) & (lag <= 12e-3)
    p, _ = curve_fit(m_exp, lag[m], (G[pre + "GE"] / G[pre + "ME2"])[m], p0=(1, 3e-4, 1))
    res = ((G[pre + "GE"] - G[pre + "PE"]) / G[pre + "ME2"])[lag > 1.5e-3]
    fits[pre] = p
    print("%-8s g(0)=%.3f  tau_E=%.4f ms  Gamma_E=%.0f Hz  residual beyond 1.5 ms: mean %+.4f  rms %.4f" % (
        pre or "stored", G[pre + "GE"][0] / G[pre + "ME2"], abs(p[1]) * 1e3, 1 / (4 * np.pi * abs(p[1])), res.mean(), res.std()))
T = A.temp_mK  # noqa

fig, ax = plt.subplots(1, 2, figsize=(11, 3.6))
fP = np.arange(-8000, 8001, 10.0)
ax[0].semilogy(fP / 1e3, G["P"], lw=0.7)
for s in (-4, -3, -2, -1, 1, 2, 3, 4):
    ax[0].axvline(s * FK / 1e3, color="C3", ls=":", lw=0.8)
ax[0].set_xlabel(r"$f-f_\mathrm{demod}$ (kHz)"); ax[0].set_ylabel(r"PSD of $x+iy$ (V$^2$/Hz)")
ax[0].set_title("v3 381-385, red: multiples of 1716.6 Hz", fontsize=9)
ax[1].plot((np.arange(NB) + .5) / NB, G["prof"], "-")
ax[1].set_xlabel("phase of the 1716.6 Hz sample clock"); ax[1].set_ylabel(r"$\langle|\delta z|^2\rangle$ / mean")
ax[1].set_title("variance against clock phase (per burst, 6 runs)", fontsize=9)
for a in ax:
    a.grid(alpha=0.3)
fig.tight_layout(); fig.savefig("acf_energy_ripple_psd.png", dpi=150)

fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
z = lag <= 3e-3
ax[0].plot(lag[z] * 1e3, (G["GE"] / G["ME2"])[z], "-", color="0.65", lw=1, label="as stored")
ax[0].plot(lag[z] * 1e3, (G["NGE"] / G["NME2"])[z], "-", color="C0", lw=1.3, label="clock-phase variance divided out")
ax[0].plot(lag[z] * 1e3, (G["NPE"] / G["NME2"])[z], ":", color="k", lw=1.2, label="Gaussian prediction")
ax[0].plot(lk[lk <= 3e-3] * 1e3, (G["KGE"] / G["KME2"])[lk <= 3e-3], "o", color="C1", ms=5, label="true samples only")
ax[0].plot(lag[z][1:] * 1e3, m_exp(lag[z][1:], *fits["N"]), "--", color="C3", lw=1,
           label=r"exp fit: $\tau_E$=%.3f ms, $\Gamma_E=1/4\pi\tau_E$=%.0f Hz" % (abs(fits["N"][1]) * 1e3, 1 / (4 * np.pi * abs(fits["N"][1]))))
ax[0].axhline(1, color="0.5", ls="--", lw=0.8); ax[0].set_ylim(0.8, 2.2)
ax[0].set_ylabel(r"$\langle E(t)E(t+\tau)\rangle/\langle E\rangle^2$"); ax[0].legend(fontsize=7)
ax[0].set_title("v3 380-385 energy ACF, 34 mK", fontsize=9)
z = lag <= 12e-3
ax[1].plot(lag[z][1:] * 1e3, ((G["GE"] - G["PE"]) / G["ME2"])[z][1:], "-", color="0.65", lw=0.8, label="as stored")
ax[1].plot(lag[z][1:] * 1e3, ((G["NGE"] - G["NPE"]) / G["NME2"])[z][1:], "-", color="C0", lw=1, label="variance divided out")
ax[1].plot(lk[1:] * 1e3, ((G["KGE"] - G["KPE"]) / G["KME2"])[1:], "o", color="C1", ms=4, label="true samples only")
ax[1].axhline(0, color="0.5", lw=0.8); ax[1].legend(fontsize=7)
ax[1].set_title(r"data $-$ Gaussian prediction", fontsize=9); ax[1].set_ylabel(r"/ $\langle E\rangle^2$")
for a in ax:
    a.set_xlabel("lag (ms)"); a.grid(alpha=0.3)
fig.tight_layout(); fig.savefig("acf_energy_ripple_acf.png", dpi=150)
print("wrote acf_energy_ripple_psd.png, acf_energy_ripple_acf.png")
