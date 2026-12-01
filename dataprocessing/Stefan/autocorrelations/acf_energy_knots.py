# -*- coding: utf-8 -*-
"""Energy ACF from the true demod samples only.  Demod 4 delivers 1716.6 Sa/s; the stored traces are filled in
between, so <|z|^2> is periodic in the sample clock (+-7%) and puts an undamped 1716.6 Hz ripple into the full-rate
energy ACF (acf_energy_raw.py).  Here each burst is cut down to one point per clock period, at the clock phase of
maximum variance (the true samples), and the same Gaussian (Isserlis) prediction is formed on that grid."""
import os, sys, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import acf_core as A


def xc(a, b, nlag):
    n = 1 << (2 * len(a) - 1).bit_length()
    return np.fft.ifft(np.conj(np.fft.fft(a, n)) * np.fft.fft(b, n))[:nlag] / (len(a) - np.arange(nlag))


def m_exp(t, a, s, c): return a * np.exp(-t / abs(s)) + c

FK, NK, NB = 109863.28125 / 64, 21, 64
GROUPS = [("v3 380-385 autocorr", "CD12_B5_F4v3.db", range(380, 386)),
          ("v7 45-94 backg", "CD12_B5_F4v7.db", range(45, 95))][: int(sys.argv[1]) if len(sys.argv) > 1 else 1]


def per_run(db, run):
    d = A.load(db, run, maxsamp=1200000)
    S, w, prof = dict.fromkeys(("GE", "PE", "ME2"), 0), 0, 0
    for i, j in d["bursts"]:
        z = d["x"][i:j] + 1j * d["y"][i:j]
        ph = (np.arange(j - i) * d["dt"] * FK) % 1
        b = (ph * NB).astype(int)
        p = np.bincount(b, np.abs(z - z.mean()) ** 2, NB) / np.bincount(b, None, NB)
        prof = prof + p / p.mean()
        k = np.round((np.arange(int((j - i) * d["dt"] * FK) - 1) + (np.argmax(p) + .5) / NB) / (FK * d["dt"])).astype(int)
        z = z[k[k < j - i]]
        if len(z) < 4 * NK:
            continue
        z0 = z.mean(); dz = z - z0; E = np.abs(z) ** 2
        C, D = xc(dz, dz, NK), xc(np.conj(dz), dz, NK)
        v = dict(GE=xc(E, E, NK).real, ME2=E.mean() ** 2, PE=E.mean() ** 2 + np.abs(C) ** 2 + np.abs(D) ** 2
                 + 2 * abs(z0) ** 2 * C.real + 2 * (np.conj(z0) ** 2 * D).real)
        for kk in S:
            S[kk] = S[kk] + len(z) * v[kk]
        w += len(z)
    o = {kk: S[kk] / w for kk in S}
    o.update(T=d["T_mK"], prof=prof / len(d["bursts"]))
    return o


lag = np.arange(NK) / FK
R = np.load("acf_energy_raw.npz") if os.path.exists("acf_energy_raw.npz") else None
fig, axs = plt.subplots(len(GROUPS), 3, figsize=(16, 4.2 * len(GROUPS)), squeeze=False)
for gi, (name, db, runs) in enumerate(GROUPS):
    O = [per_run(db, r) for r in runs]
    G = {kk: np.mean([o[kk] for o in O], 0) for kk in ("GE", "PE", "ME2", "prof", "T")}
    u = 1 / G["ME2"]
    p, _ = curve_fit(m_exp, lag[1:], G["GE"][1:] * u, p0=(1, 3e-4, 1))
    print(name, "g(0)=%.3f  tau_E=%.4f ms  Gamma_E=%.0f Hz  c=%.4f  resid rms beyond 1 ms %.4f" % (
        G["GE"][0] * u, abs(p[1]) * 1e3, 1 / (4 * np.pi * abs(p[1])), p[2], np.std(((G["GE"] - G["PE"]) * u)[lag > 1e-3])))
    a = axs[gi, 0]
    a.plot(lag * 1e3, G["GE"] * u, "o", ms=5, color="C0", label="data, true samples only")
    a.plot(lag * 1e3, G["PE"] * u, "k:", lw=1.2, label="Gaussian prediction")
    a.axhline(1, color="0.5", lw=0.9, ls="--"); a.set_ylim(0, None)
    a.set_title("%s   %d runs   %.0f mK   (1716.6 Sa/s grid)" % (name, len(runs), G["T"]), fontsize=9)
    a.set_ylabel(r"$\langle EE\rangle/\langle E\rangle^2$"); a.legend(fontsize=7)
    a = axs[gi, 1]
    if R is not None and "%s_%d_GE" % (db, runs[0]) in R:
        g = {kk: np.mean([R["%s_%d_%s" % (db, r, kk)] for r in runs], 0) for kk in ("GE", "PE", "ME2")}
        lf = np.arange(len(g["GE"])) * 9.1022e-6
        a.plot(lf[1:] * 1e3, ((g["GE"] - g["PE"]) / g["ME2"])[1:], "-", color="0.7", lw=0.8, label="full-rate trace (before)")
    a.plot(lag[1:] * 1e3, ((G["GE"] - G["PE"]) * u)[1:], "o-", color="C1", ms=5, label="true samples only")
    a.axhline(0, color="0.6", lw=0.8); a.set_xlim(0, 12)
    a.set_title(r"data $-$ Gaussian prediction, energy", fontsize=9); a.legend(fontsize=7)
    a = axs[gi, 2]
    a.plot((np.arange(NB) + .5) / NB, G["prof"], "-", color="C0")
    a.set_title(r"$\langle|\delta z|^2\rangle$ vs phase of the 1716.6 Hz sample clock", fontsize=9)
    a.set_xlabel("clock phase"); a.set_ylabel("/ mean")
    for a in axs[gi, :2]:
        a.set_xlabel("lag (ms)")
    for a in axs[gi]:
        a.grid(alpha=0.3)
fig.tight_layout(); fig.savefig("acf_energy_knots.png", dpi=130)
print("wrote", os.path.abspath("acf_energy_knots.png"))
