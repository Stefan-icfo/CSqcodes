# -*- coding: utf-8 -*-
"""Autocorrelations at the TRUE sample rate: decimate the interpolated traces to their knots.

The autocorr_* / backgautocorr_* traces (v3, v7) are linear interpolations of the 1716.6 Sa/s
demod-4 stream onto a 64x (or 128x) finer grid (acf_interp_test.py).  Only the knots carry
information.  Per burst the knot positions are found from the kinks of the piecewise-linear
signal (second difference non-zero), and the sample just before each knot is kept; it lies
within one grid step of the knot, so it mixes in at most 1/64 of the next knot -- an
interpolation leak of <= ~1.6% into lag 1.

At 1716.6 Sa/s (one lag = 0.583 ms) a Lorentzian of HWHM Gamma would give
|g1(1 lag)| = exp(-2 pi Gamma 0.583 ms): 0.21 for 427 Hz, 0.48 for 200 Hz; white noise gives 0.
g2 = <E E>/<E>^2 is uncentred and tends to 1; for a circular Gaussian g2(0) = 2 and
g2(tau) = 1 + |g1(tau)|^2.
"""
import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import acf_core as A
import acf_filter as F

RUNS = [("CD12_B5_F4v3.db", 380, "v3 380 signal"), ("CD12_B5_F4v3.db", 383, "v3 383 signal"),
        ("CD12_B5_F4v3.db", 391, "v3 391 backg."), ("CD12_B5_F4v7.db", 45, "v7 45 backg."),
        ("CD12_B5_F4v7.db", 48, "v7 48 backg.")]
NL, OUT = 40, "acf_knots.json"


def knots(v, k):
    d2 = np.abs(v[2:] - 2 * v[1:-1] + v[:-2])
    big = np.flatnonzero(d2 > 1e-2 * np.percentile(d2, 99)) + 1
    if len(big) < 10:
        return None
    r = np.bincount(big % k, minlength=k)
    ph = int(np.argmax(r))
    if r[(ph - 1) % k] > 0.5 * r[ph]:      # kinks come in adjacent pairs: take the first one
        ph = (ph - 1) % k
    return ph


def acfs(zk, nl):
    dz = zk - zk.mean()
    c = np.array([np.mean(dz[:len(dz) - l].conj() * dz[l:]) for l in range(nl)])
    E = np.abs(zk) ** 2
    g2 = np.array([np.mean(E[:len(E) - l] * E[l:]) for l in range(nl)]) / np.mean(E) ** 2
    return c, g2


res, curves = {}, {}
print("%-16s %6s %8s %9s %9s %9s %9s %9s" % ("run", "knots", "k", "|g1|(1)", "|g1|(2)",
                                             "g2(0)", "g2(1)", "g2(2)"))
for db, run, lab in RUNS:
    d = A.load_fast(db, run)
    rate = F.demod_settings(A.DB_DIR, db, run, ch=4)["rate"]
    k = int(round(1 / (rate * d["dt"])))
    C, G, nk = [], [], 0
    for i0, i1 in d["bursts"]:
        x, y = d["x"][i0:i1], d["y"][i0:i1]
        ph = knots(x, k)
        if ph is None:
            continue
        zk = x[ph::k] + 1j * y[ph::k]
        if len(zk) < 4 * NL:
            continue
        c, g2 = acfs(zk, NL)
        C.append(c); G.append(g2); nk += len(zk)
    C, G = np.array(C).mean(0), np.array(G).mean(0)
    g1 = np.abs(C) / np.abs(C[0])
    lag = np.arange(NL) / rate
    curves[lab] = (lag, g1, G)
    res[lab] = dict(db=db, run=run, k=k, nknots=int(nk), rate=rate,
                    g1=[float(v) for v in g1[:6]], g2=[float(v) for v in G[:6]])
    print("%-16s %6d %8d %9.4f %9.4f %9.4f %9.4f %9.4f"
          % (lab, nk, k, g1[1], g1[2], G[0], G[1], G[2]))
json.dump(res, open(OUT, "w"), indent=1)

fig, ax = plt.subplots(1, 2, figsize=(13, 4.6))
for lab, (lag, g1, G) in curves.items():
    ax[0].plot(lag * 1e3, g1, "o-", ms=4, lw=1.2, label=lab)
    ax[1].plot(lag * 1e3, G, "o-", ms=4, lw=1.2, label=lab)
tt = np.linspace(0, curves[lab][0][-1], 300)
for G_, ls in ((427.0, "--"), (200.0, ":")):
    ax[0].plot(tt * 1e3, np.exp(-2 * np.pi * G_ * tt), ls, color="k", lw=1.2,
               label=r"Lorentzian, $\Gamma$ = %.0f Hz" % G_)
    ax[1].plot(tt * 1e3, 1 + np.exp(-4 * np.pi * G_ * tt), ls, color="k", lw=1.2,
               label=r"$1+|g_1|^2$, $\Gamma$ = %.0f Hz" % G_)
ax[0].set_xlim(-0.1, 4); ax[1].set_xlim(-0.1, 4)
ax[0].set_ylim(-0.05, 1.05); ax[1].set_ylim(0.9, 2.15)
ax[0].axhline(0, color="0.6", lw=0.8); ax[1].axhline(1, color="0.6", lw=0.8)
ax[0].set_xlabel("lag (ms)  [one lag = 1/1716.6 s = 0.583 ms]", fontsize=10)
ax[1].set_xlabel("lag (ms)", fontsize=10)
ax[0].set_ylabel(r"field $|g_1(\tau)|$", fontsize=11)
ax[1].set_ylabel(r"energy $g_2(\tau)=\langle EE\rangle/\langle E\rangle^2$", fontsize=11)
ax[0].set_title("field ACF at the true sample rate (knots only)", fontsize=10)
ax[1].set_title("uncentred energy ACF at the knots: tends to 1", fontsize=10)
for a in ax:
    a.legend(fontsize=7.5); a.grid(alpha=0.3)
fig.tight_layout(); fig.savefig("acf_knots.png", dpi=150)
print("wrote acf_knots.png,", OUT)
