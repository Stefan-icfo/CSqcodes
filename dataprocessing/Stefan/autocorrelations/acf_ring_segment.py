# -*- coding: utf-8 -*-
"""Ring-up/ring-down traces: separate the driven and undriven branches and test each.

These traces toggle the drive roughly once a second, so a whole-trace statistic mixes a
high-amplitude driven branch with a low-amplitude undriven one and is meaningless.  Here the
trace is segmented on the smoothed amplitude, transients are trimmed, and each branch is tested
separately.

For the driven branch the demodulator runs at the drive frequency, so the drive is a fixed point
and the fluctuations about it are exactly [H]'s x1 (in phase with the drive) and x2 (quadrature).
That allows the sharp form of the test, [H] Eqs. (8)-(9):

    <dx1^2> = (kB T / 2 m wF^2)(1 + e^{-4 phi}),   <dx2^2> = (kB T / 2 m wF^2)(1 + e^{+4 phi})

so in the drive frame the in-phase variance is SQUEEZED relative to the quadrature one, bounded by
a factor 2:  <dx1^2>/<dx2^2> >= 1/2.  Reported as var_par/var_perp, with phi recovered from it.
The undriven branch must come out isotropic.
"""
import sys, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import acf_core as A

RUNS = [("CD12_B5_F4v9.db", 777), ("CD12_B5_F4v8.db", 1858), ("CD12_B5_F4v8.db", 1801)]
SMOOTH_MS = 20.0      # amplitude smoothing for the branch split
TRIM = 0.25           # drop this fraction at each end of a segment (transients)
OUT = "acf_ring_segment.json"


def smooth(v, n):
    n = max(1, int(n))
    k = np.ones(n) / n
    return np.convolve(v, k, "same")


def branch_stats(z):
    """Fluctuations about the mean, in the frame where the mean (the drive) is along +x."""
    mu = z.mean()
    dz = z - mu
    if abs(mu) > 0:
        dz = dz * np.exp(-1j * np.angle(mu))          # rotate drive onto +x
    par, perp = dz.real, dz.imag
    vp, vq = float(np.var(par)), float(np.var(perp))
    kur = lambda a: float(np.mean((a - a.mean()) ** 4) / np.var(a) ** 2 - 3)
    return dict(n=len(z), amp=float(abs(mu)), var_par=vp, var_perp=vq,
                ratio=float(vp / vq), kurt_par=kur(par), kurt_perp=kur(perp),
                S=float(abs(np.mean(dz ** 2)) / np.mean(np.abs(dz) ** 2)))


out = {}
fig, axs = plt.subplots(len(RUNS), 3, figsize=(15, 3.6 * len(RUNS)))
axs = np.atleast_2d(axs)
for i, (db, run) in enumerate(RUNS):
    d = A.load_fast(db, run, maxsamp=2000000)
    z = d["x"] + 1j * d["y"]
    t = np.arange(len(z)) * d["dt"]
    a = smooth(np.abs(z), SMOOTH_MS * 1e-3 / d["dt"])
    thr = 0.5 * (np.percentile(a, 5) + np.percentile(a, 95))
    hi = a > thr
    edges = np.flatnonzero(np.diff(hi.astype(int)) != 0) + 1
    segs = list(zip(np.r_[0, edges], np.r_[edges, len(z)]))
    segs = [(s, e) for s, e in segs if e - s > 2000]
    res = {"driven": [], "undriven": []}
    for s, e in segs:
        w = int((e - s) * TRIM)
        s2, e2 = s + w, e - w
        if e2 - s2 < 1000:
            continue
        r = branch_stats(z[s2:e2])
        res["driven" if hi[(s + e) // 2] else "undriven"].append(r)

    def agg(rs):
        if not rs:
            return None
        n = np.array([r["n"] for r in rs], float)
        f = lambda k: float(np.sum(n * np.array([r[k] for r in rs])) / n.sum())
        return dict(nseg=len(rs), nsamp=int(n.sum()), amp=f("amp"),
                    var_par=f("var_par"), var_perp=f("var_perp"),
                    ratio=f("var_par") / f("var_perp"), kurt_par=f("kurt_par"),
                    kurt_perp=f("kurt_perp"), S=f("S"))

    D, U = agg(res["driven"]), agg(res["undriven"])
    out["%s:%d" % (db, run)] = dict(name=d["name"], dt=d["dt"], thr=float(thr),
                                    nseg=len(segs), driven=D, undriven=U)
    print("\n=== %s run %d   %s" % (db, run, d["name"][:48]))
    for lab, r in (("driven  ", D), ("undriven", U)):
        if r is None:
            print("   %s : none" % lab); continue
        phi = -0.25 * np.log(max(1e-9, (1 / r["ratio"] - 1))) if r["ratio"] < 1 else np.nan
        print("   %s: %2d seg, %8d samp, |mu|=%.4g  var_par/var_perp = %.4f  "
              "(bound 0.5)  kurt %.2f/%.2f  S=%.4f"
              % (lab, r["nseg"], r["nsamp"], r["amp"], r["ratio"], r["kurt_par"],
                 r["kurt_perp"], r["S"]))
    ax = axs[i]
    dec = max(1, len(z) // 40000)
    ax[0].plot(t[::dec], np.abs(z)[::dec] * 1e6, "-", lw=0.4, color="0.6")
    ax[0].plot(t[::dec], a[::dec] * 1e6, "-", lw=1.0, color="C0")
    ax[0].axhline(thr * 1e6, color="C3", ls="--", lw=1.2)
    ax[0].set_xlabel("time (s)"); ax[0].set_ylabel(r"$|z|$ ($\mu$V)")
    ax[0].set_title("%s run %d: branch split" % (db.split("_F4")[1][:4].strip("."), run),
                    fontsize=9)
    for j, (lab, key) in enumerate((("driven", "driven"), ("undriven", "undriven"))):
        sel = res[key]
        ax[j + 1].set_title("%s branch" % lab, fontsize=9)
        if not sel:
            ax[j + 1].axis("off"); continue
        s0, e0 = [(s, e) for s, e in segs
                  if (hi[(s + e) // 2] == (key == "driven"))][len(sel) // 2]
        w = int((e0 - s0) * TRIM)
        zz = z[s0 + w:e0 - w]
        mu = zz.mean()
        dd = (zz - mu) * np.exp(-1j * np.angle(mu)) if abs(mu) > 0 else zz - mu
        dd = dd[::max(1, len(dd) // 4000)]
        ax[j + 1].plot(dd.real * 1e6, dd.imag * 1e6, ".", ms=1.5, color="k", alpha=0.5)
        ax[j + 1].set_aspect("equal")
        ax[j + 1].set_xlabel(r"$\delta x_\parallel$ ($\mu$V)")
        ax[j + 1].set_ylabel(r"$\delta x_\perp$ ($\mu$V)")
        ax[j + 1].grid(True, alpha=0.3)
fig.tight_layout(); fig.savefig("acf_ring_segment.png", dpi=150)
json.dump(out, open(OUT, "w"), indent=1)
print("\nwrote acf_ring_segment.png, %s" % OUT)
