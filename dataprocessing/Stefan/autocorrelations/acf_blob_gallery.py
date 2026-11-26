# -*- coding: utf-8 -*-
"""Gallery of quadrature phase-space distributions, in the style of [H] PRX SM Fig. S5a.

Picks representative runs from acf_blob_scan.json across the range of measured asymmetry
S = |<z^2>|/<|z|^2>, from the circular undriven traces up to the strongly one-dimensional
driven ones, and plots each as a decimated scatter with its 1- and 2-sigma covariance ellipses.
"""
import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import acf_core as A

PICK = [
    ("CD12_B5_F4v7.db", 45, "undriven thermal"),
    ("CD12_B5_F4v24_01_11_25.db", 601, "undriven demod trace"),
    ("CD12_B5_F4v28_10_11_25.db", 378, "driven: fidelity"),
    ("CD12_B5_F4v28_10_11_25.db", 685, "driven: fidelity OFF ICT"),
    ("CD12_B5_F4v34_25_11_25.db", 176, "driven: fidelity L kHz"),
    ("CD12_B5_F4v35_26_11_25.db", 149, "driven: decay time"),
]
NPT, NC = 6000, 3


def ellipse(cx, cy, cov, k):
    v, w = np.linalg.eigh(cov)
    t = np.linspace(0, 2 * np.pi, 200)
    e = (w * np.sqrt(np.maximum(v, 0))).dot(np.vstack([np.cos(t), np.sin(t)])) * k
    return cx + e[0], cy + e[1]


nr = int(np.ceil(len(PICK) / float(NC)))
fig, axs = plt.subplots(nr, NC, figsize=(4.5 * NC, 4.4 * nr))
axs = np.atleast_1d(axs).ravel()
print("%-28s %6s %-24s %8s %9s %10s" % ("db", "run", "kind", "ratio", "S", "arg(deg)"))
for i, (db, run, kind) in enumerate(PICK):
    try:
        d = A.load_fast(db, run, maxsamp=900000)
    except Exception as e:
        print("  %s run %d failed: %s" % (db, run, e))
        axs[i].axis("off")
        continue
    z = d["x"] + 1j * d["y"]
    C = np.abs(A.acf_stack(z, d["bursts"], 3000).mean(0))
    tc = A.t_1e(np.arange(3000) * d["dt"], C)
    if not np.isfinite(tc) or tc <= 0:
        tc = d["dt"]
    step = max(1, int(3 * tc / d["dt"]))
    zs = z[::step][:NPT]
    if len(zs) < 500:
        zs = z[::max(1, len(z) // NPT)][:NPT]
    mu = zs.mean()
    dz = zs - mu
    z2 = np.mean(dz ** 2)
    S = abs(z2) / np.mean(np.abs(dz) ** 2)
    cov = np.cov(dz.real, dz.imag)
    sx, sy = np.sqrt(cov[0, 0]), np.sqrt(cov[1, 1])
    print("%-28s %6d %-24s %8.3f %9.5f %10.1f"
          % (db[:28], run, kind, sx / sy, S, np.degrees(np.angle(z2))))
    a = axs[i]
    a.plot(zs.real * 1e6, zs.imag * 1e6, ".", ms=1.5, color="k", alpha=0.5)
    for k, ls in ((1, "-"), (2, "--")):
        ex, ey = ellipse(mu.real, mu.imag, cov, k)
        a.plot(ex * 1e6, ey * 1e6, ls, color="C3", lw=1.5)
    a.plot([mu.real * 1e6], [mu.imag * 1e6], "+", color="C3", ms=10, mew=2)
    a.set_aspect("equal")
    a.set_title("%s  run %d\n%s\nS = %.4f,  sx/sy = %.3f"
                % (db.split("_F4")[1][:4].strip("."), run, kind, S, sx / sy), fontsize=9)
    a.set_xlabel(r"$x_1$ ($\mu$V)", fontsize=11)
    a.set_ylabel(r"$x_2$ ($\mu$V)", fontsize=11)
    a.grid(True, alpha=0.3)
for a in axs[len(PICK):]:
    a.axis("off")
fig.tight_layout()
fig.savefig("acf_blob_gallery.png", dpi=150)
print("\nwrote acf_blob_gallery.png")
