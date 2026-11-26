# -*- coding: utf-8 -*-
"""Quadrature phase-space distribution, as in [H] PRX SM Fig. S5a.

They plot the in-phase/quadrature components of a resonantly DRIVEN resonator and find a
'banana' instead of a circularly symmetric Gaussian, which they attribute to frequency
fluctuations: the drive displaces the state onto the resonance circle and frequency wander then
moves it along that circle (dx1 ~ dOmega F/(2 Gamma^2 w0), linear in the drive).

Undriven there is no such displacement and no squeezing ([H] Sec. V: F = 0 -> phi_j = 0,
<dx1^2> = <dx2^2>), so the distribution must be a circular Gaussian centred on the origin.  This
plots it, overlays the 1- and 2-sigma covariance ellipses, and quantifies the asymmetry with

    |<z^2>| / <|z|^2|>      0 for a circular Gaussian, 1 for a fully squeezed (linear) one

Points are decimated to roughly one per few correlation times so they are statistically
independent, as in the paper (they use ~5000 points).
"""
import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import acf_core as A

RUNS = [("CD12_B5_F4v3.db", 380, "undriven"), ("CD12_B5_F4v3.db", 391, "undriven"),
        ("CD12_B5_F4v7.db", 45, "undriven"), ("CD12_B5_F4v7.db", 48, "undriven"),
        ("CD12_B5_F4v34_25_11_25.db", 1005, "DRIVEN")]
NPT, NC = 5000, 3


def ellipse(cx, cy, cov, k):
    v, w = np.linalg.eigh(cov)
    t = np.linspace(0, 2 * np.pi, 200)
    e = (w * np.sqrt(v)).dot(np.vstack([np.cos(t), np.sin(t)])) * k
    return cx + e[0], cy + e[1]


out = {}
nr = int(np.ceil(len(RUNS) / float(NC)))
fig, axs = plt.subplots(nr, NC, figsize=(4.4 * NC, 4.3 * nr))
axs = np.atleast_1d(axs).ravel()
print("%-11s %-22s %-9s %9s %9s %8s %9s %10s"
      % ("run", "experiment", "kind", "sx(uV)", "sy(uV)", "sx/sy", "|<z2>|/<|z|2>", "|mean|/sig"))
for i, (db, run, kind) in enumerate(RUNS):
    d = A.load(db, run, maxsamp=2000000)
    z = d["x"] + 1j * d["y"]
    C = np.abs(A.acf_stack(z, d["bursts"], 4000).mean(0))
    tc = A.t_1e(np.arange(4000) * d["dt"], C)
    step = max(1, int(3 * tc / d["dt"]))
    zs = z[::step][:NPT]
    mu = zs.mean()
    dz = zs - mu
    sq = abs(np.mean(dz ** 2)) / np.mean(np.abs(dz) ** 2)
    cov = np.cov(dz.real, dz.imag)
    sx, sy = np.sqrt(cov[0, 0]), np.sqrt(cov[1, 1])
    rel = abs(mu) / np.sqrt(np.mean(np.abs(dz) ** 2))
    tag = "%s/%d" % (db.split("_F4")[1][:4].strip("."), run)
    print("%-11s %-22s %-9s %9.2f %9.2f %8.4f %13.4f %10.2f"
          % (tag, d["name"][:22], kind, sx * 1e6, sy * 1e6, sx / sy, sq, rel))
    out["%s:%d" % (db, run)] = dict(name=d["name"], kind=kind, T_mK=d["T_mK"],
                                    sigma_x_V=float(sx), sigma_y_V=float(sy),
                                    ratio=float(sx / sy), squeeze_param=float(sq),
                                    mean_over_sigma=float(rel), npts=len(zs), step=step)
    a = axs[i]
    a.plot(zs.real * 1e6, zs.imag * 1e6, ".", ms=1.6, color="k", alpha=0.55)
    for k, ls in ((1, "-"), (2, "--")):
        ex, ey = ellipse(mu.real, mu.imag, cov, k)
        a.plot(ex * 1e6, ey * 1e6, ls, color="C3", lw=1.4,
               label=r"%d$\sigma$" % k if k == 1 else None)
    a.plot([mu.real * 1e6], [mu.imag * 1e6], "+", color="C3", ms=10, mew=2)
    a.set_aspect("equal")
    a.set_title("%s  %s  (%s)\n%.0f mK   |<z^2>|/<|z|^2> = %.3f"
                % (tag, d["name"][:18], kind, d["T_mK"], sq), fontsize=8.5)
    a.set_xlabel(r"$x_1$ ($\mu$V)", fontsize=11)
    a.set_ylabel(r"$x_2$ ($\mu$V)", fontsize=11)
    a.grid(True, alpha=0.3); a.legend(fontsize=8)
for a in axs[len(RUNS):]:
    a.axis("off")
fig.tight_layout(); fig.savefig("acf_phasespace.png", dpi=150)
json.dump(out, open("acf_phasespace.json", "w"), indent=1)
print("\ncircular Gaussian => sx/sy = 1, |<z^2>|/<|z|^2> = 0, mean at the origin.")
print("wrote acf_phasespace.png, acf_phasespace.json")
