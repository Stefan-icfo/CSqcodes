# -*- coding: utf-8 -*-
"""Distinguish a squeezed Gaussian blob from a multimodal (switching) one.

S = |<z^2>|/<|z|^2> only measures the second moments, so it cannot tell an elongated Gaussian
from two well-separated clusters strung along a line -- both give S -> 1.  The gallery shows the
high-S runs are the latter: readout/fidelity traces where the state switches between discrete
levels.  The discriminator used here is the excess kurtosis of the projection onto the principal
axis:

    Gaussian (squeezed or not)   k ~  0
    two well-separated states    k ~ -2   (platykurtic, approaching a two-point distribution)
    heavy-tailed / spiky         k >  0

[H]'s squeezing is bounded at a 50% variance reduction, i.e. S <= 1/3, so any run with S above
that cannot be squeezing whatever its kurtosis.
"""
import json, numpy as np
import acf_core as A

SCAN = "acf_blob_scan.json"
OUT = "acf_blob_shape.json"
NTOP, NUND = 14, 8


def shape(db, run):
    d = A.load_fast(db, run, maxsamp=600000)
    z = d["x"] + 1j * d["y"]
    C = np.abs(A.acf_stack(z, d["bursts"], 3000).mean(0))
    tc = A.t_1e(np.arange(3000) * d["dt"], C)
    if not np.isfinite(tc) or tc <= 0:
        tc = d["dt"]
    zs = z[::max(1, int(3 * tc / d["dt"]))]
    if len(zs) < 2000:
        zs = z[::max(1, len(z) // 20000)]
    dz = zs - zs.mean()
    v = np.vstack([dz.real, dz.imag])
    cov = np.cov(v)
    w, U = np.linalg.eigh(cov)
    pr = U.T.dot(v)                       # projections on the principal axes, minor first
    k = [float(np.mean(p ** 4) / np.mean(p ** 2) ** 2 - 3.0) for p in pr]
    z2 = np.mean(dz ** 2)
    return dict(name=d["name"], n=len(zs), S=float(abs(z2) / np.mean(np.abs(dz) ** 2)),
                ratio=float(np.sqrt(w[1] / w[0])), kurt_major=k[1], kurt_minor=k[0],
                arg=float(np.degrees(np.angle(z2))))


scan = json.load(open(SCAN))
v = [r for r in scan.values() if np.isfinite(r["S"])]
top = sorted(v, key=lambda r: -r["S"])[:NTOP]
und = sorted([r for r in v if not r["driven"]], key=lambda r: r["S"])[:NUND]
out = {}
print("%-26s %6s %-7s %7s %8s %9s %9s  %s"
      % ("db", "run", "kind", "S", "maj/min", "kurt_maj", "kurt_min", "verdict"))
for r in top + und:
    try:
        s = shape(r["db"], r["run"])
    except Exception as e:
        print("  %s run %d failed (%s)" % (r["db"], r["run"], type(e).__name__))
        continue
    if s["S"] > 1.0 / 3:
        verdict = "not squeezing (S>1/3)"
        if s["kurt_major"] < -0.8:
            verdict += ", multimodal"
    elif s["kurt_major"] < -0.8:
        verdict = "multimodal"
    else:
        verdict = "Gaussian, S within squeezing bound"
    out["%s|%d" % (r["db"], r["run"])] = dict(driven=r["driven"], **s)
    print("%-26s %6d %-7s %7.4f %8.3f %9.3f %9.3f  %s"
          % (r["db"][:26], r["run"], "DRIVEN" if r["driven"] else "-", s["S"], s["ratio"],
             s["kurt_major"], s["kurt_minor"], verdict))
json.dump(out, open(OUT, "w"), indent=1)
print("\nwrote", OUT)
