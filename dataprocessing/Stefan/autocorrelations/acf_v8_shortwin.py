# -*- coding: utf-8 -*-
"""Squeezing in short windows: does slow frequency noise wash out the driven-blob asymmetry?

v8 ring-up/ring-down 27kk (runs 1858-1861).  Driven and undriven segments as in acf_driven_blob.py,
15 kHz spur notched, normalised by the run's undriven variance.  Each segment is cut into windows of
length W; every window is re-referenced to its OWN mean (drive) phase and mean, so drifts slower than W
drop out.  Per W, pooled over windows:
  fixed axis   v_par / v_perp along / across the window's own drive direction
  free axis    lambda_max / lambda_min of the window covariance and the major-axis angle to the drive
The undriven segments get identical treatment: their ratios are the finite-window estimator bias.
"""
import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import acf_core as A

DB, RUNS = "CD12_B5_F4v8.db", (1858, 1859, 1860, 1861)
SMOOTH_MS, TRIM, SPUR_HZ, SPUR_BW = 20.0, 0.30, 15001.2, 600.0
WMS = (1, 2, 5, 10, 20, 50, 100, 1e9)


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


def windows(segs, nw):
    """Per window: (v_par, v_perp, cov, lam_max, lam_min, major-axis angle to drive, mean phase)."""
    r = []
    for z in segs:
        m = len(z) if nw >= len(z) else nw
        for k in range(len(z) // m):
            w = z[k * m:(k + 1) * m]
            mu = w.mean()
            dz = (w - mu) * np.exp(-1j * np.angle(mu))
            C = np.cov(dz.real, dz.imag)
            ev, V = np.linalg.eigh(C)
            ang = np.degrees(np.arctan2(V[1, 1], V[0, 1]))
            ang = (ang + 90) % 180 - 90
            r.append((C[0, 0], C[1, 1], C[0, 1], ev[1], ev[0], ang, np.angle(mu), len(w)))
    return np.array(r)


segs = {"driven": [], "undriven": []}
for run in RUNS:
    d = A.load_fast(DB, run, maxsamp=2000000)
    s = segments(d)
    dt = d["dt"]
    un = [notch(u, dt) for u in s["undriven"]]
    vth = np.mean([np.mean(np.abs(u - u.mean()) ** 2) for u in un]) / 2.0
    segs["undriven"] += [u / np.sqrt(vth) for u in un]
    segs["driven"] += [notch(v, dt) / np.sqrt(vth) for v in s["driven"]]
    print("run %d: %d driven, %d undriven segments, %.0f ms each, dt %.2f us"
          % (run, len(s["driven"]), len(s["undriven"]), np.median([len(v) for v in s["driven"]]) * dt * 1e3, dt * 1e6),
          flush=True)

out, R = {}, {}
for W in WMS:
    nw = int(W * 1e-3 / dt)
    o = {}
    for kind in ("driven", "undriven"):
        q = windows(segs[kind], nw)
        wt = q[:, 7]
        vp, vq = np.average(q[:, 0], weights=wt), np.average(q[:, 1], weights=wt)
        er = q[:, 3] / q[:, 4]
        # bootstrap over windows for the fixed-axis ratio
        rng = np.random.default_rng(0)
        bs = [np.average(q[i, 0], weights=wt[i]) / np.average(q[i, 1], weights=wt[i])
              for i in (rng.integers(0, len(q), len(q)) for _ in range(300))]
        o[kind] = dict(nwin=len(q), v_par=vp, v_perp=vq, ratio=vp / vq, ratio_err=float(np.std(bs)),
                       eig_ratio=float(np.exp(np.mean(np.log(er)))), angle_med=float(np.median(q[:, 5])),
                       phase_std_deg=float(np.degrees(np.std(np.unwrap(q[:, 6])))))
        R[(W, kind)] = q
    o["eig_ratio_debiased"] = o["driven"]["eig_ratio"] / o["undriven"]["eig_ratio"]
    out["full" if W > 1e8 else "%g ms" % W] = o
    print("W=%-8s driven v_par/v_perp=%.3f+-%.3f (undriven %.3f)  eig %.3f / %.3f -> %.3f  angle %+.0f deg  nwin %d"
          % ("full" if W > 1e8 else "%g ms" % W, o["driven"]["ratio"], o["driven"]["ratio_err"], o["undriven"]["ratio"],
             o["driven"]["eig_ratio"], o["undriven"]["eig_ratio"], o["eig_ratio_debiased"],
             o["driven"]["angle_med"], o["driven"]["nwin"]), flush=True)
json.dump(out, open("acf_v8_shortwin.json", "w"), indent=1)

lab = ["%g" % W if W < 1e8 else "full" for W in WMS]
x = np.arange(len(WMS))
g = lambda k, f: [out["full" if W > 1e8 else "%g ms" % W][k][f] for W in WMS]
fig, axs = plt.subplots(1, 3, figsize=(16, 4.6))
a = axs[0]
a.errorbar(x, g("driven", "ratio"), g("driven", "ratio_err"), fmt="o-", color="C3", label="driven")
a.errorbar(x, g("undriven", "ratio"), g("undriven", "ratio_err"), fmt="s-", color="C0", label="undriven (control)")
a.axhline(1, color="0.6", lw=0.8)
a.set_xticks(x); a.set_xticklabels(lab); a.set_xlabel("window W (ms)")
a.set_ylabel(r"$v_\parallel/v_\perp$ (axis = window's own drive phase)")
a.set_title("v8 27kk, 136 mK: fixed-axis asymmetry vs window", fontsize=10); a.legend(fontsize=8); a.grid(alpha=0.3)
a = axs[1]
a.plot(x, g("driven", "eig_ratio"), "o-", color="C3", label=r"driven $\lambda_{max}/\lambda_{min}$")
a.plot(x, g("undriven", "eig_ratio"), "s-", color="C0", label="undriven (estimator bias)")
a.plot(x, [out["full" if W > 1e8 else "%g ms" % W]["eig_ratio_debiased"] for W in WMS], "^-", color="k",
       label="driven / undriven")
a.axhline(1, color="0.6", lw=0.8)
a.set_xticks(x); a.set_xticklabels(lab); a.set_xlabel("window W (ms)"); a.set_ylabel("principal-axis ratio")
a.set_title("free-axis ellipticity per window (geometric mean)", fontsize=10); a.legend(fontsize=8); a.grid(alpha=0.3)
a = axs[2]
for W, c in ((5, "C1"), (20, "C2"), (1e9, "C3")):
    q = R[(W, "driven")]
    a.hist(q[:, 5], bins=36, range=(-90, 90), density=True, histtype="step", lw=1.5, color=c,
           label="driven, W=%s" % ("full" if W > 1e8 else "%g ms" % W))
q = R[(20, "undriven")]
a.hist(q[:, 5], bins=36, range=(-90, 90), density=True, histtype="step", lw=1.2, color="C0", ls="--", label="undriven, W=20 ms")
a.set_xlabel("major axis angle to drive (deg)"); a.set_ylabel("density")
a.set_title("orientation of the per-window ellipse", fontsize=10); a.legend(fontsize=8); a.grid(alpha=0.3)
fig.tight_layout(); fig.savefig("acf_v8_shortwin.png", dpi=130)
print("wrote acf_v8_shortwin.png")
