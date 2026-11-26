# -*- coding: utf-8 -*-
"""Ring-up/ring-down: driven-branch quadrature variances against the undriven reference.

Each trace runs the drive for ~2 s and then off for ~1 s, so it carries its own thermal
reference with the same detection noise.  Splitting on the smoothed amplitude and rotating each
driven segment so the drive lies along +x gives [H]'s in-phase (x1) and quadrature (x2)
fluctuations directly, and the undriven segment gives the F = 0 normalisation.  [H] Eqs. (8)-(9):

    <dx1^2>/<dx^2>_th = (1 + e^{-4 phi})/2      >= 1/2   (the 50% squeezing limit)
    <dx2^2>/<dx^2>_th = (1 + e^{+4 phi})/2      >= 1

so the RATIO of the two is exactly e^{-4 phi} and is unbounded; the factor-of-two limit applies
to the squeezed quadrature measured against the undriven level, not to the ratio.  phi > 0 is the
high-amplitude state, phi < 0 the low-amplitude one, and phi = 0 (isotropic) is required when the
drive is off.

Samples beyond NSIG robust sigma are rejected iteratively: the driven segments contain occasional
switching outliers that otherwise dominate the fourth moment.
"""
import os, re, sys, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import acf_core as A

GROUPS = "acf_groups.json"
OUT = "acf_ring_branches.json"
SMOOTH_MS, TRIM, NSIG = 20.0, 0.30, 5.0


def robust(dz, nsig=NSIG, it=3):
    keep = np.ones(len(dz), bool)
    for _ in range(it):
        s = np.sqrt(np.mean(np.abs(dz[keep]) ** 2))
        keep = np.abs(dz) < nsig * s
    return keep


def branches(db, run):
    d = A.load_fast(db, run, maxsamp=2000000)
    z = d["x"] + 1j * d["y"]
    n = max(1, int(SMOOTH_MS * 1e-3 / d["dt"]))
    a = np.convolve(np.abs(z), np.ones(n) / n, "same")
    thr = 0.5 * (np.percentile(a, 5) + np.percentile(a, 95))
    hi = a > thr
    e = np.flatnonzero(np.diff(hi.astype(int)) != 0) + 1
    segs = [(s, t) for s, t in zip(np.r_[0, e], np.r_[e, len(z)]) if t - s > 5000]
    res = {"driven": [], "undriven": []}
    for s, t in segs:
        w = int((t - s) * TRIM)
        zz = z[s + w:t - w]
        if len(zz) < 2000:
            continue
        mu = zz.mean()
        dz = (zz - mu) * (np.exp(-1j * np.angle(mu)) if abs(mu) > 0 else 1.0)
        k = robust(dz)
        dz = dz[k] - dz[k].mean()
        kur = lambda v: float(np.mean(v ** 4) / np.var(v) ** 2 - 3)
        res["driven" if hi[(s + t) // 2] else "undriven"].append(
            dict(n=int(k.sum()), amp=float(abs(mu)), vpar=float(np.var(dz.real)),
                 vperp=float(np.var(dz.imag)), kpar=kur(dz.real), kperp=kur(dz.imag)))
    return d["name"], res


groups = {k: v for k, v in json.load(open(GROUPS)).items() if "ringupringdown" in k}
out = {}
print("%-24s %-34s %4s %7s %8s %9s %9s %9s %8s"
      % ("db", "experiment", "nrun", "A_d/A_u", "v||/vth", "vperp/vth", "ratio", "phi",
         "kurt||"))
for key, runs in sorted(groups.items()):
    db = key.split("|", 1)[0]
    rows = []
    for run in runs:
        try:
            nm, r = branches(db, run)
        except Exception:
            continue
        if not r["driven"] or not r["undriven"]:
            continue
        wm = lambda lst, k: float(np.sum([x["n"] * x[k] for x in lst])
                                  / np.sum([x["n"] for x in lst]))
        vth = 0.5 * (wm(r["undriven"], "vpar") + wm(r["undriven"], "vperp"))
        if vth <= 0:
            continue
        rows.append(dict(run=run, amp_d=wm(r["driven"], "amp"), amp_u=wm(r["undriven"], "amp"),
                         vpar=wm(r["driven"], "vpar") / vth,
                         vperp=wm(r["driven"], "vperp") / vth,
                         kpar=wm(r["driven"], "kpar"), kperp=wm(r["driven"], "kperp"),
                         u_iso=wm(r["undriven"], "vpar") / wm(r["undriven"], "vperp")))
    if not rows:
        continue
    f = lambda k: np.array([x[k] for x in rows])
    vp, vq = f("vpar"), f("vperp")
    ratio = vp / vq
    phi = -0.25 * np.log(ratio)
    sem = lambda v: float(np.std(v) / np.sqrt(len(v)))
    print("%-24s %-34s %4d %7.2f %8.3f %9.3f %9.4f %9.4f %8.2f"
          % (db[:24], key.split("|", 1)[1][:34], len(rows),
             float(np.mean(f("amp_d") / f("amp_u"))), vp.mean(), vq.mean(),
             ratio.mean(), phi.mean(), f("kpar").mean()))
    print("%-24s %-34s      %7s %8.3f %9.3f %9.4f %9.4f   iso_u=%.4f"
          % ("", "  +- (sem)", "", sem(vp), sem(vq), sem(ratio), sem(phi),
             float(np.mean(f("u_iso")))))
    out[key] = dict(nrun=len(rows), vpar=float(vp.mean()), vpar_sem=sem(vp),
                    vperp=float(vq.mean()), vperp_sem=sem(vq), ratio=float(ratio.mean()),
                    ratio_sem=sem(ratio), phi=float(phi.mean()), phi_sem=sem(phi),
                    kurt_par=float(f("kpar").mean()), kurt_perp=float(f("kperp").mean()),
                    undriven_isotropy=float(np.mean(f("u_iso"))),
                    amp_ratio=float(np.mean(f("amp_d") / f("amp_u"))), per_run=rows)
json.dump(out, open(OUT, "w"), indent=1)

ks = sorted(out, key=lambda k: out[k]["amp_ratio"])
fig, ax = plt.subplots(1, 2, figsize=(12, 4.4))
x = np.arange(len(ks))
ax[0].errorbar(x, [out[k]["vpar"] for k in ks], yerr=[out[k]["vpar_sem"] for k in ks],
               fmt="o", color="C0", label=r"$\langle\delta x_\parallel^2\rangle$ (in phase)")
ax[0].errorbar(x, [out[k]["vperp"] for k in ks], yerr=[out[k]["vperp_sem"] for k in ks],
               fmt="s", color="C3", label=r"$\langle\delta x_\perp^2\rangle$ (quadrature)")
ax[0].axhline(1.0, color="0.5", lw=1)
ax[0].axhline(0.5, color="k", ls="--", lw=1.2, label="50% squeezing limit [H]")
ax[0].set_xticks(x); ax[0].set_xticklabels([k.split("|")[0].split("_F4")[1][:4].strip(".")
                                            + "\n" + str(out[k]["nrun"]) + " runs" for k in ks],
                                           fontsize=7)
ax[0].set_ylabel("variance / undriven thermal", fontsize=11)
ax[0].set_title("driven branch, normalised to the undriven branch", fontsize=10)
ax[0].legend(fontsize=8); ax[0].grid(alpha=0.3)
ax[1].errorbar([out[k]["amp_ratio"] for k in ks], [out[k]["phi"] for k in ks],
               yerr=[out[k]["phi_sem"] for k in ks], fmt="o", color="C2")
ax[1].axhline(0, color="0.5", lw=1)
ax[1].set_xlabel(r"drive amplitude / undriven amplitude", fontsize=11)
ax[1].set_ylabel(r"squeezing parameter $\varphi$", fontsize=11)
ax[1].set_title(r"$\varphi=-\frac{1}{4}\ln(\langle\delta x_\parallel^2\rangle/"
                r"\langle\delta x_\perp^2\rangle)$", fontsize=10)
ax[1].grid(alpha=0.3)
fig.tight_layout(); fig.savefig("acf_ring_branches.png", dpi=150)
print("\nwrote acf_ring_branches.png, %s" % OUT)
