# -*- coding: utf-8 -*-
"""Show the asymmetric driven blob: pooled driven branch vs its own undriven control.

For each run the driven segment is rotated so the drive lies along +x (giving [H]'s in-phase x1
and quadrature x2), normalised by that run's undriven variance, and pooled across the group.  The
undriven segments get the same treatment and serve as the same-trace control.

A 23% variance asymmetry is only ~11% in width and hard to see in a scatter, so the third panel
plots the variance as a function of projection angle,

    var(theta) = v_par cos^2(theta) + v_perp sin^2(theta) + 2 c sin(theta) cos(theta),

where the asymmetry appears as a cos(2 theta) modulation about 1 -- flat for the undriven branch.
"""
import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import acf_core as A

GROUPS = [("CD12_B5_F4v9.db|ringupringdown_#k_#mVg#drive_singledot_temp=#mk_", "v9 drive"),
          ("CD12_B5_F4v8.db|ringupringdown_#kk_#mV_singledot_temp=#mk_", "v8 27kk")]
SMOOTH_MS, TRIM, NSIG, NPT = 20.0, 0.30, 5.0, 9000


DT = None


def segments(db, run):
    global DT
    d = A.load_fast(db, run, maxsamp=2000000)
    DT = d["dt"]
    z = d["x"] + 1j * d["y"]
    n = max(1, int(SMOOTH_MS * 1e-3 / d["dt"]))
    a = np.convolve(np.abs(z), np.ones(n) / n, "same")
    thr = 0.5 * (np.percentile(a, 5) + np.percentile(a, 95))
    hi = a > thr
    e = np.flatnonzero(np.diff(hi.astype(int)) != 0) + 1
    out = {"driven": [], "undriven": []}
    for s, t in zip(np.r_[0, e], np.r_[e, len(z)]):
        if t - s < 5000:
            continue
        w = int((t - s) * TRIM)
        zz = z[s + w:t - w]
        if len(zz) < 2000:
            continue
        mu = zz.mean()
        dz = (zz - mu) * (np.exp(-1j * np.angle(mu)) if abs(mu) > 0 else 1.0)
        for _ in range(3):
            k = np.abs(dz) < NSIG * np.sqrt(np.mean(np.abs(dz) ** 2))
            dz = dz[k]
        out["driven" if hi[(s + t) // 2] else "undriven"].append(dz - dz.mean())
    return out


SPUR_HZ, SPUR_BW = 15001.2, 600.0


def notch(v, dt, f0=SPUR_HZ, bw=SPUR_BW):
    """Remove the fixed 15 kHz instrumental spur (see acf_ring_peakscale.py)."""
    F = np.fft.fft(v)
    f = np.fft.fftfreq(len(v), dt)
    F[np.abs(np.abs(f) - f0) < bw] = 0
    return np.fft.ifft(F)


groups = json.load(open("acf_groups.json"))
fig, axs = plt.subplots(len(GROUPS), 3, figsize=(14.5, 4.6 * len(GROUPS)))
axs = np.atleast_2d(axs)
for gi, (key, lab) in enumerate(GROUPS):
    D, U, DN = [], [], []
    for run in groups[key]:
        try:
            s = segments(key.split("|", 1)[0], run)
        except Exception:
            continue
        if not s["driven"] or not s["undriven"]:
            continue
        vth = np.mean([np.mean(np.abs(u) ** 2) for u in s["undriven"]]) / 2.0
        vthn = np.mean([np.mean(np.abs(notch(u, DT)) ** 2) for u in s["undriven"]]) / 2.0
        D += [d / np.sqrt(vth) for d in s["driven"]]
        U += [u / np.sqrt(vth) for u in s["undriven"]]
        DN += [notch(d, DT) / np.sqrt(vthn) for d in s["driven"]]
    d, u, dn = np.concatenate(D), np.concatenate(U), np.concatenate(DN)
    vp, vq = np.var(d.real), np.var(d.imag)
    up, uq = np.var(u.real), np.var(u.imag)
    phi = -0.25 * np.log(vp / vq)
    print("%s: driven n=%d  v_par=%.4f v_perp=%.4f  ratio=%.4f  phi=%+.4f"
          % (lab, len(d), vp, vq, vp / vq, phi))
    print("%s: undriven n=%d  v_par=%.4f v_perp=%.4f  ratio=%.4f"
          % (" " * len(lab), len(u), up, uq, up / uq))
    np_, nq_ = np.var(dn.real), np.var(dn.imag)
    print("%s: notched v_par=%.4f v_perp=%.4f  ratio=%.4f"
          % (" " * len(lab), np_, nq_, np_ / nq_))
    lim = 3.6
    for j, (v, name) in enumerate(((dn, "driven (spur notched)"),
                                   (u, "undriven (control)"))):
        ax = axs[gi, j]
        sub = v[:: max(1, len(v) // NPT)]
        ax.plot(sub.real, sub.imag, ".", ms=1.2, color="0.45", alpha=0.30, zorder=1)
        cov = np.cov(np.vstack([v.real, v.imag]))
        w, U2 = np.linalg.eigh(cov)
        th = np.linspace(0, 2 * np.pi, 200)
        for kk, ls, nm in ((1, "-", r"data $1\sigma$"), (2, "--", r"data $2\sigma$")):
            e2 = (U2 * np.sqrt(w)).dot(np.vstack([np.cos(th), np.sin(th)])) * kk
            ax.plot(e2[0], e2[1], ls, color="C3", lw=2.0, zorder=5, label=nm)
        ax.plot(np.cos(th), np.sin(th), ":", color="deepskyblue", lw=3.2, zorder=6,
                label="undriven thermal (radius 1)")
        ax.legend(fontsize=7, loc="upper right")
        ax.set_aspect("equal"); ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
        ax.set_xlabel(r"$\delta x_\parallel$  (in phase with drive)", fontsize=10)
        ax.set_ylabel(r"$\delta x_\perp$  (quadrature)", fontsize=10)
        ax.set_title("%s  %s\n$v_\\parallel/v_\\perp$ = %.4f"
                     % (lab, name, (np_ / nq_) if j == 0 else (up / uq)), fontsize=9)
        ax.grid(alpha=0.3)
    ax = axs[gi, 2]
    th = np.linspace(0, np.pi, 90)
    for v, name, col, ls in ((d, "driven (raw)", "C3", "--"),
                             (dn, "driven, 15 kHz spur notched", "C1", "-"),
                             (u, "undriven control", "C0", "-")):
        var = [np.var(v.real * np.cos(t) + v.imag * np.sin(t)) for t in th]
        ax.plot(np.degrees(th), var, ls, color=col, lw=1.8, label=name)
    ax.axhline(1.0, color="0.5", lw=1)
    ax.set_xlabel(r"projection angle $\theta$ (deg)", fontsize=10)
    ax.set_ylabel(r"variance / undriven", fontsize=10)
    ax.set_title("%s: variance vs angle\n$\\varphi$ = %+.4f" % (lab, phi), fontsize=9)
    ax.legend(fontsize=8); ax.grid(alpha=0.3)
fig.tight_layout(); fig.savefig("acf_driven_blob.png", dpi=150)
print("\nwrote acf_driven_blob.png")
