# -*- coding: utf-8 -*-
"""Closer look at the v8 ring-up/ring-down driven branch: is the excess squeezing or phase noise?

Both inflate the quadrature x2 relative to the in-phase x1, so the variances alone cannot
separate them.  Their DYNAMICS differ:

  squeezing ([H] Eqs. 6-7)  the fluctuations about the driven state oscillate at omega_j, which
                            is exactly what produces the satellite peaks at omega_F +- omega_j.
                            So the driven-branch fluctuation spectrum should show a pair of peaks
                            absent from the undriven branch.
  LO / drive phase noise    displaces the state along x2 by A*dphi, carrying the oscillator's own
                            (typically 1/f, slow) spectrum with no feature at omega_j, and scales
                            as the coherent amplitude A^2.

This computes, per group and per branch, the spectra of dx_par and dx_perp in the frame where the
drive lies along +x, normalised to the undriven level, and looks for a peak in dx_perp/dx_par.
Also reported: the excess variance against the coherent amplitude A^2, which distinguishes the
phase-noise scaling.
"""
import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import acf_core as A

GROUPS = [("CD12_B5_F4v8.db|ringupringdown_#kk_#mV_singledot_temp=#mk_", "v8 27kk"),
          ("CD12_B5_F4v9.db|ringupringdown_#k_#mVg#drive_singledot_temp=#mk_", "v9 drive")]
SMOOTH_MS, TRIM, NSIG, SEG = 20.0, 0.30, 5.0, 1 << 14
OUT = "acf_v8_driven.json"


def segs(db, run):
    d = A.load_fast(db, run, maxsamp=2000000)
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
        if len(zz) < SEG:
            continue
        mu = zz.mean()
        dz = (zz - mu) * (np.exp(-1j * np.angle(mu)) if abs(mu) > 0 else 1.0)
        for _ in range(3):
            k = np.abs(dz) < NSIG * np.sqrt(np.mean(np.abs(dz) ** 2))
            dz = dz[k]
        out["driven" if hi[(s + t) // 2] else "undriven"].append(
            dict(dz=dz - dz.mean(), amp=float(abs(mu))))
    return d["dt"], out


def psd(v, dt, seg=SEG):
    w = np.hanning(seg)
    P = np.zeros(seg // 2 + 1)
    n = 0
    for i in range(len(v) // seg):
        P += np.abs(np.fft.rfft(v[i * seg:(i + 1) * seg] * w)) ** 2
        n += 1
    if n == 0:
        return None, None
    P /= n * (w ** 2).sum() / dt
    return np.fft.rfftfreq(seg, dt), P


out = {}
fig, axs = plt.subplots(len(GROUPS), 2, figsize=(13, 4.6 * len(GROUPS)))
axs = np.atleast_2d(axs)
for gi, (key, lab) in enumerate(GROUPS):
    db = key.split("|", 1)[0]
    acc = {"driven": {"par": [], "perp": []}, "undriven": {"par": [], "perp": []}}
    amps, dt = [], None
    for run in json.load(open("acf_groups.json"))[key]:
        try:
            dt, s = segs(db, run)
        except Exception:
            continue
        if not s["driven"] or not s["undriven"]:
            continue
        vth = np.mean([np.mean(np.abs(u["dz"]) ** 2) for u in s["undriven"]]) / 2.0
        for br in ("driven", "undriven"):
            for x in s[br]:
                d2 = x["dz"] / np.sqrt(vth)
                for nm, comp in (("par", d2.real), ("perp", d2.imag)):
                    f, P = psd(comp, dt)
                    if P is not None:
                        acc[br][nm].append(P)
        amps.append((np.mean([x["amp"] for x in s["driven"]]) ** 2 / vth,
                     np.var(np.concatenate([x["dz"].real for x in s["driven"]])) / vth,
                     np.var(np.concatenate([x["dz"].imag for x in s["driven"]])) / vth))
    f = np.fft.rfftfreq(SEG, dt)
    M = {br: {nm: np.mean(acc[br][nm], 0) for nm in ("par", "perp")} for br in acc}
    ax = axs[gi, 0]
    for br, ls in (("driven", "-"), ("undriven", "--")):
        for nm, c in (("par", "C0"), ("perp", "C3")):
            ax.loglog(f[1:], M[br][nm][1:], ls, color=c, lw=1.2,
                      label=r"%s $\delta x_{%s}$" % (br, r"\parallel" if nm == "par" else r"\perp"))
    ax.set_xlabel("frequency (Hz)", fontsize=10)
    ax.set_ylabel("PSD (normalised)", fontsize=10)
    ax.set_title("%s: fluctuation spectra about the driven state" % lab, fontsize=9)
    ax.legend(fontsize=7); ax.grid(alpha=0.3, which="both")
    ax = axs[gi, 1]
    r_dr = M["driven"]["perp"] / M["driven"]["par"]
    r_un = M["undriven"]["perp"] / M["undriven"]["par"]
    ax.semilogx(f[1:], r_dr[1:], "-", color="C3", lw=1.4, label="driven")
    ax.semilogx(f[1:], r_un[1:], "--", color="C0", lw=1.2, label="undriven")
    ax.axhline(1, color="0.5", lw=1)
    k = (f > 20) & (f < 20000)
    pk = f[k][int(np.argmax(r_dr[k]))]
    ax.axvline(pk, color="k", ls=":", lw=1.2, label="peak %.0f Hz" % pk)
    ax.set_xlabel("frequency (Hz)", fontsize=10)
    ax.set_ylabel(r"$S_\perp/S_\parallel$", fontsize=10)
    ax.set_title("%s: quadrature/in-phase ratio (peak = $\\omega_j$?)" % lab, fontsize=9)
    ax.legend(fontsize=7); ax.grid(alpha=0.3, which="both")
    a = np.array(amps)
    print("\n%s: %d runs" % (lab, len(a)))
    print("   A^2/vth = %.4g,  v_par = %.4f,  v_perp = %.4f,  ratio = %.4f"
          % (a[:, 0].mean(), a[:, 1].mean(), a[:, 2].mean(), a[:, 1].mean() / a[:, 2].mean()))
    print("   excess: par %+.4f  perp %+.4f  (above undriven)  ->  perp excess / A^2 = %.3g"
          % (a[:, 1].mean() - 1, a[:, 2].mean() - 1, (a[:, 2].mean() - 1) / a[:, 0].mean()))
    print("   S_perp/S_par peaks at %.0f Hz (value %.3f)" % (pk, r_dr[k].max()))
    out[key] = dict(label=lab, nrun=len(a), A2_over_vth=float(a[:, 0].mean()),
                    v_par=float(a[:, 1].mean()), v_perp=float(a[:, 2].mean()),
                    peak_Hz=float(pk), peak_ratio=float(r_dr[k].max()))
json.dump(out, open(OUT, "w"), indent=1)
fig.tight_layout(); fig.savefig("acf_v8_driven.png", dpi=150)
print("\nwrote acf_v8_driven.png, %s" % OUT)
