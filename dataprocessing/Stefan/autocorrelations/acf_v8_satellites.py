# -*- coding: utf-8 -*-
"""Two-sided complex spectrum of the driven-branch fluctuations: are the satellites there?

In the drive frame the demodulator sits at omega_F, so [H]'s satellites at omega_F +- omega_j
appear at +-omega_j in the spectrum of the COMPLEX fluctuation dz = dx_par + i dx_perp.  A real
(single-quadrature) spectrum folds the two together; the complex one separates them, and their
height ratio is [H] Eq. (12),

    I(+) / I(-) = 1 / tanh^2(phi)      (high-amplitude state)

which is the quantity their Fig. 2(d) plots.  The undriven branch of the same traces must show
neither peak, which is the control.

The peak is narrow, so the spectra are Welch-averaged over all segments of all runs in the group
and then examined on a linear frequency axis around the candidate omega_j.
"""
import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import acf_core as A

GROUPS = [("CD12_B5_F4v8.db|ringupringdown_#kk_#mV_singledot_temp=#mk_", "v8 27kk", 15303.0),
          ("CD12_B5_F4v9.db|ringupringdown_#k_#mVg#drive_singledot_temp=#mk_", "v9 drive", 10113.0)]
SMOOTH_MS, TRIM, NSIG, SEG = 20.0, 0.30, 5.0, 1 << 15
OUT = "acf_v8_satellites.json"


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
        if t - s < SEG:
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
        out["driven" if hi[(s + t) // 2] else "undriven"].append(dz - dz.mean())
    return d["dt"], out


def cpsd(v, dt, seg=SEG):
    """Two-sided complex spectrum: +f and -f are physically distinct for complex dz."""
    w = np.hanning(seg)
    P = np.zeros(seg)
    n = 0
    for i in range(len(v) // seg):
        P += np.abs(np.fft.fft(v[i * seg:(i + 1) * seg] * w)) ** 2
        n += 1
    if n == 0:
        return None, None
    P /= n * (w ** 2).sum() / dt
    f = np.fft.fftfreq(seg, dt)
    o = np.argsort(f)
    return f[o], P[o]


out = {}
fig, axs = plt.subplots(len(GROUPS), 2, figsize=(13.5, 4.6 * len(GROUPS)))
axs = np.atleast_2d(axs)
groups = json.load(open("acf_groups.json"))
for gi, (key, lab, wguess) in enumerate(GROUPS):
    db = key.split("|", 1)[0]
    acc, dt = {"driven": [], "undriven": []}, None
    for run in groups[key]:
        try:
            dt, s = segs(db, run)
        except Exception:
            continue
        if not s["driven"] or not s["undriven"]:
            continue
        vth = np.mean([np.mean(np.abs(u) ** 2) for u in s["undriven"]]) / 2.0
        for br in ("driven", "undriven"):
            for x in s[br]:
                f, P = cpsd(x / np.sqrt(vth), dt)
                if P is not None:
                    acc[br].append(P)
    if not acc["driven"]:
        continue
    M = {b: np.mean(acc[b], 0) for b in acc}
    sm = lambda P, n=9: np.convolve(P, np.ones(n) / n, "same")
    D, U = sm(M["driven"]), sm(M["undriven"])
    band = (np.abs(f) > 0.45 * wguess) & (np.abs(f) < 2.2 * wguess)
    pk = float(f[band][int(np.argmax(D[band]))])
    wj = abs(pk)

    def height(P, fc, bw=400.0):
        m = (f > fc - bw) & (f < fc + bw)
        side = ((f > fc - 5 * bw) & (f < fc - 2 * bw)) | ((f > fc + 2 * bw) & (f < fc + 5 * bw))
        return float(P[m].max() - np.median(P[side])), float(np.median(P[side]))

    hp, bp = height(D, +wj)
    hm, bm = height(D, -wj)
    up, _ = height(U, +wj)
    um, _ = height(U, -wj)
    ratio = hp / hm if hm > 0 else np.nan
    phi = 0.5 * np.arctanh(min(0.999, 1 / np.sqrt(ratio))) if ratio > 1 else \
        -0.5 * np.arctanh(min(0.999, np.sqrt(ratio)))
    print("\n%s: omega_j = %.0f Hz" % (lab, wj))
    print("   driven   I(+) = %.3g   I(-) = %.3g   ratio = %.3f  -> phi = %+.4f"
          % (hp, hm, ratio, phi))
    print("   undriven I(+) = %.3g   I(-) = %.3g   (control, should be ~0)" % (up, um))
    print("   driven/undriven peak contrast: %.1fx (+), %.1fx (-)"
          % (hp / up if up > 0 else np.inf, hm / um if um > 0 else np.inf))
    out[key] = dict(label=lab, omega_j_Hz=wj, I_plus=hp, I_minus=hm, ratio=float(ratio),
                    phi=float(phi), undriven_plus=up, undriven_minus=um, nseg=len(acc["driven"]))
    ax = axs[gi, 0]
    k = np.abs(f) < 2.5 * wj
    ax.semilogy(f[k] * 1e-3, D[k], "-", color="C3", lw=1.0, label="driven")
    ax.semilogy(f[k] * 1e-3, U[k], "-", color="C0", lw=0.9, alpha=0.7, label="undriven")
    for s_ in (+1, -1):
        ax.axvline(s_ * wj * 1e-3, color="k", ls=":", lw=1.0)
    ax.set_xlabel("frequency offset from drive (kHz)", fontsize=10)
    ax.set_ylabel("PSD (normalised)", fontsize=10)
    ax.set_title(r"%s: two-sided spectrum of $\delta z$, $\omega_j$ = %.1f kHz"
                 % (lab, wj * 1e-3), fontsize=9)
    ax.legend(fontsize=8); ax.grid(alpha=0.3)
    ax = axs[gi, 1]
    for s_, c, nm in ((+1, "C3", "+$\\omega_j$"), (-1, "C2", "-$\\omega_j$")):
        m = np.abs(f - s_ * wj) < 1500
        ax.plot((f[m] - s_ * wj), D[m], "-", color=c, lw=1.3, label="driven %s" % nm)
        ax.plot((f[m] - s_ * wj), U[m], "--", color=c, lw=0.8, alpha=0.6)
    ax.set_xlabel(r"$f \mp \omega_j$ (Hz)", fontsize=10)
    ax.set_ylabel("PSD (normalised)", fontsize=10)
    ax.set_title("%s: satellites overlaid, $I_+/I_-$ = %.2f" % (lab, ratio), fontsize=9)
    ax.legend(fontsize=8); ax.grid(alpha=0.3)
json.dump(out, open(OUT, "w"), indent=1)
fig.tight_layout(); fig.savefig("acf_v8_satellites.png", dpi=150)
print("\nwrote acf_v8_satellites.png, %s" % OUT)
