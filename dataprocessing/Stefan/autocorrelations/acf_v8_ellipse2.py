# -*- coding: utf-8 -*-
"""Satellite-band ellipse with the driven segments' OWN floor, v8 27kk (runs 1858-1861).

Covariance of z restricted to |f| = w_j +- HB, minus the covariance in flanking bands
|f| = w_j +- [HB+GAP, HB+GAP+FW] (scaled by bandwidth), both as full 2x2 matrices, so any anisotropic floor
(e.g. drive-amplitude noise along par) is removed too.  Same procedure on the undriven segments = null test.
Axes referenced to each driven segment's coherent response."""
import json, numpy as np
import acf_core as A

DB, RUNS = "CD12_B5_F4v8.db", (1858, 1859, 1860, 1861)
SMOOTH_MS, TRIM, WJ = 20.0, 0.30, 29.70e3
LINES = (-29.71e3, 30.0e3, -30.0e3, 15.0012e3, -15.0012e3)
CUTS = [(1.2e3, 0.3e3, 1.2e3), (0.6e3, 0.6e3, 0.6e3), (1.2e3, 0.6e3, 2.4e3)]   # HB, GAP, FW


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


def bandcov(Z, f, mask):
    F = np.where(mask, Z, 0)
    for fl in LINES:
        F[np.abs(f - fl) < 30] = 0
    b = np.fft.ifft(F)
    return np.cov(b.real, b.imag), mask.sum()


def ellipse(C):
    ev, V = np.linalg.eigh(C)
    ang = (np.degrees(np.arctan2(V[1, 1], V[0, 1])) + 90) % 180 - 90
    return C[0, 0] / C[1, 1], ev, ang


res = {c: {"driven": [], "undriven": []} for c in CUTS}
for run in RUNS:
    d = A.load_fast(DB, run, maxsamp=2000000)
    s = segments(d)
    for kind in ("driven", "undriven"):
        for z in s[kind]:
            ph = np.exp(-1j * np.angle(z.mean())) if kind == "driven" else 1.0
            Z, f = np.fft.fft((z - z.mean()) * ph), np.fft.fftfreq(len(z), d["dt"])
            af = np.abs(np.abs(f) - WJ)
            for hb, gap, fw in CUTS:
                Cs, ns = bandcov(Z, f, af <= hb)
                Cf, nf = bandcov(Z, f, (af > hb + gap) & (af <= hb + gap + fw))
                res[(hb, gap, fw)][kind].append((Cs, Cf * ns / nf, Cf / nf))
    print("run", run, flush=True)

out = {}
for c in CUTS:
    o = {}
    for kind in ("driven", "undriven"):
        S = [cs - cf for cs, cf, _ in res[c][kind]]
        F = [cf for _, cf, _ in res[c][kind]]
        Sm, Fm = np.mean(S, 0), np.mean(F, 0)
        r, ev, ang = ellipse(Sm)
        o[kind] = dict(signal_par=float(Sm[0, 0]), signal_perp=float(Sm[1, 1]), signal_cov=float(Sm[0, 1]),
                       ratio=float(r), angle=float(ang),
                       runs=[float(x[0, 0] / x[1, 1]) for x in S],
                       floor_ratio_par_perp=float(Fm[0, 0] / Fm[1, 1]), floor_over_signal=float(np.trace(Fm) / np.trace(Sm)))
    key = "band +-%.1f, gap %.1f, flank %.1f kHz" % tuple(x / 1e3 for x in c)
    out[key] = o
    dr, un = o["driven"], o["undriven"]
    print("%s:\n  driven  v_par/v_perp = %.3f  runs %s  angle %+.0f  floor par/perp %.3f  floor/signal %.2f"
          "\n  undriven signal par %.2e perp %.2e (driven %.2e %.2e)  floor par/perp %.3f"
          % (key, dr["ratio"], np.round(dr["runs"], 3), dr["angle"], dr["floor_ratio_par_perp"], dr["floor_over_signal"],
             un["signal_par"], un["signal_perp"], dr["signal_par"], dr["signal_perp"], un["floor_ratio_par_perp"]))
json.dump(out, open("acf_v8_ellipse2.json", "w"), indent=1)
