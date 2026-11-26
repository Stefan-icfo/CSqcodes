# -*- coding: utf-8 -*-
"""Energy-frequency correlation on the undriven time traces (method: kerr_corr_core).  Per run: spectrum ->
line centre fc, HWHM G_L, peak and floor; z re-referenced to fc, band-limited (Gaussian, sigma = SIG*G_L);
X(tau) and <f|E> per burst, cached in kerr_corr.npz.  Background sets borrow the line parameters of their
signal set, so their X is in the same units."""
import os, sys, json, numpy as np
import acf_core as A, kerr_corr_core as Q

V3, V8, V23 = "CD12_B5_F4v3.db", "CD12_B5_F4v8.db", "CD12_B5_F4v23_23_10_25_repaired.db"
v23 = json.load(open("acf_v23.json"))
SETS = {"A": (V3, [380, 381, 382, 383, 384, 385], 400., 427., None),
        "A_bg": (V3, [388, 389, 391], None, None, "A"),
        "C": (V8, [1808, 1809, 1810, 1811], 4920., 3960., None),
        "C_bg": (V8, [1793, 1794, 1795, 1796], None, None, "C")}
for s, r0 in ((1, 55), (2, 71), (3, 87), (5, 116), (6, 135), (7, 151)):
    SETS["v23_%d" % s] = (V23, list(range(r0, r0 + 5)), v23[str(s)]["f0_Hz"], v23[str(s)]["Gamma_spec_Hz"], None)
SETS["v23_4"] = (V23, list(range(100, 105)), None, None, "v23_1")
SIG, NL, CACHE = (3.0, 6.0), 600, "kerr_corr.npz"


def run_stats(db, run, fc, g):
    d = A.load(db, run)
    bs = [(i, j) for i, j in d["bursts"] if j - i > 1 << 15]
    z = [d["x"][i:j] + 1j * d["y"][i:j] for i, j in bs]
    seg = 1 << int(np.clip(np.round(np.log2(20 / (g * d["dt"]))), 10, 15))
    f, P = Q.psd(np.concatenate([u - u.mean() for u in z]), d["dt"], seg)
    o = dict(dt=d["dt"], T=d["T_mK"], f=f, P=P, nb=len(z), L=np.mean([len(u) for u in z]))
    return o, z


if __name__ == "__main__":
    C = dict(np.load(CACHE, allow_pickle=True)) if os.path.exists(CACHE) else {}
    for key in (sys.argv[1:] or SETS):
        db, runs, fc0, g0, ref = SETS[key]
        for r in runs:
            tag = "%s_%d" % (key, r)
            if tag + "_X0" in C:
                continue
            try:
                o, z = run_stats(db, r, fc0 or 1.0, g0 or 1e3)
            except Exception as e:
                print(tag, "skipped:", e, flush=True)
                continue
            if ref:
                fc, g, a, b = (float(C["%s_%s" % (ref, k)]) for k in ("fc", "g", "a", "b"))
            else:
                a, fc, g, b = Q.linefit(o["f"], o["P"], fc0, g0, max(6 * g0, 3000))
            m0 = max(1, int(round(0.15 / (2 * np.pi * g * o["dt"]))))
            for si, s in enumerate(SIG):
                S = [Q.stats(Q.band(u, o["dt"], fc, s * g), o["dt"], NL, m0) for u in z]
                for k in ("X", "C", "n", "s"):
                    C["%s_%s%d" % (tag, k, si)] = np.array([v[k] for v in S])
                C["%s_E%d" % (tag, si)] = np.array([v["E"] for v in S])
            C.update({"%s_%s" % (tag, k): v for k, v in o.items()})
            C.update({"%s_%s" % (tag, k): v for k, v in dict(fc=fc, g=g, a=a, b=b, m0=m0).items()})
            np.savez(CACHE, **C)
            print("%s: %d bursts, dt %.2f us, fc %+.0f Hz, G_L %.0f Hz, peak/floor %.2f, T %.0f mK"
                  % (tag, o["nb"], o["dt"] * 1e6, fc, g, a / b, o["T"]), flush=True)
        rr = [r for r in runs if "%s_%d_X0" % (key, r) in C]
        if rr and not ref:
            for k in ("fc", "g", "a", "b"):
                C["%s_%s" % (key, k)] = np.median([float(C["%s_%d_%s" % (key, r, k)]) for r in rr])
            np.savez(CACHE, **C)
