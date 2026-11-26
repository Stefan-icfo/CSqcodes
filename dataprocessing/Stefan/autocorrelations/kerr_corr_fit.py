# -*- coding: utf-8 -*-
"""Energy-frequency (model-free Kerr) result per set, from kerr_corr.npz.  Per burst x = Im X/eps^2 and
g1 = |C - C_noise|/eps, eps = band power minus the white floor in the band.  Fit x = A tmpl2(tau; g1, G_i),
A = K(nbar+1/2), G_i free or fixed.  Positive control: simulated Kerr mode with the set's line, damping, wandering and
noise through the same pipeline.  Errors: jackknife over bursts.  Simulations cached in kerr_corr_sim.npz."""
import os, sys, json, shutil, numpy as np
from scipy.optimize import curve_fit
import kerr_corr_core as Q
from kerr_corr import SETS, SIG, NL, v23

shutil.copy("kerr_corr.npz", "kerr_corr_read.npz")               # the data script may be rewriting the cache
D = dict(np.load("kerr_corr_read.npz", allow_pickle=True))
SC = "kerr_corr_sim.npz"
S = dict(np.load(SC, allow_pickle=True)) if os.path.exists(SC) else {}
F0 = dict(A=137.98e6, C=141.84e6, **{"v23_%d" % s: v23[str(s)]["osc0_MHz"] * 1e6 for s in range(1, 8)})
CLAIM = {"C": [("K+ #9", 79.0), ("K+ #8", 73.4), ("K_th #8", 48.2), ("K_th #9", -82.4), ("K- #9", -140.0)],
         "A": [("K+ #4", 469.0), ("K+ #6", 1552.0), ("K+ #1", 2796.0)]}
MODEL = dict(C=dict(gi=1025.0, wander=(2850.0, 10e-3)))          # G_i = energy decay; slow wandering (rms, tau) matching g1


def setpar(key):
    db, runs, _, _, ref = SETS[key]
    rr = [r for r in runs if "%s_%d_X0" % (key, r) in D]
    dts = [round(float(D["%s_%d_dt" % (key, r)]), 9) for r in rr]
    p = dict(runs=rr, dt=max(set(dts), key=dts.count), ref=ref or key,
             T=float(np.mean([D["%s_%d_T" % (key, r)] for r in rr])),
             nb=int(sum(D["%s_%d_nb" % (key, r)] for r in rr)), L=int(np.mean([D["%s_%d_L" % (key, r)] for r in rr])))
    p.update({k: float(D["%s_%s" % (p["ref"], k)]) for k in ("fc", "g", "a", "b")})
    p["nh"] = Q.nhalf(F0.get(p["ref"], 137e6), p["T"])
    return p


def norm(X, C, b, sig, tau, eps=None):
    cn = b * sig * np.sqrt(np.pi) * np.exp(-(np.pi * sig * tau) ** 2)
    e = C[:, 0].real - cn[0] if eps is None else np.full(len(C), eps)
    return X.imag / e[:, None] ** 2, np.abs(C - cn) / e[:, None], e


def data_curves(key, si=0):
    p = setpar(key)
    tau = np.arange(NL) * p["dt"]
    eps = np.mean(data_curves(p["ref"], si)[3]) if p["ref"] != key else None
    xs, gs, es, fe, ne = [], [], [], [], []
    for r in p["runs"]:
        t = "%s_%d" % (key, r)
        u = t if p["ref"] == key else p["ref"]
        g, b, dt = float(D[u + "_g"]), float(D[u + "_b"]), float(D[t + "_dt"])
        tr = np.arange(NL) * dt
        x, g1, e = norm(D[t + "_X%d" % si], D[t + "_C%d" % si], b, SIG[si] * g, tr, eps)
        xs += [np.interp(tau, tr, v) for v in x]
        gs += [np.interp(tau, tr, v) for v in g1]
        es += list(e)
        fe += list(D["%s_s%d" % (t, si)] / np.maximum(D["%s_n%d" % (t, si)], 1))
        ne += list(D["%s_n%d" % (t, si)])
    return tau, np.array(xs), np.array(gs), np.array(es), np.array(fe), np.array(ne), p


def fit(tau, xs, gs, gl, gi=None, g1=None):
    """A = K(nbar+1/2) (Hz), G_i (free if gi is None) on 0 < tau <= 4/(2 pi G_L); jackknife errors over bursts.
    g1: template |g1| (default: the bursts' own mean)."""
    m = (tau > 0) & (tau <= 4 / (2 * np.pi * gl))

    def one(x, g):
        g = g if g1 is None else g1
        if gi is not None:
            t = Q.tmpl2(tau[m], g[m], gi)
            return np.sum(x[m] * t) / np.sum(t * t), gi
        try:
            q, _ = curve_fit(lambda tt, A, gg: A * Q.tmpl2(tt, g[m], gg), tau[m], x[m], p0=(1.0, gl / 3),
                             bounds=([-1e6, 0.02 * gl], [1e6, 2 * gl]), maxfev=20000)
            return q[0], q[1]
        except Exception:
            return np.nan, np.nan

    A0, g0 = one(xs.mean(0), gs.mean(0))
    n = len(xs)
    jk = np.array([one(np.delete(xs, i, 0).mean(0), np.delete(gs, i, 0).mean(0)) for i in range(n)])
    err = np.sqrt((n - 1) / n * np.nansum((jk - np.nanmean(jk, 0)) ** 2, 0))
    return A0, err[0], g0, err[1]


def sim(key, Kn, seed=7, si=0, model=None):
    """Simulated version of set `key` through the same pipeline: tau, x, g1, eps, <f|E>, counts, f, PSD."""
    md = model or MODEL.get(key, {})
    gi, wa = md.get("gi", setpar(key)["g"]), md.get("wander")
    tag = "%s_%.1f_%.1f_%s_%d_%d" % (key, Kn, gi, wa, seed, si)
    ks = ("tau", "x", "g1", "e", "fe", "ne", "f", "P")
    if tag + "_x" in S:
        return [S[tag + "_" + k] for k in ks]
    p = setpar(key)
    dt, g, nb, L = p["dt"], p["g"], min(p["nb"], 40), min(p["L"], 110000)
    noise = p["b"] / (np.pi * p["a"] * g * dt)
    sub = int(np.clip(np.ceil(2 * np.pi * dt * max(g, 5 * abs(Kn)) / 0.2), 2, 16))
    rng = np.random.default_rng(seed)
    zs = []
    for c in range(0, nb, 2):
        m, w = Q.simulate(min(2, nb - c), L, dt, gi, 0.0 if wa else max(g - gi, 0), Kn, p["fc"], noise, 0, sub, rng, wa)
        zs += list(m + w)
    seg = 1 << int(np.clip(np.round(np.log2(20 / (g * dt))), 10, 15))
    f, P = Q.psd(np.concatenate([u - u.mean() for u in zs]), dt, seg)
    try:
        a, fc, gs, b = Q.linefit(f, P, p["fc"], g, max(6 * g, 3000))
    except Exception:
        a, fc, gs, b = p["a"], p["fc"], g, p["b"]
    m0 = max(1, int(round(0.15 / (2 * np.pi * gs * dt))))
    st = [Q.stats(Q.band(z, dt, fc, SIG[si] * gs), dt, NL, m0) for z in zs]
    tau = np.arange(NL) * dt
    x, g1, e = norm(np.array([v["X"] for v in st]), np.array([v["C"] for v in st]), b, SIG[si] * gs, tau)
    o = dict(tau=tau, x=x, g1=g1, e=e, fe=np.array([v["s"] / np.maximum(v["n"], 1) for v in st]),
             ne=np.array([v["n"] for v in st]), f=f, P=P)
    S.update({tag + "_" + k: v for k, v in o.items()})
    np.savez(SC, **S)
    return [o[k] for k in ks]


if __name__ == "__main__":
    out = {}
    for key in (sys.argv[1:] or [k for k in SETS if all("%s_%d_X0" % (k, r) in D for r in SETS[k][1][:1])]):
        tau, xs, gs, es, fe, ne, p = data_curves(key)
        ref = data_curves(p["ref"])[2].mean(0) if p["ref"] != key else None
        free = fit(tau, xs, gs, p["g"], g1=ref)
        gi = MODEL.get(p["ref"], {}).get("gi", p["g"])
        A, dA = fit(tau, xs, gs, p["g"], gi, g1=ref)[:2]
        out[key] = dict(T_mK=p["T"], nbar_half=p["nh"], fc_Hz=p["fc"], G_L_Hz=p["g"], nburst=len(xs),
                        A=A, dA=dA, G_i_fixed=gi, A_free=free[0], dA_free=free[1], G_i=free[2], dG_i=free[3])
        print("%-6s T %3.0f mK n+1/2 %5.2f G_L %5.0f bursts %3d | G_i=%4.0f: A %8.2f +- %6.2f -> K %7.2f +- %5.2f | "
              "free: A %8.1f +- %6.1f, G_i %5.0f +- %4.0f" % (key, p["T"], p["nh"], p["g"], len(xs), gi, A, dA, A / p["nh"],
                                                              dA / p["nh"], free[0], free[1], free[2], free[3]), flush=True)
    json.dump(out, open("kerr_corr_raw.json", "w"), indent=1)
