"""Orbit library at fitted parameters (handoff Sec. 4.1, diagnostic only): per driven row the noise-free fixed point (Eq. 10), the
small-excursion pair (Eq. 13 and the full-Jacobian linear spectrum: peak positions, R), and deterministic orbits (Gamma = 0) around
the centre for start offsets |a - a_s| = r sqrt(n_T) (r = 0.1, 0.3, 0.6, 1.0; n_T = 1): rotation frequency nu, and harmonic weights
|c_m|^2/|c_+1|^2 of conj(a) (m = -1: weak first; +2/-2: second harmonics). usage: python d2orbits.py NAME -> out_v1/orbits_NAME.json"""
import os, sys, json, numpy as np
import d2model as D

NAME = sys.argv[1]; OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out_v1"); F = json.load(open(os.path.join(OUT, "fit_%s.json" % NAME)))
p = F["params"]; res = []
for r in F["rows"]:
    if r["V"] <= 0 or "c" not in p:
        continue
    e = p["c"] * r["V"]; fps = D.fixed_points(p["delta"], p["k1"], p["k2"], p["gamma"], e); fp = fps[0]
    xs = np.linspace(-40, 40, 16001); SL = D.linear_spectrum(xs, p["delta"], p["k1"], p["k2"], p["gamma"], e, fp)
    up, lo = xs > 0.2, xs < -0.2; xp, xm = xs[up][np.argmax(SL[up])], xs[lo][np.argmax(SL[lo])]
    LL = D.local_limit(fp["n"], p["delta"], p["k1"], p["k2"]) if fp["n"] > 0 else {}
    c0 = D.fixed_points(p["delta"], p["k1"], p["k2"], 1e-9, e)[0]["a"]; orbs = []
    for rr in (0.1, 0.3, 0.6, 1.0):
        o = D.orbit(p["delta"], p["k1"], p["k2"], e, c0 + rr, c0)
        if o:
            orbs.append(dict(r=rr, nu_kHz=o["nu_kHz"], weak_over_strong=o["P"][-1] / o["P"][1], second_up=o["P"][2] / o["P"][1], second_lo=o["P"][-2] / o["P"][1],
                             parseval=o["parseval"], dH=o["dH"]))
    res.append(dict(label=r["label"], V=r["V"], n_s=fp["n"], Delta_s=fp["Delta"], stable=fp["stable"], n_branches=len(fps), lin_peaks=[float(xp), float(xm)],
                    R_lin=float(SL[up].sum() / SL[lo].sum()), eq13=dict(wj=float(LL.get("wj", np.nan)), R=float(LL.get("R", np.nan))), orbits=orbs))
    print("%-9s n_s %.3f Delta_s %+.2f kHz (%d branch) | linear peaks %+.2f/%+.2f, R %.1f | Eq.13 w_j %.2f R %.1f | orbits nu (kHz) %s | 2nd/1st up %s" % (
        r["label"], fp["n"], fp["Delta"], len(fps), xp, xm, res[-1]["R_lin"], res[-1]["eq13"]["wj"], res[-1]["eq13"]["R"],
        " ".join("%.2f" % o["nu_kHz"] for o in orbs), " ".join("%.3f" % o["second_up"] for o in orbs)), flush=True)
json.dump(dict(name=NAME, params=p, rows=res), open(os.path.join(OUT, "orbits_%s.json" % NAME), "w"), indent=1, default=float)
