"""Sideband ratio from local fits: each sideband alone in |x| < W (x = s(f - fF) - w, W = min(0.6 w, 5 G)), Lorentzian on a flat
background (L), or with the smoothed step of sb1_local (LS); no tone model. Compared with the global fit (bd_summary_<n>.json) and
the Duffing value at dw_tone. Usage: python sb_local_R.py 10  ->  sblocal_<n>.png, sblocal_<n>.json"""
import os, sys, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import sb_dk_fit as SB
n = sys.argv[1]; LAB = [l for l in SB.LABELS if l.split()[0] == n][0]
x, spec, drives, fF, gt, excl = SB.load(LAB); df = (x - fF) * 1e3
D = json.load(open(os.path.join(SB.HERE, "sb_dk_%s.json" % LAB.replace(" ", "_"))))
S = list(json.load(open(os.path.join(SB.HERE, "bd_summary_%s.json" % n))).values())[0]
G_of = {round(r["V"], 3): r for r in S["rows"]}


def R_duff(w, d):
    u = (2 * d + np.sqrt(d * d + 3 * w * w)) / 3; r = (3 * u - d) / (u - d)
    return ((np.sqrt(r) + 1) / (np.sqrt(r) - 1)) ** 2


def lor(xx, x0, G, A, N0, P):
    return N0 + P * (0.5 + np.arctan((xx - x0) / G) / np.pi) + A / (np.pi * G * 1e3) / (1 + ((xx - x0) / G) ** 2)


def fit(xx, y, step):
    G0 = 0.8; p0 = [xx[np.argmax(y)], G0, np.pi * G0 * 1e3 * (y.max() - np.median(y)), np.percentile(y, 10), 0.0]
    lo, hi = [-0.6, 0.05, 0, -np.inf, -np.inf if step else -1e-9], [0.6, 5, np.inf, np.inf, np.inf if step else 1e-9]
    f = lambda xx, *q: lor(xx, *q)
    p = curve_fit(f, xx, y, p0=np.clip(p0, lo, hi), bounds=(lo, hi), maxfev=8000)[0]
    sg = np.maximum(lor(xx, *p), np.percentile(y, 10))                         # noise ~ level
    p, cv = curve_fit(f, xx, y, p0=p, sigma=sg, bounds=(lo, hi), maxfev=8000)
    return p, np.sqrt(np.clip(np.diag(cv), 0, None))


out = []
for q in D["rows"]:
    r = G_of.get(round(q["drive"] / 1e3, 3))
    if r is None:
        continue
    w = r["w"]; W = min(0.6 * w, 5 * max(r["G"], 0.3)); y = spec[q["k"]] * 1e15; res = dict(V=r["V"], w=w, R_glob=r["R"], sR_glob=r["sR"],
                                                                                         R_ref=r["R_ref"], R_lo=r["R_lo"], R_hi=r["R_hi"], tA=r["tA"])
    for step in (False, True):
        A = {}
        for s, nm in ((1, "up"), (-1, "lo")):
            xx = s * df - w; m = (np.abs(xx) < W) & np.isfinite(y)
            p, e = fit(xx[m], y[m], step); A[nm] = (p[2], e[2], p, xx[m], y[m])
        k = "LS" if step else "L"
        res[k] = A["up"][0] / A["lo"][0]; res["s" + k] = res[k] * np.hypot(A["up"][1] / A["up"][0], A["lo"][1] / A["lo"][0])
        res["fits_" + k] = {nm: dict(p=list(A[nm][2]), x=A[nm][3].tolist(), y=A[nm][4].tolist()) for nm in A}
    out.append(res)
    print("%6.2f mV w %5.1f W %.2f | R global %6.2f+-%5.2f | local L %6.2f+-%5.2f  LS %6.2f+-%5.2f | Duffing %6.2f | D glob %.2f L %.2f LS %.2f" % (
        res["V"], w, W, res["R_glob"], res["sR_glob"], res["L"], res["sL"], res["LS"], res["sLS"], res["R_ref"],
        res["R_glob"] / res["R_ref"], res["L"] / res["R_ref"], res["LS"] / res["R_ref"]), flush=True)

V = np.array([o["V"] for o in out]); W_ = np.array([o["w"] for o in out]); Rt = np.array([o["R_ref"] for o in out]); Rb = R_duff(W_, S["db"])
fig, ax = plt.subplots(1, 2, figsize=(13, 4.4))
for a, norm in zip(ax, (False, True)):
    nr = Rt if norm else np.ones(len(out))
    a.fill_between(V, np.minimum(Rt, Rb) / nr, np.maximum(Rt, Rb) / nr, color="C0", alpha=0.2, lw=0,
                   label=r"Duffing, $\delta\omega$ from %+.1f to %+.1f kHz" % (S["dref"], S["db"]))
    a.plot(V, Rt / nr, "-", color="C0", label=r"Duffing at $\delta\omega_{\rm tone}=%+.1f$ kHz" % S["dref"])
    a.plot(V, Rb / nr, "--", color="C0", lw=1, label=r"Duffing at best single $\delta\omega=%+.1f$ kHz" % S["db"])
    for k, sk, c, mk, lb in (("R_glob", "sR_glob", "C3", "o", "global fit (memo)"), ("L", "sL", "k", "s", "local, flat background"),
                             ("LS", "sLS", "C2", "^", "local, flat + step")):
        Rv = np.array([o[k] for o in out]); sv = np.array([o[sk] for o in out])
        a.errorbar(V, Rv / nr, sv / nr, fmt=mk, color=c, ms=4, mfc="none" if k != "R_glob" else c, label=lb)
    a.set(xscale="log", yscale="log", xlabel="drive (mV)", ylabel=r"$R/R_{\rm Duffing}(\delta\omega_{\rm tone})$" if norm else r"$R=A_+/A_-$",
          ylim=(0.1, 5) if norm else (1, 300))
    a.legend(fontsize=7)
ax[0].set_title("#%s: sideband ratio, global vs local fits" % n)
fig.tight_layout(); fig.savefig(os.path.join(SB.HERE, "sblocal_%s.png" % n), dpi=130); plt.close(fig)
json.dump(out, open(os.path.join(SB.HERE, "sblocal_%s.json" % n), "w"), default=float)
