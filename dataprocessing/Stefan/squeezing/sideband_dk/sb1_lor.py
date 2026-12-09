"""#1: each sideband a Lorentzian on N0 + step P (position, area free per sideband), one width for all slices and both sidebands
(joint misfit); windows and weights as sb1_local.py. Compared with the previous fits (DK, skew free per sideband, one width 190 Hz) and
the one-K fit (sb1_k1.py), both from sb1k.json. Also (numbers only): free width per sideband; one width on a flat background.
flat: Lorentzian and one-K fit (sb1kF.json, from sb1_k1.py flat) without the step; orange dashed = DK on a flat background, skew and width
free per sideband (sb1_local.json, memo sideband_1_local).
Usage: python sb1_lor.py [flat] -> sb1L[F]_rows.png, sb1L[F].json"""
import os, sys, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import sb_dk_fit as SB
FL = "flat" in sys.argv; TG = "sb1LF" if FL else "sb1L"
rows, K1 = json.load(open(os.path.join(SB.HERE, "sb1g_local.json")))["rows"], json.load(open(os.path.join(SB.HERE, "sb1kF.json" if FL else "sb1k.json")))
FR = {r["V"]: r for r in json.load(open(os.path.join(SB.HERE, "sb1_local.json")))["rows"]}
step = lambda z: 0.5 + np.arctan(z) / np.pi
lor = lambda x, x0, G: G / np.pi / ((x - x0) ** 2 + G * G) / 1e3                 # unit area per Hz, x and G in kHz
dk = lambda x, x0, G, a: SB.ev(SB.dk(round(float(a), 3)), (x - x0) / G) / (G * 1e3)


def sig(x, y):                                               # weights as sb1_local.fit
    f = lambda x, x0, G, A, N0: N0 + A * lor(x, x0, G)
    h = max(y.max() - np.percentile(y, 10), 1e-3)
    p = curve_fit(f, x, y, p0=[np.clip(x[np.argmax(y)], -0.55, 0.55), 0.3, np.pi * h * 300, np.percentile(y, 10)],
                  bounds=([-0.6, 0.03, 0, -np.inf], [0.6, 2, np.inf, np.inf]), maxfev=4000)[0]
    return np.maximum(f(x, *p), np.percentile(y, 10))


def fit(x, y, s, cols):                                      # linear least squares -> chi2, model, coefficients
    M = np.array(cols).T; c = np.linalg.lstsq(M / s[:, None], y / s, rcond=None)[0]; return float(np.sum(((M @ c - y) / s) ** 2)), M @ c, c


SD = [{nm: (np.array(r[nm]["x"]), np.array(r[nm]["y"]), sig(np.array(r[nm]["x"]), np.array(r[nm]["y"]))) for nm in ("up", "lo")} for r in rows]
XG, GG = np.arange(-0.6, 0.601, 0.02), np.round(np.arange(0.10, 2.001 if FL else 0.801, 0.01), 3)
C = {flat: np.array([[[[fit(x, y, s, [np.ones_like(x)] + ([] if flat else [step((x - x0) / G)]) + [lor(x, x0, G)])[0] for x0 in XG] for G in GG]
                      for (x, y, s) in SD_i.values()] for SD_i in SD]) for flat in (False, True)}     # (slice, side, G, x0)
best = lambda c: c.min(-1)                                   # min over position
GL, GF = [float(GG[np.argmin(best(C[f]).sum((0, 1)))]) for f in (False, True)]
cL, cF = best(C[False])[:, :, GG == GL][..., 0].sum(1), best(C[True])[:, :, GG == GF][..., 0].sum(1)
cW, GW = best(C[FL]).min(-1).sum(1), GG[np.argmin(best(C[FL]), -1)]   # free width per sideband (step, or flat background)
GM, cM = (GF, cF) if FL else (GL, cL)
c0, c2 = np.array([o["c0"] for o in K1["rows"]]), np.array([o["c2"] for o in K1["rows"]])
cD = np.array([sum(FR[r["V"]][nm]["fits"]["D"]["chi2"] for nm in ("up", "lo")) for r in rows])
print("one width: Lorentzian + step %.0f Hz, flat %.0f Hz; free widths (%s) strong %.0f-%.0f, weak %.0f-%.0f Hz" % (
    GL * 1e3, GF * 1e3, "flat" if FL else "step", GW[:, 0].min() * 1e3, GW[:, 0].max() * 1e3, GW[:, 1].min() * 1e3, GW[:, 1].max() * 1e3))
for i, r in enumerate(rows):
    print("%.2f mV | misfit / previous: Lorentzian + step %.2f, flat %.2f, free width %.2f | one-K %.2f | orange %.2f | free widths %.0f/%.0f Hz" % (
        r["V"], cL[i] / c0[i], cF[i] / c0[i], cW[i] / c0[i], c2[i] / c0[i], cD[i] / c0[i], GW[i, 0] * 1e3, GW[i, 1] * 1e3))
print("total misfit / previous: Lorentzian + step %.2f, flat %.2f, free width %.2f, one-K %.2f, orange %.2f" % tuple(c.sum() / c0.sum() for c in (cL, cF, cW, c2, cD)))
# ---- reference temperature 60 vs 200 mK: slice temperatures from the one-K skew and from the areas; misfit with the skew those need ----
hd = SB.rows_csv("1 v2 951")[0]; f0, ATH = hd["f0"], hd["Area_th"]; fF = f0 + hd["dw"] * 1e-3
nb = lambda Tk: 1 / np.expm1(SB.h * f0 * 1e6 / (SB.kB * Tk)); TK = lambda n_: SB.h * f0 * 1e6 / SB.kB / np.log1p(1 / n_) if n_ > 0 else 0.0
Bc = lambda R: (15 * ((np.sqrt(R) - 1) / (np.sqrt(R) + 1)) ** 4 - 6 * ((np.sqrt(R) - 1) / (np.sqrt(R) + 1)) ** 2 - 1) / 8 * (R + 1) / (R - 1)
dkfit = lambda i, nm, G, a, x0, st=not FL: fit(*SD[i][nm], [np.ones_like(SD[i][nm][0])] + [step((SD[i][nm][0] - x0) / G)] * st + [dk(SD[i][nm][0], x0, G, a)])
cfix = lambda i, a: sum(min(dkfit(i, nm, K1["G2"], a, x0)[0] for x0 in XG) for nm in ("up", "lo"))   # one-K fit with the skew held at a
REF = {}
for TR in (0.060, 0.200):
    NR = nb(TR); KK = K1["Q"] / (NR + 0.5); res = []
    for i, o in enumerate(K1["rows"]):
        GA, pA = (K1["G2"], o["p2"]) if FL else (K1["G0"], o["p0"])      # areas: one-K fit without step (flat) or previous fits
        A = [dkfit(i, nm, GA, *pA[nm])[2][-1] for nm in ("up", "lo")]; Rm = A[0] / A[1]; thA = sum(A) / (ATH * ((Rm + 1) / (Rm - 1)) ** 2)
        av = lambda n_: Bc(o["RD"]) * KK * n_ * (f0 / fF) ** 2 / (2 * K1["G2"]); nA = (NR + 0.5) * thA - 0.5
        res.append(dict(T=TK(o["a"] / av(1.0)), Tup=TK(o["a_lo"] / av(1.0)), thA=thA, TA=TK(nA), aA=av(nA), cA=cfix(i, av(nA)), c34=cfix(i, av(nb(0.034))), cR=cfix(i, av(NR))))
    REF[TR] = dict(K=KK, rows=res, **{k: sum(r[k] for r in res) / c0.sum() for k in ("cA", "c34", "cR")})
    print("reference %.0f mK: K %.0f Hz | slice T from the skew %.1f-%.1f mK (upper limits %.1f) | from the areas %.1f-%.1f mK, needing a %+.2f to %+.2f | "
          "misfit / previous at the area T %.1f, at 34 mK %.1f, at the reference T %.1f" % (TR * 1e3, KK * 1e3, min(r["T"] for r in res) * 1e3, max(r["T"] for r in res) * 1e3,
          max(r["Tup"] for r in res) * 1e3, min(r["TA"] for r in res) * 1e3, max(r["TA"] for r in res) * 1e3, max(r["aA"] for r in res), min(r["aA"] for r in res),
          REF[TR]["cA"], REF[TR]["c34"], REF[TR]["cR"]))
json.dump(dict(GL=GL, GF=GF, GW=GW, cL=cL, cW=cW, cF=cF, c0=c0, c2=c2, cD=cD, V=[r["V"] for r in rows], ref={"%.0f" % (t * 1e3): v for t, v in REF.items()}),
          open(os.path.join(SB.HERE, TG + ".json"), "w"), default=lambda v: np.asarray(v).tolist())

n = len(rows); fig, ax = plt.subplots((n + 1) // 2, 4, figsize=(15, 2.0 * ((n + 1) // 2))); kG = int(np.argmin(np.abs(GG - GM)))
for i, r in enumerate(rows):
    o = K1["rows"][i]
    for j, nm in enumerate(("up", "lo")):
        a = ax[i // 2, 2 * (i % 2) + j]; x, y, s = SD[i][nm]; x0 = XG[np.argmin(C[FL][i, j, kG])]
        mL = fit(x, y, s, [np.ones_like(x)] + [step((x - x0) / GM)] * (not FL) + [lor(x, x0, GM)])[1]
        d0, d2 = dkfit(i, nm, K1["G0"], *o["p0"][nm], st=True), dkfit(i, nm, K1["G2"], *o["p2"][nm]); m0, m2 = d0[1], d2[1]
        hh = m0.max(); a.plot(x, y / hh, color="0.6", lw=0.8); a.plot(x, m0 / hh, color="k", lw=0.9)
        if FL:
            p = FR[r["V"]][nm]["fits"]["D"]["p"]; a.plot(x, (p["N0"] + p["A"] * dk(x, p["x0"], p["G"], p["a"])) / hh, "--", color="C1", lw=1.0)
        a.plot(x, mL / hh, color="C3", lw=1.1); a.plot(x, m2 / hh, "--", color="C0", lw=1.0)
        ms = "Lorentzian x%.1f, one-K x%.1f, orange x%.1f" % (best(C[FL])[i, j, kG] / d0[0], d2[0] / d0[0], FR[r["V"]][nm]["fits"]["D"]["chi2"] / d0[0])
        a.set_title(("%.2f mV strong: %s" % (r["V"], ms) if nm == "up" else "weak: " + ms) if FL else
                    "%.2f mV upper: misfit Lorentzian x%.2f" % (r["V"], cM[i] / c0[i]) if nm == "up" else "lower: one-K fit x%.2f" % (c2[i] / c0[i]), fontsize=8)
        a.tick_params(labelsize=7)
fig.suptitle("#1, fridge 34 mK: grey data; black previous fits (DK, skew free per sideband, $\\Gamma$ = %.0f Hz, with step)%s;\nred Lorentzian, one $\\Gamma$ = %.0f Hz; "
             "blue dashed one-$K$ fit ($\\Gamma$ = %.0f Hz); %s; x outward (kHz), y / black peak" % (
                 K1["G0"] * 1e3, "; orange dashed DK, skew and width free per sideband, no step" if FL else "", GM * 1e3, K1["G2"] * 1e3,
                 "red and blue without the step; titles: misfit / black, per sideband" if FL else "all on $N_0$ + step"), fontsize=9)
fig.tight_layout(); fig.savefig(os.path.join(SB.HERE, TG + "_rows.png"), dpi=120); plt.close(fig)
