"""Thermal reference from each ladder's own lowest drives (<= 30 uV = 7 rows, tone +-0.2 kHz bridged, as kerr_fit OWN) instead of the
undriven run 1185, for $1 (#1), $2 (rep1), $3 (rep2). A_th summed as sb_mf (within 90 kHz, minus far level at 90-110 kHz, tone bin left
out). theta and n_d scale as 1/A_th, K as A_th: rescaled values of rep_ladder.json; K also at each ladder's own dw_tone (rows >= 1.15 mV).
Read-only sqlite. usage: python own_cal.py -> own_cal.json"""
import os, json, numpy as np
import burst_view as BV
J = json.load(open(os.path.join(BV.HERE, "rep_ladder.json"))); A0 = J["A0"]; LAD = {"$1": "#1", "$2": "rep1", "$3": "rep2"}
fs, S = BV.load(J["runs"]["#1"]["552"]["1D"]); df = (fs - fs[np.argmax(S - BV.B)]) / 1e3; bw = np.median(np.diff(fs)); FAR = (np.abs(df) > 90) & (np.abs(df) < 110)
u_of = lambda w, d: (2 * d + np.sqrt(d * d + 3 * w * w)) / 3; DG = np.arange(-4, 4.001, 0.01)


def area(y, bridge=True):
    y = y.copy(); m = np.abs(df) < 0.2
    if bridge:
        y[m] = np.interp(df[m], df[~m], y[~m])
    y = y - np.median(y[FAR]); s = (np.abs(df) < (40.0 if BV.FILT else 90)) & (df != 0)     # FE_FILTER: sums within 40 kHz (as sb_mf)
    return y[s].sum() * bw, float((y * df)[(df > -5) & (df < 15)].sum() / y[(df > -5) & (df < 15)].sum())


a1185, c1185 = area(BV.load(1185)[1] - BV.B, False)
print("run 1185 (undriven, 3 Aug 07:47): A_th %.0f fW (mf_1.json %.0f), line centroid (-5..15 kHz) %+.2f kHz" % (a1185, A0, c1185))
out = {}
for nm, lad in LAD.items():
    low = [(int(d), r["1D"]) for d, r in J["runs"][lad].items() if int(d) <= 30]
    ar = [area(BV.load(rid)[1] - BV.B) for _, rid in sorted(low)]; A = np.array([a for a, _ in ar]); c = np.array([x for _, x in ar])
    Ao = float(np.mean(A)); r = Ao / A0; rows = J["rows"][lad]
    w, nd = np.array([o["w"] for o in rows]), np.array([o["nd"] for o in rows]) / r; hi = np.array([o["V"] for o in rows]) >= 1.1
    sp = [np.std(np.log(u_of(w[hi], d)) - np.log(nd[hi])) for d in DG]; dO = DG[int(np.nanargmin(sp))]
    th, K = np.array([o["th"] for o in rows]), np.array([o["K"] for o in rows])
    out[nm] = dict(ladder=lad, runs=[rid for _, rid in sorted(low)], A_rows=A.tolist(), A_own=Ao, ratio=r, centroid=c.tolist(), dw_own=float(dO),
                   th=(th / r).tolist(), nd=nd.tolist(), K=(K * r).tolist(), K_own=(u_of(w, dO) / nd).tolist(), V=[o["V"] for o in rows])
    print("%s (%s), rows %s uV (runs %d-%d): A_th own %.0f fW (rows %.0f-%.0f, scatter %.1f %%) = %.3f x run 1185 | line centroid %+.2f kHz (1185 %+.2f)" % (
        nm, lad, ",".join(str(d) for d, _ in sorted(low)), min(x for _, x in low), max(x for _, x in low), Ao, A.min(), A.max(), 100 * A.std() / Ao, r, c.mean(), c1185))
    f = lambda x: "%.2f-%.2f (median %.2f)" % (np.nanmin(x), np.nanmax(x), np.nanmedian(x))
    print("     theta: 1185 %s -> own %s | K at #1 dw: 1185 %s -> own %s | K at own dw %+.2f kHz: %s" % (
        f(th), f(th / r), f(K), f(K * r), dO, f(np.array(out[nm]["K_own"]))))
json.dump(dict(A1185=a1185, ladders=out), open(os.path.join(BV.HERE, "own_cal.json"), "w"), indent=1)
