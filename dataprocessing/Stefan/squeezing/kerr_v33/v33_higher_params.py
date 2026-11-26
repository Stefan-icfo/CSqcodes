"""higher_params.py for one dataset of the kerr_v33/ workspace (KERR_V33=1), on the TH_BIN-bin average the v33 thermal
fits use (the full-resolution refit takes over an hour).  `python v33_higher_params.py 4` writes hp_4.json;
`python v33_higher_params.py merge` puts hp_*.json into higher_params.json."""
import os, sys, csv, json, glob, numpy as np
from scipy.optimize import curve_fit
W = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(W))
import kerr_fit as K
from higher_order import shape2, GSAT

if sys.argv[1] == "merge":
    hp = json.load(open(os.path.join(W, "higher_params.json")))
    for f in glob.glob(os.path.join(W, "hp_*.json")):
        hp.update(json.load(open(f)))
    json.dump({d[0]: hp[d[0]] for d in K.DATASETS if d[0] in hp}, open(os.path.join(W, "higher_params.json"), "w"), indent=1)
    print("higher_params.json:", [k for k in hp]); sys.exit()

lab = sys.argv[1]
r = {q["ds"]: q for q in csv.DictReader(open(os.path.join(W, "higher_order.csv")))}[lab]
d = [x for x in K.DATASETS if x[0].startswith(lab + " ")][0]
x, spec, drives, x_th, y_th, ts = K.cached(os.path.basename(d[1])[:-3], d[1], d[2], list(d[3]), d[4])
Gfix = GSAT[lab]
th = K.fit_thermal_kerr_cached(d[0], x_th, y_th, G_fix_kHz=Gfix)
Gw = K.fit_thermal_kerr_cached(d[0], x_th, y_th)["Gamma"] / 1e3
n = len(y_th) // K.TH_BIN * K.TH_BIN
xb, yb = (np.asarray(a)[:n].reshape(-1, K.TH_BIN).mean(1) for a in (x_th, y_th))
piv = th["pivot"]; df = (xb * 1e6 - piv) / 1e3; y = yb * 1e15
df0, G, e1, A, fl = th["popt_scaled"]
m = np.abs(df - df0) < 40 * G
wt = 1.0 + 2.0 * np.exp(-((df[m] - df0) / (2.0 * Gw)) ** 2)
lo = [df0 - 0.3 * abs(df0) - 5 * G, Gfix * 0.999, -50, -50, 0.1 * A, -abs(fl) * 5 - 1]
hi = [df0 + 0.3 * abs(df0) + 5 * G, Gfix * 1.001, 50, 50, 10 * A, abs(fl) * 5 + 1]
best = None
for s1, s2 in ((float(r["e1"]), float(r["e2"])), (e1, 0.0), (0.5 * e1, 0.25 * e1)):
    try:
        q, _ = curve_fit(shape2, df[m], y[m], sigma=1.0 / wt, p0=np.clip([df0, Gfix, s1, s2, A, fl], lo, hi), bounds=(lo, hi), maxfev=40000)
    except Exception:
        continue
    if min(abs(q[2]), abs(q[3])) > 49.5:
        continue
    rss = float(np.sum((wt * (y[m] - shape2(df[m], *q))) ** 2))
    print("  seed %.2f %.2f -> eta1 %.3f eta2 %.3f rss %.5g" % (s1, s2, q[2], q[3], rss), flush=True)
    if best is None or rss < best[0]:
        best = (rss, q)
p = best[1]
T_lo, T_hi = K.temp_range_K(ts)
rr = K.h * (piv + p[0] * 1e3) / (K.kB * 0.5 * (T_lo + T_hi))                    # cryostat T, as higher_params.py
out = {d[0]: dict(pivot=piv, popt2=[float(v) for v in p], popt1=[float(v) for v in th["popt_scaled"]], kth1=float(r["kth1"]),
                  kth2=float(p[1] * 1e3 * p[2] * rr), K2=float(p[1] * 1e3 * p[3] * rr ** 2), dAIC=float(r["dAIC"]))}
json.dump(out, open(os.path.join(W, "hp_%s.json" % lab), "w"), indent=1)
print("%-13s eta1=%7.3f eta2=%7.3f  K1=%9.4g  K2=%9.4g Hz/phonon^2 (cryostat T)" % (d[0], p[2], p[3], out[d[0]]["kth2"], out[d[0]]["K2"]))
