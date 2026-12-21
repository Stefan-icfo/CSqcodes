"""Are the switches f0 jumps? Per 7-s block (rep_blocks.npz): with one K, dw from (w_j, n_d) via w_j^2 = (u-dw)(3u-dw), u = K n_d; drive force
F^2 ~ u (u-dw)^2 / K; predicted R_D = coth^2 phi, e^{4 phi} = (3u-dw)/(u-dw). K = the value with the most constant F within the repeat runs
>= 1.1 mV; then R_D against the measured core R within each run. usage: python rep_f0.py -> rep_f0.json"""
import os, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); FILT = os.environ.get("FE_FILTER", ""); HERE = os.path.join(HERE, "out_filter", FILT) if FILT else HERE   # as burst_view
Z = dict(np.load(os.path.join(HERE, "rep_blocks.npz"))); KS = np.arange(0.5, 8.001, 0.02)


def duff(w, nd, K):
    u = K * nd; d = 2 * u - np.sqrt(u * u + w * w); e2 = np.sqrt((3 * u - d) / (u - d)); return d, u * (u - d) ** 2 / K, ((e2 + 1) / (e2 - 1)) ** 2


dev = lambda y: y - y.mean()
within = lambda K, ks: np.mean(np.concatenate([dev(np.log(duff(Z[k][0], Z[k][1], K)[1])) for k in ks]) ** 2)
rep = sorted([k for k in Z if k.startswith("rep")], key=lambda s: (s[:4], int(s.split("_")[1]))); hi = [k for k in rep if int(k.split("_")[1]) >= 1100]
Kb = KS[np.argmin([within(K, hi) for K in KS])]; out = dict(K=float(Kb), runs={})
print("K %.2f kHz: within-run rms ln F^2 %.3f (raw ln n_d %.3f)" % (Kb, np.sqrt(within(Kb, hi)), np.sqrt(np.mean(np.concatenate([dev(np.log(Z[k][1])) for k in hi]) ** 2))))
for k in rep:
    w, nd, Rc, core = Z[k]; d, F2, RD = duff(w, nd, Kb); c = float(np.corrcoef(np.log(RD), np.log(Rc))[0, 1])
    out["runs"][k] = dict(dw=float(d.mean()), dw1090=float(np.subtract(*np.percentile(d, [90, 10]))), corr=c, sl=float(np.polyfit(dev(np.log(RD)), dev(np.log(Rc)), 1)[0]),
                          nd_rms=float(np.log(nd).std()))
    print("%-10s dw %+.2f (10-90%% %.2f kHz) | rms ln n_d %.3f | corr(ln R_D, ln R_core) %+.2f slope %+.2f" % (k, d.mean(), out["runs"][k]["dw1090"], out["runs"][k]["nd_rms"], c, out["runs"][k]["sl"]))
x = np.concatenate([dev(np.log(duff(Z[k][0], Z[k][1], Kb)[2])) for k in rep]); y = np.concatenate([dev(np.log(Z[k][2])) for k in rep])
out["pooled"] = dict(corr=float(np.corrcoef(x, y)[0, 1]), slope=float(np.polyfit(x, y, 1)[0])); print("pooled: corr %+.2f, slope %+.2f" % tuple(out["pooled"].values()))
json.dump(out, open(os.path.join(HERE, "rep_f0.json"), "w"), indent=1)
