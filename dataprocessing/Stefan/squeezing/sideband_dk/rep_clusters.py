"""Two forms per drive? Repeat-ladder 7-s blocks (rep_blocks.npz) in (w_j, ln n_d), scaled by the block noise of the quiet runs; two clusters
(k-means, both repetitions pooled); per cluster: centre, share of blocks, scatter vs noise; separation in noise units; dw of each centre
(Duffing, K of rep_f0.json) and the force ratio F^2_b/F^2_a (1 = same force, i.e. an f0 jump). usage: python rep_clusters.py -> rep_clusters.json"""
import os, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); FILT = os.environ.get("FE_FILTER", ""); HERE = os.path.join(HERE, "out_filter", FILT) if FILT else HERE   # as burst_view
Z = dict(np.load(os.path.join(HERE, "rep_blocks.npz"))); K = json.load(open(os.path.join(HERE, "rep_f0.json")))["K"]
QUIET = [954, 1145, 1978, 2374, 4922]
sw = np.median([np.std(np.diff(Z["%s_%d" % (l, v)][0])) / np.sqrt(2) for l in ("rep1", "rep2") for v in QUIET])
sn = np.median([np.std(np.diff(np.log(Z["%s_%d" % (l, v)][1]))) / np.sqrt(2) for l in ("rep1", "rep2") for v in QUIET])
print("block noise (quiet runs): w_j %.0f Hz, ln n_d %.3f" % (1e3 * sw, sn))
duff = lambda w, nd: (lambda u: (2 * u - np.sqrt(u * u + w * w), u * (u - 2 * u + np.sqrt(u * u + w * w)) ** 2))(K * nd)
out = {}
for v in sorted({int(k.split("_")[1]) for k in Z}):
    w = np.concatenate([Z["rep1_%d" % v][0], Z["rep2_%d" % v][0]]); n = np.concatenate([Z["rep1_%d" % v][1], Z["rep2_%d" % v][1]]); X = np.c_[w / sw, np.log(n) / sn]
    c = X[[np.argmin(X[:, 1]), np.argmax(X[:, 1])]]
    for _ in range(50):
        lab = np.argmin(((X[:, None] - c[None]) ** 2).sum(2), 1); c = np.array([X[lab == j].mean(0) if (lab == j).any() else c[j] for j in (0, 1)])
    sep = np.hypot(*(c[1] - c[0])); sc = [np.sqrt(((X[lab == j] - c[j]) ** 2).sum(1).mean() / 2) for j in (0, 1)]
    wa, na = c[:, 0] * sw, np.exp(c[:, 1] * sn); (da, Fa), (db, Fb) = duff(wa[0], na[0]), duff(wa[1], na[1]); fr = np.bincount(lab, minlength=2) / len(lab)
    d1, F1 = duff(np.median(Z["#1_%d" % v][0]), np.median(Z["#1_%d" % v][1]))
    out[v] = dict(sep=float(sep), scatter=[float(s) for s in sc], share=fr.tolist(), w=wa.tolist(), nd=na.tolist(), dw=[float(da), float(db)], F2ratio=float(Fb / Fa),
                  dw_1=float(d1), F2_1=float(F1 / Fb))
    print("%.2f mV: separation %5.1f noise | scatter in clusters %.1f, %.1f | low-n_d form %.0f %% of blocks: w %.2f / %.2f kHz, n_d %.2f / %.2f, dw %+.2f / %+.2f kHz, "
          "F^2 ratio %.2f | #1: dw %+.2f, F^2 / high form %.2f" % (v / 1e3, sep, sc[0], sc[1], 100 * fr[0], wa[0], wa[1], na[0], na[1], da, db, Fb / Fa, d1, F1 / Fb))
json.dump(dict(K=K, noise_w=float(sw), noise_lnn=float(sn), drives=out), open(os.path.join(HERE, "rep_clusters.json"), "w"), indent=1)
