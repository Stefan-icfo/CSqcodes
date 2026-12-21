"""Which slices switch? Ladders $1 (#1, v2 951-1025, 97-s slices = 14 blocks), $2 (rep1) and $3 (rep2, 9-min runs = 70 blocks), 0.55-5.91 mV,
3.42 mV excluded. Per slice the 7-s block series (w_j, ln n_d) of rep_blocks.npz in units of the block noise of the quiet repeat runs.
Search (recursive): best single step or best episode (two change points), parts >= 2 blocks. A switch: w_j and n_d change in opposite
directions (signature of every switch seen), each by >= AMIN noise units, significance >= SMIN. $2/$3 also cut into 97-s segments
(14 blocks) for the same length as $1. usage: python rep_switch_count.py -> rep_switch_count.json"""
import os, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); FILT = os.environ.get("FE_FILTER", ""); HERE = os.path.join(HERE, "out_filter", FILT) if FILT else HERE   # as burst_view
Z = dict(np.load(os.path.join(HERE, "rep_blocks.npz"))); C = json.load(open(os.path.join(HERE, "rep_clusters.json")))
SW, SN, AMIN, SMIN, KMIN = C["noise_w"], C["noise_lnn"], 3.0, 8.0, 2
LAD = {"$1": "#1", "$2": "rep1", "$3": "rep2"}; DV = sorted({int(k.split("_")[1]) for k in Z})


def best(z):                                                 # best step (j = n) or episode z[i:j] against the rest
    n = len(z); r = None
    for i in range(0, n - KMIN + 1):
        for j in range(i + KMIN, n + 1):
            m = j - i
            if (i and i < KMIN) or (n - j and n - j < KMIN) or n - m < KMIN:
                continue
            d = z[i:j].mean(0) - np.r_[z[:i], z[j:]].mean(0); S = np.hypot(*d) * np.sqrt(m * (n - m) / n)
            if d[0] * d[1] < 0 and min(abs(d)) >= AMIN and S >= SMIN and (r is None or S > r[0]):
                r = (S, i, j)
    return r


def steps(z, a=0):
    r = best(z) if len(z) >= 2 * KMIN else None
    if r is None:
        return []
    _, i, j = r; cut = [c for c in (i, j) if 0 < c < len(z)]
    edges = [0] + cut + [len(z)]
    return sorted([a + c for c in cut] + [s for p, q in zip(edges[:-1], edges[1:]) for s in steps(z[p:q], a + p)])


z_of = lambda key: np.c_[Z[key][0] / SW, np.log(Z[key][1]) / SN]
out = {}
for nm, lad in LAD.items():
    rows = []
    for v in DV:
        z = z_of("%s_%d" % (lad, v))
        rows.append(dict(V=v / 1e3, n=len(z), steps=steps(z), seg=[len(steps(z[i:i + 14])) > 0 for i in range(0, len(z) - 13, 14)] if len(z) > 14 else None))
    sw = [r for r in rows if r["steps"]]; T = sum(r["n"] for r in rows) * 7.7 / 60; nst = sum(len(r["steps"]) for r in rows)
    out[nm] = dict(ladder=lad, rows=rows, frac=len(sw) / len(rows), n_steps=nst, minutes=T,
                   frac97=None if lad == "#1" else float(np.mean([s for r in rows for s in r["seg"]])))
    print("%s (%s, %d blocks = %.0f s per slice): %d/%d slices switch (%.0f %%)%s | %d steps in %.0f min | %s" % (
        nm, lad, rows[0]["n"], rows[0]["n"] * 7.7, len(sw), len(rows), 100 * len(sw) / len(rows),
        "" if lad == "#1" else "; 97-s segments %d/%d (%.0f %%)" % (sum(s for r in rows for s in r["seg"]), sum(len(r["seg"]) for r in rows), 100 * out[nm]["frac97"]),
        nst, T, ", ".join("%.2f mV (%s s)" % (r["V"], ",".join("%.0f" % (7.7 * k) for k in r["steps"])) for r in sw)))
json.dump(dict(AMIN=AMIN, SMIN=SMIN, KMIN=KMIN, noise_w=SW, noise_lnn=SN, ladders=out), open(os.path.join(HERE, "rep_switch_count.json"), "w"), indent=1)
