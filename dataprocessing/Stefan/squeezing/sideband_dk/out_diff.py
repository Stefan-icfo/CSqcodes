"""Leaf-by-leaf comparison of two Block 2 output folders (default out_filter/emp vs out_filter/empw15): for every json/npz in both, how many
numbers are identical, how many moved, the largest relative change and where.  usage: python out_diff.py [A B] -> printout, out_filter/B/out_diff_A.json"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); A, B = (sys.argv[1:3] if len(sys.argv) > 2 else ("emp", "empw15"))
DA, DB = (os.path.join(HERE, "out_filter", t) for t in (A, B))

def leaves(o, p=""):
    if isinstance(o, dict):
        for k, v in o.items():
            yield from leaves(v, "%s/%s" % (p, k))
    elif isinstance(o, list):
        if o and all(isinstance(v, (int, float)) and not isinstance(v, bool) for v in o):
            yield p, np.asarray(o, float)
        else:
            for i, v in enumerate(o):
                yield from leaves(v, "%s[%d]" % (p, i))
    elif isinstance(o, (int, float)) and not isinstance(o, bool):
        yield p, np.asarray([o], float)

def load(f):
    if f.endswith(".json"):
        return dict(leaves(json.load(open(f))))
    z = np.load(f, allow_pickle=True); return {k: np.asarray(z[k], float).ravel() for k in z.files if np.asarray(z[k]).dtype.kind in "fiu"}

out = {}
for f in sorted(set(os.listdir(DA)) & set(os.listdir(DB))):
    if not f.endswith((".json", ".npz")) or f.startswith("out_diff"):
        continue
    try:
        a, b = load(os.path.join(DA, f)), load(os.path.join(DB, f))
    except Exception as e:                          # e.g. a file still being written
        print("%-22s unreadable: %s" % (f, e)); continue
    n = ch = 0; worst = []; miss = sorted(set(a) ^ set(b))
    for k in set(a) & set(b):
        x, y = a[k], b[k]
        if x.shape != y.shape:
            worst.append((np.inf, k)); ch += 1; continue
        n += x.size; ok = np.isfinite(x) & np.isfinite(y); same = (x == y) | (np.isnan(x) & np.isnan(y))
        ch += int((~same).sum())
        if (~same & ok).any():
            sc = 1e-6 * max(np.nanmax(np.abs(x[ok])), np.nanmax(np.abs(y[ok])), 1e-300)      # values near 0 of this quantity: change relative to 1e-6 of its scale
            m = ~same & ok; r = np.abs(y[m] - x[m]) / np.maximum(np.maximum(np.abs(x[m]), np.abs(y[m])), sc); worst.append((float(r.max()), k))
    worst.sort(reverse=True)
    out[f] = dict(n=n, changed=ch, max_rel=worst[0][0] if worst else 0.0, top=worst[:6], keys_only_in_one=miss[:10])
    print("%-22s %7d numbers, %6d changed, max rel %.2e  %s%s" % (f, n, ch, out[f]["max_rel"], "; ".join("%s %.1e" % (k, r) for r, k in worst[:4]),
                                                                  ("  | keys in one only: %d" % len(miss)) if miss else ""))
json.dump(out, open(os.path.join(DB, "out_diff_%s.json" % A), "w"), indent=1, default=str)
