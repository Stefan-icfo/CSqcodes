"""Group-A ladders #1, #4, #5, #6 (same gates): shape numbers of each slice (burst_slices.metrics on the 1D spectra, 70 Hz bins), errors
from Monte-Carlo noise (per-bin relative noise from the far region, applied to the raw PSD = signal + background run; FE_FILTER, #1: raw PSD from the unfiltered cache, noise divided by h); second differences
in ln V against these errors; are the slice-to-slice wiggles the same in all ladders (drive-specific) or not (random, slow)?
3.42 mV excluded. usage: python slice_shapes.py -> slice_shapes.json"""
import os, json, numpy as np
import sb_dk_fit as SB
from burst_slices import metrics, center, second_diff, NAMES
KF = SB.KF; rng = np.random.default_rng(1); out = {}
for n in "1456":
    LAB = [l for l in SB.LABELS if l.split()[0] == n][0]; _, db, bg, ids, tid, _, _ = [d for d in KF.DATASETS if d[0] == LAB][0]
    x0, sp0, drives = KF.cached(os.path.basename(db)[:-3], db, bg, ids, tid)[:3]; fF = KF.find_tone(x0, sp0)[0]
    KF.qc.initialise_or_create_database_at(db); yb = KF.load_psd(bg)[1][:len(x0)]; yb = yb[::-1] if LAB in KF.MIRROR else yb
    x, sp = SB.bin70(x0, sp0 * 1e15); yb = SB.bin70(x0, yb * 1e15)[1]; df = (x - fF) * 1e3
    F, hh = bool(SB.FILT) and n == "1", 1.0                      # filter mode (#1): S = (P - N - far)/h, MC noise = raw-PSD noise / h
    if F:
        z = np.load(os.path.join(SB.SQ, "finite_exc", "out_filter", SB.FILT, "h_%s.npz" % SB.FILT)); hh = np.interp(x * 1e6, z["fs_Hz"], z["h"])
        sr = SB.bin70(x0, KF._cached(os.path.basename(db)[:-3], db, bg, ids, tid)[1] * 1e15)[1]   # unfiltered P - N (no fixed lines in #1)
    bad = np.zeros_like(df, bool)
    for a_, b_ in SB.excl_of(LAB):
        bad |= (df > a_ - 0.3) & (df < b_ + 0.3)
    far = (np.abs(df) > 30) & (np.abs(df) < 80) & ~bad
    rows = []
    for r in json.load(open(os.path.join(SB.HERE if n == "1" else os.path.join(SB.SQ, "sideband_dk"), "win_%s.json" % n)))["rows"]:   # #4-#6: unfiltered inputs
        if abs(r["V"] - 3.418) < 0.005:
            continue
        S = sp[r["k"]]; S = np.where(bad, np.interp(df, df[~bad], S[~bad]), S); raw = (sr[r["k"]] if F else S) + yb
        rel = np.std(np.diff(raw[far])) / np.sqrt(2) / np.mean(raw[far])                       # per-bin relative noise of this slice
        Sg = S - np.median(S[(np.abs(df) > 90) & (np.abs(df) < 110)])
        w = center(Sg, df, r["w"]); m = metrics(Sg, df, w)[0]; mc = metrics(Sg + rng.standard_normal((60, len(df))) * rel * raw / hh, df, w)[0]
        rows.append(dict(V=r["V"], w=r["w"], rel=float(rel), **{k: dict(run=float(m[k][0]), err=float(mc[k].std())) for k in m}))
    res = second_diff(rows)
    out[n] = dict(label=LAB, rows=rows, between=res)
    print("#%s %s: %d slices, per-bin noise %.1f-%.1f %% | second-diff chi2/dof: " % (n, LAB, len(rows), 100 * min(o["rel"] for o in rows), 100 * max(o["rel"] for o in rows))
          + "  ".join("%s %.1f" % (k, v["chi2"]) for k, v in res.items()), flush=True)
B = json.load(open(os.path.join(SB.HERE, "burst_slices.json")))["rows"]
print("#1 errors, Monte Carlo / bursts: " + "  ".join("%s %.2f" % (k, np.median([o[k]["err"] / b[k]["err"] for o, b in zip(out["1"]["rows"], B)])) for k in B[0] if isinstance(B[0][k], dict)))
for k in out["1"]["between"]:                                       # same drive, same wiggle? correlate second differences across ladders
    d = {n: dict(zip(np.round(out[n]["between"][k]["V"], 2), np.array(out[n]["between"][k]["d2"]) / np.array(out[n]["between"][k]["s2"]))) for n in out}
    cc = []
    for a_, b_ in (("1", "4"), ("1", "6"), ("4", "6"), ("4", "5"), ("1", "5")):
        v = sorted(set(d[a_]) & set(d[b_]))
        if len(v) >= 4:
            cc.append("%s-%s %+.2f (%d)" % (a_, b_, np.corrcoef([d[a_][q] for q in v], [d[b_][q] for q in v])[0, 1], len(v)))
    print("  %-7s second-diff correlation across ladders: %s" % (k, ", ".join(cc)))
json.dump(out, open(os.path.join(SB.HERE, "slice_shapes.json"), "w"), indent=1)
