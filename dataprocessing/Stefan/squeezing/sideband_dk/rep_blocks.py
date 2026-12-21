"""Repeat ladder and #1: per 10-burst block (7 s) strong centroid w_j (burst_slices), n_d (tone, as rep_ladder) and core R -> rep_blocks.npz. usage: python rep_blocks.py"""
import os, json, numpy as np

import burst_view as BV
from burst_slices import metrics, center
J = json.load(open(os.path.join(BV.HERE, "rep_ladder.json"))); A0, NR = J["A0"], J["NR"]
fs = BV.load(995)[0]; S1 = BV.load(995)[1] - BV.B; df = (fs - fs[np.argmax(S1)]) / 1e3; bw = np.median(np.diff(fs)); FAR = (np.abs(df) > 90) & (np.abs(df) < 110)


def tone(y):
    Pt = 0.0
    for s in (1, -1):
        m = (s * df >= 0) & (s * df < 0.7); lv = np.median(y[(s * df > 0.7) & (s * df < 1.0)]); Pt += (y[m] - lv).sum() * bw; y = y.copy(); y[m] = lv
    return Pt


out = {}
for lad, rows in J["rows"].items():
    for o in rows:
        rid2 = J["runs"][lad][str(int(round(o["V"] * 1e3)))]["2D"]; fs2, S = BV.load(rid2); Sg = S - BV.B
        Sg -= np.median(Sg[:, FAR], 1)[:, None]; Bk = Sg[:len(Sg) // 10 * 10].reshape(-1, 10, len(fs)).mean(1)
        w = center(Sg.mean(0), df, o["w"]); m = metrics(Bk, df, w)[0]
        nd = np.array([tone(b) for b in Bk]) / A0 * NR
        out["%s_%d" % (lad, int(round(o["V"] * 1e3)))] = np.array([m["cen"], nd, m["R"], m["core"]])
        print(lad, o["V"], len(Bk), flush=True)
np.savez(os.path.join(BV.HERE, "rep_blocks.npz") if BV.FILT else   # FE_FILTER: in BV.HERE, where rep_f0 ... rep_switch_map read it
         r"C:\Users\SFORST~1\AppData\Local\Temp\claude\6d9884ff7ee6b0ed\a53ab823-6c9e-4afe-8982-e51766cda100\scratchpad\rep_blocks.npz", **out)
