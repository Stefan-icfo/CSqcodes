"""k_vs_f0.py under memo v34's assumption (k_vs_f0.py itself untouched): satellites from the kerr_v34/ summary (200 mK, one
calibration per gate group); foldover and Route B rescaled from their own temperature to 200 mK, K ~ 1/(nbar+1/2); v39 K_th
at 200-202 mK unchanged.  Figures written to kerr_v34/."""
import os, sys, csv, numpy as np
W = os.path.dirname(os.path.abspath(__file__)); SQ = os.path.dirname(W)
sys.path.insert(0, SQ)
S = {r["label"].split()[0]: r for r in csv.DictReader(open(os.path.join(W, "kerr_summary.csv")))}
TF = {"v8 67": 0.131855, "C v8 1297": 0.136525, "B v8 460": 0.13207, "B v8 1160": 0.13344, "v9 83": 0.140285,
      "v9 376": 0.140285, "v9 758": 0.140285, "g2 -3.735 Route B": 0.13289}           # foldover_summary.csv; v8 run 253
nb = lambda T, f: 1 / np.expm1(6.62607015e-34 * f * 1e6 / (1.380649e-23 * T)) + 0.5


def v34(p):
    if p[0].startswith("#"):
        return (p[0], float(S[p[0][1:]]["f0_MHz"]), float(S[p[0][1:]]["K_hz"])) + p[3:]
    if p[0] in TF:
        return (p[0], p[1], p[2] * nb(TF[p[0]], p[1]) / nb(0.2, p[1])) + p[3:]
    return p


src = open(os.path.join(SQ, "k_vs_f0.py")).read()
src = src.replace("\nsag = lambda", "\nP = [V34(p) for p in P]\nfor p in P: print('  v34 %-18s f0 %.3f K %.4g' % p[:3])\nsag = lambda", 1)
GA = '{"#1": "A: #1, #3-#6", "#3": "", "#4": "", "#5": "", "#6": ""}'          # group A is one cluster now: one label
for a, b in (("across gate configurations (CD12)", "(CD12; 200 mK assumed, one calibration per gate group)"),
             ("frequency (foldover left out)\"", "frequency (foldover left out; 200 mK assumed, one calibration per gate group)\""),
             ("for p in P:\n    ax.semilogy(p[1], p[2], mk[p[3]]", "ID.update(%s)\nfor p in P:\n    ax.semilogy(p[1], p[2], mk[p[3]]" % GA),
             ("ax.annotate(p[0], (p[1], p[2])", "ax.annotate(%s.get(p[0], p[0]), (p[1], p[2])" % GA)):
    assert src.count(a) == 1, a
    src = src.replace(a, b)
assert src.count('os.path.join(HERE, "figs", ') == 2
src = src.replace('os.path.join(HERE, "figs", ', "os.path.join(%r, " % W)
exec(compile(src, os.path.join(SQ, "k_vs_f0.py"), "exec"), {"__name__": "__main__", "__file__": os.path.join(SQ, "k_vs_f0.py"), "V34": v34})
