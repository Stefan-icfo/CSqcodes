"""k_vs_f0.py with the group-A points of the kerr_v33/ summary; figures written to kerr_v33/ (k_vs_f0.py itself untouched)."""
import os, re, sys, csv
W = os.path.dirname(os.path.abspath(__file__)); SQ = os.path.dirname(W)
sys.path.insert(0, SQ)
S = {r["label"].split()[0]: r for r in csv.DictReader(open(os.path.join(W, "kerr_summary.csv")))}
src = open(os.path.join(SQ, "k_vs_f0.py")).read()
for n in "13456":
    src, k = re.subn(r'\("#%s", [\d.]+, [\d.]+,' % n, '("#%s", %.3f, %.0f,' % (n, float(S[n]["f0_MHz"]), float(S[n]["K_hz"])), src)
    assert k == 1, n
assert src.count('os.path.join(HERE, "figs", ') == 2
src = src.replace('os.path.join(HERE, "figs", ', "os.path.join(%r, " % W)
exec(compile(src, os.path.join(SQ, "k_vs_f0.py"), "exec"), {"__name__": "__main__", "__file__": os.path.join(SQ, "k_vs_f0.py")})
