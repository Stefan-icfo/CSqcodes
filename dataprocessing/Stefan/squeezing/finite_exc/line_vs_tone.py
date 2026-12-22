"""#1 (baseline): power of the central driven peak (|x| < 0.7 kHz: delta peak, 50 Hz lines, pedestal) against the power of every fixed line
of fixed_lines_1.json (position independent of drive), per slice, in P - N and in the background run N alone; the centre bin against the rest
of the central peak. #4 (3.35-Hz bins): carrier (+-20 Hz), the lines at k*50 Hz (k = +-1..+-8, +-20 Hz each) and the rest within +-0.7 kHz.
Line power = sum over the line's bins (+-pad) above a local baseline (median within +-1 kHz outside the line and the central peak).
usage: python line_vs_tone.py -> out_v1/line_vs_tone.json and printout"""
import os, sys, json, numpy as np
import fe_data as FD
x, R, C = FD.data(with_bursts=False); bw = np.median(np.diff(x)) * 1e3; F = json.load(open(os.path.join(FD.INP, "fixed_lines_1.json"))); pad = F["pad_kHz"]
cen = np.abs(x) < 0.7; out = dict(one=[], four=[])


def excess(y, l):
    m = (x > l["lo"] - pad) & (x < l["hi"] + pad); ring = (np.abs(x - l["x"]) < 1.0) & ~m & ~cen
    return float((y[m] - np.median(y[ring])).sum() * bw)


NL = [excess(C["N"], l) for l in F["fixed"]]                       # the same lines in the background run (no drive)
for r in R:
    if r["drive_uV"] == 3418:
        continue
    y = r["P"] - r["N"] - r["floor"]; Pc = float(y[cen].sum() * bw); P0 = float(y[r["itone"]] * bw)
    out["one"].append(dict(V=r["drive_uV"] / 1e3, central=Pc, centre_bin=P0, lines=[dict(x=l["x"], P=excess(y, l), N=n) for l, n in zip(F["fixed"], NL)]))
sys.argv = ["kerr_fit.py"]; sys.path.insert(0, os.path.dirname(FD.HERE))
import kerr_fit as KF
lab, db, bg, ids, tid = [d for d in KF.DATASETS if d[0] == "4 v4 152"][0][:5]
x4, sp4, dr4 = KF.cached(os.path.basename(db)[:-3], db, bg, ids, tid)[:3]; fF = KF.find_tone(x4, sp4)[0]; d4 = (x4 - fF) * 1e6; b4 = np.median(np.diff(d4))
for S, V in zip(sp4, dr4):
    s = S * 1e15; base = np.median(s[(np.abs(d4) > 700) & (np.abs(d4) < 1200)]); s = s - base; P = lambda lo, hi: float(s[(d4 > lo) & (d4 < hi)].sum() * b4)
    tot, car = P(-700, 700), P(-20, 20); ln = {k: P(50 * k - 20, 50 * k + 20) for k in range(-8, 9) if k}
    out["four"].append(dict(V=float(V) / 1e3, total=tot, carrier=car, lines=ln, rest=tot - car - sum(ln.values())))
json.dump(dict(fixed=F["fixed"], bin_Hz=bw, **out), open(os.path.join(FD.INP, "line_vs_tone.json"), "w"), indent=1, default=float)
print("#1: fixed lines, power in P - N relative to the central peak (|x| < 0.7 kHz); in brackets the line's power in the background run N")
hi = [o for o in out["one"] if o["V"] >= 1.6]
for j, l in enumerate(F["fixed"]):
    rr = [o["lines"][j]["P"] / o["central"] for o in hi]
    print("  x %+8.3f kHz: %s   (N %.3g fW)" % (l["x"], " ".join("%+.1e" % v for v in rr), NL[j]))
print("  drives:", " ".join("%.2f" % o["V"] for o in hi))
for o in out["one"]:
    s = sum(q["P"] for q in o["lines"])
    print("  %.3f mV  central %.3g fW  centre bin / central %.2f  sum of fixed lines (P-N) %.3g fW = %.2e of central" % (o["V"], o["central"], o["centre_bin"] / o["central"], s, s / o["central"]))
print("#4 (3.35 Hz): carrier / total within +-0.7 kHz, lines k*50 Hz / total, rest / total")
for o in out["four"]:
    print("  %.3f mV  total %.3g fW  carrier %.2f  +-50 %.2f/%.2f  +-100 %.2f/%.2f  all lines %.2f  rest %.2f" % (o["V"], o["total"], o["carrier"] / o["total"], o["lines"][1] / o["total"],
          o["lines"][-1] / o["total"], o["lines"][2] / o["total"], o["lines"][-2] / o["total"], sum(o["lines"].values()) / o["total"], o["rest"] / o["total"]))
