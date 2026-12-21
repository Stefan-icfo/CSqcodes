"""#1, readout-filter reanalysis (Block 2): the sideband R / theta / K numbers before (sideband_dk) and with h divided out (out_filter/emp).
usage: python filter_compare.py -> out_filter/emp/filter_compare_1.png, filter_compare_table.tex and printout"""
import os, json, datetime, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); NEW = os.path.join(HERE, "out_filter", "emp")
ld = lambda d, f: json.load(open(os.path.join(d, f))) if os.path.exists(os.path.join(d, f)) else None
byV = lambda J: {round(r["V"], 3): r for r in J["rows"] if round(r["V"], 3) != 3.418} if J else {}    # 3.42 mV dropped (user rule)
M, W, S, P, C = [[ld(d, f) for d in (HERE, NEW)] for f in ("mf_1.json", "win_1.json", "sb_dk_1_v2_951.json", "rep_ladder.json", "own_cal.json")]
q = lambda v: "--" if v is None or not np.isfinite(v) else "%.3g" % v
print("model-free sums (mf_1) and S/B > 1 windows (win_1): before -> filter")
for V in sorted(set(byV(M[0])) | set(byV(M[1]))):
    a, b, c, d = byV(M[0]).get(V, {}), byV(M[1]).get(V, {}), byV(W[0]).get(V, {}), byV(W[1]).get(V, {})
    print("  %5.3f mV  mf: R %s -> %s  theta %s -> %s  tot %s -> %s  K %s -> %s | win: R %s -> %s  theta %s -> %s" % (V, *[q(x.get(k)) for k in ("R",) for x in (a, b)],
          *[q(x.get(k)) for k in ("th",) for x in (a, b)], *[q(x.get(k)) for k in ("tot",) for x in (a, b)], *[q(x.get(k)) for k in ("K",) for x in (a, b)],
          *[q(x.get(k)) for k in ("R",) for x in (c, d)], *[q(x.get(k)) for k in ("th",) for x in (c, d)]))
with open(os.path.join(NEW, "filter_compare_table.tex"), "w") as fh:                       # LaTeX rows of the memo table (readout_filter_sidebands)
    for V in sorted(byV(M[0])):
        a, b, c, d = byV(M[0])[V], byV(M[1])[V], byV(W[0])[V], byV(W[1])[V]
        fh.write("%.3f & %.1f & %.1f & %.2f & %.2f & %.2f & %.2f & %.2f & %.2f & %.2f & %.2f\\\\\n" % (V, c["R"], d["R"], c["th"], d["th"], a["R"], b["R"], a["tot"], b["tot"], a["K"], b["K"]))
if S[0] and S[1]:
    print("sb_dk fits: Kth_dk %s -> %s Hz; K_A per row (Hz):" % (q(S[0]["Kth_dk"]), q(S[1]["Kth_dk"])),
          "  ".join("%d: %s -> %s" % (a["drive"], q(a.get("K_A")), q(b.get("K_A"))) for a, b in zip(S[0]["rows"], S[1]["rows"]) if a["drive"] == b["drive"]))
for d, tag in ((P[0], "before"), (P[1], "filter")):
    if d:
        print("repeat ladder medians (%s): " % tag + "  ".join("%s %s" % (k, " / ".join("%s %s" % (l, q(v)) for l, v in d["summary"][k]["med"].items())) for k in ("R", "th", "nd", "K")))
for d, tag in ((C[0], "before"), (C[1], "filter")):
    if d:
        print("own low-drive reference / run 1185 (%s): " % tag + "  ".join("%s %s" % (k, q(v["ratio"])) for k, v in d["ladders"].items()))
fig, ax = plt.subplots(2, 2, figsize=(12, 8)); ax = ax.ravel()
for a, J, key, lab in ((ax[0], W, "th", "$\\theta$, S/B > 1 windows"), (ax[1], W, "R", "R, S/B > 1 windows"), (ax[2], M, "tot", "(A$_+$ + A$_-$) / A$_{th}$, full sums"),
                       (ax[3], M, "K", "K from the tone (kHz), model-free")):
    for i, (J_, mk, tg) in enumerate(zip(J, ("o", "s"), ("before", "readout filter divided out (sums to $\\pm$40 kHz)"))):
        if J_:
            rr = [r for r in J_["rows"] if round(r["V"], 3) != 3.418]; V = np.array([r["V"] for r in rr]); y = np.array([r.get(key, np.nan) for r in rr], float)
            a.plot(V, y, mk, ms=6, mfc="none" if i == 0 else "C%d" % i, color="C%d" % i, label=tg)
    a.set(xscale="log", xlabel="drive (mV)", title=lab); a.grid(alpha=0.3); a.title.set_fontsize(10)
ax[0].axhline(1, color="0.5", lw=0.8); ax[0].legend(fontsize=8)
DAY = datetime.datetime.fromtimestamp(1754144962).strftime("%Y-%m-%d")
TL = next("fridge %.0f mK" % (1e3 * float(l.split()[2])) for l in open(os.path.join(HERE, *[".."] * 4, "minmaxtemp_triton2_CD12_B5_F4.txt")) if l.split()[0] == DAY)
fig.suptitle("#1 (%s): sideband numbers before and with the readout gain h divided out (3.42 mV left out)" % TL, fontsize=11)
fig.tight_layout(); fig.savefig(os.path.join(NEW, "filter_compare_1.png"), dpi=110)
