"""One slice of #1: data, the v5 joint flat-background model (all_TDflat7.json) and fits of this slice alone with the same model
(fit_NAME.json, flat background). usage: python slice_refit.py 107 TDflat107a [TDflat107b ...] -> out_v1/slice_refit_107.png"""
import os, sys, json, datetime, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "out_v1"); UV = int(sys.argv[1]); NAMES = sys.argv[2:]
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "..", "..", "simulations")))
sys.argv = ["thermal_duffing_fit.py", "x", "rows=%d" % UV, "bg=flat"]
import thermal_duffing_fit as T
import fe_data as FD
x, bw, use, tw, R, IV = T.prepare(); r = R[0]; y = r["P"] - r["N"] - r["floor"]
DAY = datetime.datetime.fromtimestamp(FD.ladder()[0]["t_start"]).strftime("%Y-%m-%d")
TL = next("fridge %.0f mK" % (1e3 * float(l.split()[2])) for l in open(os.path.join(FD.HERE, *[".."] * 4, "minmaxtemp_triton2_CD12_B5_F4.txt")) if l.split()[0] == DAY)
A7 = json.load(open(os.path.join(OUT, "all_TDflat7.json"))); J = next(o for o in A7["rows"] if o["uV"] == UV)
C = [("v5 joint fit (0.55-5.91 mV)", A7["params"], np.array(J["S"]), J["misfit"], "C0", "--")]
for i, n in enumerate(NAMES):
    F = json.load(open(os.path.join(OUT, "fit_%s.json" % n))); q = F["parts"][0]
    C.append(("this slice alone, start %s" % n[-1], F["params"], np.array(F["model"][0]["S"]), q["whittle"] / q["nbins"], "C%d" % (i + 1), "-"))
fig, ax = plt.subplots(1, 2, figsize=(14, 4.2), gridspec_kw=dict(width_ratios=[1.6, 1]))
for a, (lo, hi) in zip(ax, [(-15, 30), (-6, 12)]):
    w = (x > lo) & (x < hi); a.semilogy(x[w], np.maximum(y[w], 0.05), color="k", lw=0.6, label="data")
    for lab, p, S, m, c, ls in C:
        mod = T.DF.mu_of(p, r, S, x) - r["N"] - r["floor"]
        a.semilogy(x[w], np.where(r["use"], mod, np.nan)[w], color=c, ls=ls, lw=1.2,
                   label="%s: misfit %.1f\n  $\\delta$ %.2f, $k_1$ %.2f, $\\gamma$ %.3f kHz, drive $cV$ %.3f" % (lab, m, p["delta"], p["k1"], p["gamma"], p["c"] * r["V"]))
    for l0, h0 in IV + [(-0.7, 0.7)]:
        if h0 > lo and l0 < hi:
            a.axvspan(l0, h0, color="0.9", lw=0, zorder=0)
    a.set(xlim=(lo, hi), ylim=(0.3, 2 * y[w & ~tw].max()), xlabel="offset from drive frequency (kHz)")
ax[0].set_ylabel("signal minus $N$ and floor (fW/Hz)"); ax[1].legend(fontsize=7, loc="upper right")
ax[0].set_title("#1, %s, %s: flat background, same model, fitted to this slice alone (misfit per pair of bins, 0.5 = noise)" % (TL, r["label"]), fontsize=10, loc="left")
fig.tight_layout(); fig.savefig(os.path.join(OUT, "slice_refit_%d.png" % UV), dpi=110)
