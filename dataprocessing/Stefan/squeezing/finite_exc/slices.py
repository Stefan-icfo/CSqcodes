"""Simple figure of a fit: one panel per drive, whole spectrum, data (black) and model (red), log scale; optionally a second fit of
the same rows for comparison (green). usage: python slices.py NAME [REF] -> out_v1/slices_NAME.png"""
import os, sys, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ld = lambda n: json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "out_v1", "fit_%s.json" % n)))
NAME = sys.argv[1]; F = ld(NAME); G = ld(sys.argv[2]) if len(sys.argv) > 2 else None
MOD = lambda F: ("with noise level $\\propto V^{%.2f}$" % F["params"]["pn"] if "pn" in F["params"] else
                 "D2 ($K_2$ free)" if F.get("k2_fixed") is None else "D ($K_2=0$)")
sys.argv = ["d2fit.py", NAME] + ["%s=%s" % kv for kv in F["opt"].items()] + [f for f in F["flags"] if f != "k2"]
import d2fit as DF, datetime
DAY = datetime.datetime.fromtimestamp(DF.FD.ladder()[0]["t_start"]).strftime("%Y-%m-%d")
TL = next("fridge %.0f mK" % (1e3 * float(l.split()[2])) for l in open(os.path.join(DF.FD.HERE, *[".."] * 4, "minmaxtemp_triton2_CD12_B5_F4.txt")) if l.split()[0] == DAY)
x, bw, use, tw, R, IV = DF.prepare(); p = F["params"]; w = (x > -15) & (x < 30)
fig, ax = plt.subplots(len(R), 1, figsize=(10, 1.9 * len(R)), sharex=True)
for a, r, m, q in zip(ax, R, F["model"], F["parts"]):
    S = np.array(m["S"]); y = r["P"] - r["N"] - r["floor"]; mod = DF.mu_of(p, r, S, x) - r["N"] - r["floor"]; bg = mod - p["A_T"] * 1e3 * S
    a.semilogy(x[w], np.maximum(y[w], 0.05), color="k", lw=0.6, label="data")
    if G:
        g = next(m_ for m_ in G["model"] if m_["label"] == r["label"]); mg = DF.mu_of(G["params"], r, np.array(g["S"]), x) - r["N"] - r["floor"]
        a.semilogy(x[w], np.where(r["use"], mg, np.nan)[w], color="C2", lw=0.9, label="model %s, other memo" % MOD(G))
    a.semilogy(x[w], np.where(r["use"], mod, np.nan)[w], color="C3", lw=1.1, label="model" if not G else "model %s" % MOD(F))
    if DF.BGN:
        a.semilogy(x[w], bg[w], color="C0", lw=0.9, ls="--", label=("flat" if DF.BGN == "flat" else "smooth") + " background (part of the model)")
    for lo, hi in IV + [(-0.7, 0.7)]:
        if hi > -15 and lo < 30:
            a.axvspan(lo, hi, color="0.9", lw=0, zorder=0)
    a.set(ylim=(0.3, 2 * y[w & ~tw].max()), xlim=(-15, 30)); a.text(0.01, 0.82, "%s    misfit %.1f per bin" % (r["label"], q["whittle"] / q["nbins"]), transform=a.transAxes, fontsize=9)
ax[0].legend(loc="upper right", fontsize=8); ax[-1].set_xlabel("offset from drive frequency (kHz)"); fig.supylabel("signal (fW/Hz)")
ax[0].set_title("#1, %s: stochastic Duffing model %s, one parameter set for all drives (grey: masked)" % (TL, MOD(F)) if G else
                "#1, %s: stochastic Duffing model, one parameter set for all drives (grey: masked)" % TL, fontsize=10)
fig.tight_layout(); fig.savefig(os.path.join(DF.FD.OUT, "slices_%s.png" % NAME), dpi=110)
