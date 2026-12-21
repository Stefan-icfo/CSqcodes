"""Figures of memo sideband_A/slices_vs_bursts: (1) #1 ladder in time order, 10-burst blocks and run means relative to a smooth trend in
drive; (2) repeat ladder (rep1, rep2: five 140-burst segments each) and #1 at the same drives; (3) profiles of neighbouring #1 slices
with their two halves. Reads burst_slices.json, burst_rep.json. usage: python burst_slices_plot.py"""
import os, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); FILT = os.environ.get("FE_FILTER", ""); HERE = os.path.join(HERE, "out_filter", FILT) if FILT else HERE   # as burst_view
A = json.load(open(os.path.join(HERE, "burst_slices.json"))); L1 = A["rows"]; XS = np.array(A["XS"])
P = json.load(open(os.path.join(HERE, "burst_rep.json"))); RP = P["rows"]
K = [("R", "$R$ (cores)"), ("up_in", "strong inner flank / core"), ("lo_in", "weak inner flank / core"), ("cen", r"strong centroid $\omega_j$")]
tr = {k: np.polyfit(np.log([o["V"] for o in L1 + RP]), np.log([o[k]["run"] for o in L1 + RP]), 2) for k, _ in K}
rel = lambda k, V, y: (np.asarray(y) / np.exp(np.polyval(tr[k], np.log(V))) - 1) * (1e3 * np.exp(np.polyval(tr[k], np.log(V))) if k == "cen" else 100)
unit = lambda k: "Hz" if k == "cen" else "%"

fig, ax = plt.subplots(len(K), 1, figsize=(13, 9.5), sharex=True)
for a, (k, lab) in zip(ax, K):
    for i, o in enumerate(L1):
        a.plot(i + (np.arange(14) + 0.5) / 14, rel(k, o["V"], o[k]["blk"]), ".", color="0.6", ms=3)
        m, e = rel(k, o["V"], o[k]["run"]), rel(k, o["V"], o[k]["run"] + o[k]["err"]) - rel(k, o["V"], o[k]["run"])
        a.fill_between([i + 0.02, i + 0.98], m - e, m + e, color="C3", alpha=0.35, lw=0); a.plot([i + 0.02, i + 0.98], [m, m], color="C3", lw=1.5)
        a.axvline(i, color="0.85", lw=0.8)
    a.axhline(0, color="k", lw=0.6); a.set_ylabel("%s\n(%s from trend)" % (lab, unit(k)), fontsize=8)
ax[0].set_title("#1 (v2 951), fridge 34 mK: slices in time order (~1.7 min each); grey: 10-burst blocks (7 s), red: slice mean $\\pm$ error from the blocks", fontsize=9)
ax[-1].set_xticks(np.arange(len(L1)) + 0.5); ax[-1].set_xticklabels(["%.2f" % o["V"] for o in L1], fontsize=8); ax[-1].set_xlabel("drive (mV), one slice each")
fig.tight_layout(); fig.savefig(os.path.join(HERE, "slices_time.png"), dpi=110); plt.close(fig)

fig, ax = plt.subplots(len(K), 1, figsize=(11, 9.5), sharex=True)
for a, (k, lab) in zip(ax, K):
    for o in L1:
        y = rel(k, o["V"], o[k]["run"]); e = rel(k, o["V"], o[k]["run"] + o[k]["err"]) - y
        a.errorbar(o["V"] / 1.04, y, e, fmt="o", color="k", ms=4, label="#1 ladder (140 bursts)" if o is L1[0] else None)
    for o in RP:
        f, c = (1.0, "C0") if o["rep"] == 1 else (1.04, "C3")
        a.plot(o["V"] * f * np.ones(5), rel(k, o["V"], o[k]["seg"]), ".", color=c, ms=3, alpha=0.6)
        y = rel(k, o["V"], o[k]["run"]); e = rel(k, o["V"], o[k]["run"] + o[k]["err"]) - y
        a.errorbar(o["V"] * f, y, e, fmt="s", color=c, mfc="none", ms=5, label="repeat ladder, rep%d (700 bursts; dots: 140-burst segments)" % o["rep"]
                   if o is [q for q in RP if q["rep"] == o["rep"]][0] else None)
    a.axhline(0, color="0.5", lw=0.6); a.set_ylabel("%s\n(%s from trend)" % (lab, unit(k)), fontsize=8)
ax[0].legend(fontsize=7, ncol=3); ax[0].set_title("#1 ladder and the repeat ladder ~8 h later (rep1, rep2 back to back, 9 min each), same gates, fridge 34 mK", fontsize=9)
ax[-1].set(xscale="log", xlabel="drive (mV)"); fig.tight_layout(); fig.savefig(os.path.join(HERE, "slices_repeat.png"), dpi=110); plt.close(fig)

fig, ax = plt.subplots(1, 2, figsize=(12, 4))
for a, (s, Vs, ttl) in zip(ax, ((0, (0.66, 0.80, 0.95), "strong sideband"), (1, (2.37, 2.85, 4.10), "weak sideband"))):
    for V, c in zip(Vs, ("C0", "C3", "C2")):
        o = [q for q in L1 if abs(q["V"] - V) < 0.01][0]; y = np.array(o["lo" if s else "up"]); nrm = y[np.abs(XS) <= 0.4].sum()
        a.plot(XS, y / nrm, color=c, lw=1.4, label="%.2f mV" % V)
        for h, ls in (("h1", "--"), ("h2", ":")):
            yh = np.array(o[h][s]); a.plot(XS, yh / yh[np.abs(XS) <= 0.4].sum(), ls, color=c, lw=0.9)
    a.set(xlabel=r"outward from the sideband centre (kHz)", ylabel="signal / core sum", title="#1: %s of three neighbouring slices; dashed, dotted: their first and second halves" % ttl)
    a.title.set_fontsize(8); a.legend(fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(HERE, "slices_profiles.png"), dpi=110); plt.close(fig)
