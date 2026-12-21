"""Two forms? Per drive, every 10-burst block (7 s) of #1, rep1 and rep2 in the (w_j, n_d) plane (rep_blocks.npz: strong centroid, tone n_d),
with Duffing curves of constant drive force through each run's median (K of rep_f0.json, dw varied, upper branch): a jump of f0 moves a
block along its curve, two fixed forms give two clusters. usage: python rep_forms.py -> rep_forms.png"""
import os, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); FILT = os.environ.get("FE_FILTER", ""); HERE = os.path.join(HERE, "out_filter", FILT) if FILT else HERE   # as burst_view
Z = dict(np.load(os.path.join(HERE, "rep_blocks.npz"))); K = json.load(open(os.path.join(HERE, "rep_f0.json")))["K"]
DV = sorted({int(k.split("_")[1]) for k in Z})


def curve(w, nd):                                            # constant force through (w, nd): dw from the Duffing relations, then u(dw) on the upper branch
    u = K * nd; d = 2 * u - np.sqrt(u * u + w * w); F2 = u * (u - d) ** 2; dd = np.linspace(d - 2.5, d + 2.5, 200)
    uu = np.array([np.roots([1, -2 * x, x * x, -F2]) for x in dd]); uu = np.where(np.abs(uu.imag) < 1e-9, uu.real, -np.inf).max(1)
    return np.sqrt((uu - dd) * (3 * uu - dd)), uu / K


fig, ax = plt.subplots(3, 5, figsize=(18, 10.5))
for a, dv in zip(ax.flat, DV):
    for lad, c, lab in (("#1", "k", "#1 (97 s)"), ("rep1", "C0", "rep1 (9 min)"), ("rep2", "C3", "rep2 (9 min)")):
        w, nd = Z["%s_%d" % (lad, dv)][:2]; a.plot(w, nd, ".", color=c, ms=3.5, alpha=0.6, label=lab)
        wc, nc = curve(np.median(w), np.median(nd)); a.plot(wc, nc, "-", color=c, lw=0.8, alpha=0.8)
    W = np.concatenate([Z["%s_%d" % (l, dv)][0] for l in ("#1", "rep1", "rep2")]); N = np.concatenate([Z["%s_%d" % (l, dv)][1] for l in ("#1", "rep1", "rep2")])
    a.set(xlim=(W.min() - 0.15, W.max() + 0.15), ylim=(0, 1.15 * N.max()), title="%.2f mV" % (dv / 1e3), xlabel=r"strong centroid $\omega_j$ (kHz)", ylabel="$n_d$ (tone)")
ax.flat[0].legend(fontsize=7, title="dots: 7-s blocks", title_fontsize=7)
for a in ax.flat[len(DV):]:
    a.axis("off")
fig.suptitle("#1 and its repeat ladder (fridge 34 mK): 7-s blocks in the $(\omega_j, n_d)$ plane; lines: Duffing at constant drive force, $\delta\omega$ varied "
             "($K$ = %.2f kHz), through each run's median" % K, fontsize=10)
fig.tight_layout(); fig.savefig(os.path.join(HERE, "rep_forms.png"), dpi=100); plt.close(fig)
