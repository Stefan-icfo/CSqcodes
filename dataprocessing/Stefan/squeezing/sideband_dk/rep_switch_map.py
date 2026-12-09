"""Repeat ladder in time order (0.55-5.9 mV, rep1/rep2 alternating, 3.42 mV excluded, ~3.9 h): strong and weak sideband of every 10-burst
block (7 s) on the outward axis (burst_slices.metrics), the strong one normalised to its run-mean peak and both as change from the run mean;
n_d and strong centroid per block (rep_blocks.npz). Block spectra cached in rep_switch_map.npz. usage: python rep_switch_map.py -> rep_switch_map.png"""
import os, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import burst_view as BV
from burst_slices import metrics, center, XS
J = json.load(open(os.path.join(BV.HERE, "rep_ladder.json"))); Z = dict(np.load(os.path.join(BV.HERE, "rep_blocks.npz")))
RUNS = sorted(((J["runs"][lad][str(int(round(o["V"] * 1e3)))]["2D"], lad, o) for lad in ("rep1", "rep2") for o in J["rows"][lad]), key=lambda x: x[0])
fc = os.path.join(BV.HERE, "rep_switch_map.npz")
if not os.path.exists(fc):
    C = {}
    for rid, lad, o in RUNS:
        fs, S = BV.load(rid); df = (fs - fs[np.argmax(S.mean(0))]) / 1e3; Sg = S - BV.B
        Sg -= np.median(Sg[:, (np.abs(df) > 90) & (np.abs(df) < 110)], 1)[:, None]; Bk = Sg[:len(Sg) // 10 * 10].reshape(-1, 10, len(df)).mean(1)
        _, C["%d_up" % rid], C["%d_lo" % rid] = metrics(Bk, df, center(Sg.mean(0), df, o["w"])); print(rid, flush=True)
    np.savez(fc, **C)
C = dict(np.load(fc)); nb = [len(C["%d_up" % r]) for r, _, _ in RUNS]; x0 = np.r_[0, np.cumsum(nb)]; ye = np.r_[XS - 0.0352, XS[-1] + 0.0352]
fig, ax = plt.subplots(5, 1, figsize=(18, 14), sharex=True, gridspec_kw=dict(height_ratios=[1, 1, 1, 0.6, 0.6]))
for i, (r, lad, o) in enumerate(RUNS):
    up, lo = C["%d_up" % r], C["%d_lo" % r]; cen, nd = Z["%s_%d" % (lad, int(round(o["V"] * 1e3)))][:2]; te, t = x0[i] + np.arange(nb[i] + 1), x0[i] + np.arange(nb[i]) + 0.5
    pu, pl = (y.mean(0)[np.abs(XS) <= 0.5].max() for y in (up, lo))
    p0 = ax[0].pcolormesh(te, ye, up.T / pu, cmap="magma", vmin=0, vmax=1.4)
    p1 = ax[1].pcolormesh(te, ye, (up - up.mean(0)).T / pu, cmap="RdBu_r", vmin=-0.5, vmax=0.5)
    ax[2].pcolormesh(te, ye, (lo - lo.mean(0)).T / pl, cmap="RdBu_r", vmin=-0.5, vmax=0.5)
    ax[3].plot(t, 100 * (nd / nd.mean() - 1), color="C1", lw=0.9); ax[4].plot(t, 1e3 * (cen - cen.mean()), color="C2", lw=0.9)
    for a in ax:
        a.axvline(x0[i], color="w" if a in ax[:3] else "0.6", lw=0.8)
for a, p, lab in ((ax[0], p0, "/ run-mean peak"), (ax[1], p1, "change / run-mean peak"), (ax[2], p1, "change / run-mean peak")):
    fig.colorbar(p, cax=a.inset_axes([1.005, 0, 0.008, 1]), label=lab); a.set_ylabel("outward from $\omega_j$ (kHz)")
ax[0].set_title("#1 repeat ladder in time order (v2 1120-1175, 3 Aug 2025 00:46-04:51, fridge 34 mK; 3.42 mV left out): every 10-burst block (7 s); runs 9 min, separated by lines", fontsize=10)
ax[1].set_title("strong sideband: change from its run mean", fontsize=9); ax[2].set_title("weak sideband: change from its run mean", fontsize=9)
ax[0].text(0.002, 0.95, "strong sideband", transform=ax[0].transAxes, color="w", fontsize=9, va="top")
ax[3].set_ylabel("tone $n_d$\n(% from run mean)"); ax[4].set_ylabel("strong centroid\n(Hz from run mean)"); ax[3].set_ylim(-60, 60); ax[4].set_ylim(-150, 150)
ax[4].set_xticks((x0[:-1] + x0[1:]) / 2); ax[4].set_xticklabels(["%.2f\n%s" % (o["V"], lad[-1]) for _, lad, o in RUNS], fontsize=7)
for a in ax[:3]:
    a.set_ylim(-2, 2.5)
ax[4].set_xlabel("drive (mV) and repetition (1, 2) of each run"); ax[4].set_xlim(0, x0[-1])
fig.tight_layout(); fig.savefig(os.path.join(BV.HERE, "rep_switch_map.png"), dpi=100); plt.close(fig)
