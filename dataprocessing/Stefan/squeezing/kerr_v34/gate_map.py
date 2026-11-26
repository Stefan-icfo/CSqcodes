"""Satellite K+ of every ladder in gate space (g1, g2), under memo v34's assumption: mode at 200 mK, one thermal
calibration per gate group (kerr_v34/kerr_summary.csv).  Colour and size: K+ (log scale), value written next to each
symbol.  Ladders at identical gates are drawn around their gate point (black dot).  Gates from the .cache/cb_*.npz files."""
import os, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, LinearSegmentedColormap
from matplotlib.transforms import offset_copy

W = os.path.dirname(os.path.abspath(__file__)); SQ = os.path.dirname(W)
S = pd.read_csv(os.path.join(W, "kerr_summary.csv")).set_index("label")
G = {l: np.load(os.path.join(SQ, ".cache", "cb_%s.npz" % l.replace(" ", "_")), allow_pickle=True)["gates"] for l in S.index}
REF = {"1 v2 951", "7 v8 1074", "9 v8 1708", "10 v11 2948"}
INFO = dict(A=("Aug", "g3-g5 0.6 V", (0, 60), "center", "bottom"), B=("Sep", "g3 = -4.7 V, g4-g5 0.3 V", (-24, 0), "right", "center"),
            C=("Sep", "g3-g5 0.3 V", (0, -30), "center", "top"), D=("Oct", "g3-g5 0.4 V", (-24, 0), "right", "center"))
norm, cmap = LogNorm(5, 600), LinearSegmentedColormap.from_list("k", plt.cm.Blues(np.linspace(0.3, 1, 256)))
size = lambda k: 50 + 420 * norm(k)

fig, ax = plt.subplots(figsize=(10, 6.6))
for g in "ABCD":
    labs = [l for l in S.index if S.group[l] == g]
    x, y = G[labs[0]][:2]
    n = len(labs)
    ang = np.deg2rad(90 + 72 * np.arange(n)) if n > 2 else np.deg2rad([180, 0]) if n == 2 else [None]
    ax.plot(x, y, "k.", ms=5, zorder=4)
    for l, a in zip(labs, ang):
        k = S.K_hz[l]
        d = (0, 0) if a is None else (26 * np.cos(a), 26 * np.sin(a))
        if a is not None:
            ax.annotate("", (x, y), xytext=d, textcoords="offset points", arrowprops=dict(arrowstyle="-", color="0.6", lw=0.8))
        ax.scatter(x, y, s=size(k), c=[k], cmap=cmap, norm=norm, edgecolors="0.2", linewidths=0.8, zorder=5,
                   transform=offset_copy(ax.transData, fig=fig, x=d[0], y=d[1], units="points"))
        c = (1, 0) if a is None else (np.cos(a), np.sin(a))
        t = (d[0] + 16 * c[0] + (8 if a is None else 0), d[1] + 18 * c[1])
        ax.annotate("#%s %s%s" % (l.split()[0], "%.0f" % k if k >= 20 else "%.1f" % k, "*" if l in REF and n > 1 else ""), (x, y),
                    xytext=t, textcoords="offset points", fontsize=9.5, va="center",
                    ha="left" if c[0] > 0.3 else "right" if c[0] < -0.3 else "center")
    ks = S.K_hz[labs]
    txt = "%s   f$_0$ %.1f MHz, %s\n%s" % (g, S.f0_MHz[labs].mean(), INFO[g][0], INFO[g][1])
    if n > 1:
        txt += "\n$K^+$ %.0f-%.0f Hz (max/min %.1f)" % (ks.min(), ks.max(), ks.max() / ks.min())
    ax.annotate(txt, (x, y), xytext=INFO[g][2], textcoords="offset points", ha=INFO[g][3], va=INFO[g][4],
                fontsize=8.5, bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="0.75", lw=0.7))
sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
cb = fig.colorbar(sm, ax=ax, pad=0.02, ticks=[5, 10, 30, 100, 300])
cb.ax.set_yticklabels(["5", "10", "30", "100", "300"]); cb.set_label("satellite $K^+$ (Hz per phonon)")
ax.set(xlim=(-3.2, 2.2), ylim=(-5.0, 3.8), xlabel="g1 = ch01 (V)", ylabel="g2 = ch02 (V)",
       title="Satellite $K^+$ in gate space: mode at 200 mK assumed (cryostat 34-157 mK), one thermal calibration per gate group")
ax.title.set_fontsize(10.5)
ax.grid(True, color="0.92", lw=0.6)
fig.text(0.01, 0.01, "* calibration reference of its group (A: #1, C: #9).  Ladders at identical gates are drawn around their gate point "
         "(black dot).  K+ in Hz.", fontsize=8, color="0.35")
fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(os.path.join(W, "gate_map.png"), dpi=150)
print("wrote", os.path.join(W, "gate_map.png"))
