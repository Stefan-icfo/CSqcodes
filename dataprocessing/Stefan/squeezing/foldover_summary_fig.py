# -*- coding: utf-8 -*-
"""Summary figure: K per dataset from the foldover route, against the satellite route of
kerr_memo.pdf before and after dividing by that dataset's FFT bin-averaging factor avg_num."""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from kerr_fit import FIGS

HERE = os.path.dirname(os.path.abspath(__file__))
res = [r for r in json.load(open(os.path.join(HERE, "foldover_summary.json"))) if r.get("ok", True)]
soft = []   # the softening blocks are not reliable enough to plot -- see memo section 5

fig, ax = plt.subplots(1, 2, figsize=(13, 5))
x = np.arange(len(res))
K = [r["K"] for r in res]
E = [r["K_err"] for r in res]
ax[0].errorbar(x, K, yerr=E, fmt="o", ms=6, capsize=3, label="foldover backbone")
for i, r in enumerate(res):
    if r["memo"]:
        ax[0].plot(i, r["memo"][1], "k^", ms=7)
        ax[0].plot(i, r["memo"][1] / r["avg_num"], "mv", ms=7)
ax[0].plot([], [], "k^", label="kerr_memo Route B (as published)")
ax[0].plot([], [], "mv", label="kerr_memo Route B / avg_num")
for i, s in enumerate(soft):
    ax[0].errorbar(len(res) + i, s["K"], yerr=s["K_err"], fmt="s", ms=6, color="g", capsize=3)
ax[0].plot([], [], "gs", label="softening route")
ax[0].set_yscale("log")
ax[0].set_xticks(list(x) + [len(res) + i for i in range(len(soft))])
ax[0].set_xticklabels([r["label"] for r in res] + [s["label"] for s in soft], rotation=40, ha="right", fontsize=7)
ax[0].set_ylabel("K (Hz per phonon)")
ax[0].legend(fontsize=8)
ax[0].grid(alpha=.3)
ax[0].set_title("Kerr coefficient per dataset")

m = [r for r in res if r["memo"]]
ax[1].plot([r["avg_num"] for r in m], [r["memo"][1] / r["K"] for r in m], "o", ms=9)
lim = [0, max([r["avg_num"] for r in m] + [1]) * 1.3]
ax[1].plot(lim, lim, "k--", lw=1, label="ratio = avg_num")
for r in m:
    ax[1].annotate(r["label"], (r["avg_num"], r["memo"][1] / r["K"]), fontsize=8,
                   xytext=(6, -3), textcoords="offset points")
ax[1].set_xlim(lim)
ax[1].set_ylim(lim)
ax[1].set_xlabel("FFT bin-averaging factor avg_num of the acquisition")
ax[1].set_ylabel("K(satellite route) / K(foldover)")
ax[1].legend(fontsize=9)
ax[1].grid(alpha=.3)
ax[1].set_title("coherent-tone dilution")
plt.tight_layout()
plt.savefig(os.path.join(FIGS, "foldover_summary.png"), dpi=130)
print("wrote", os.path.join(FIGS, "foldover_summary.png"))
