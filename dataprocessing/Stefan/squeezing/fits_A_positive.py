"""Group A driven traces with a large positive Kerr shift (the K > 0 points of compare_A's driven panel): data and
Kerr (Duffing) fit, same format as errors_A."""
import os, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import errors_A as E
from compare_soft import CONF, COL

z = E.ladder("A")
V = CONF["A"]["ex_drv"]
fig, ax = plt.subplots(2, 2, figsize=(11, 8.6))
for a, v, l, col in zip(ax.ravel(), V, "abcd", COL):
    E.trace(a, z, v, "A", col, l + ", ")
    a.text(0.97, 0.96, l, transform=a.transAxes, ha="right", va="top", fontsize=14, weight="bold", color=col)
for a in ax[:, 0]:
    a.set_ylabel("|V_r| (uV)")
fig.suptitle("Group A (v7 15-44, 0.1 mV, 34 mK): the driven traces with K > 0,\nsorted by position on the sensor peak",
             fontsize=11)
fig.tight_layout()
fig.savefig(os.path.join(E.HERE, "figs", "fits_A_positive.png"), dpi=130)
print("wrote figs/fits_A_positive.png")
