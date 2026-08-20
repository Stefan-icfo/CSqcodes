import os
import numpy as np
from scipy.signal import find_peaks
import matplotlib.pyplot as plt
import qcodes as qc
from dataprocessing.extract_fkts import *
from database import *

# Coulomb-blockade peak series (run 8, CD12_B5_F4.db): peak-spacing periodicity
# -> charging energy (mean addition energy) vs addition-energy fluctuation (level spacing)

DB = r"D:\databases CD12_B5_F4\CD12_B5_F4.db"
RUN = 8
ALPHA = 0.25          # gate lever arm
PEAK_HEIGHT = 300e-9  # S
PEAK_DIST = 200       # samples

qc.config["core"]["db_location"] = DB
Vg, G = extract_1d(RUN, data_1d_name="G", setpoint_name="QDAC_ch06_dc_constant_V", plot=False)

idx, _ = find_peaks(G, height=PEAK_HEIGHT, distance=PEAK_DIST)
Vpeak = Vg[idx]
dV_mV = np.diff(Vpeak) * 1e3     # mV, peak-to-peak gate spacing = addition "energy" in gate-voltage units
Eadd = ALPHA * dV_mV             # meV, addition energy per peak-to-peak spacing
Vc_mV = dV_mV.mean()             # mV, gate-voltage spacing <-> charging energy
Ec = Eadd.mean()
dev = Eadd - Ec                  # level-spacing fluctuation around the charging energy

print(f"peaks found: {len(Vpeak)} at Vg = {np.round(Vpeak, 4)}")
print(f"gate-voltage spacings dV (mV): {np.round(dV_mV, 2)}")
print(f"charging energy in gate voltage: Vc = mean(dV) = {Vc_mV:.2f} mV, std = {dV_mV.std():.2f} mV")
print(f"addition energies (meV): {np.round(Eadd, 2)}")
print(f"charging energy Ec = mean(Eadd) = {Ec:.2f} meV, std = {Eadd.std():.2f} meV")
print(f"deviation from Ec per spacing (meV): {np.round(dev, 2)}")

FONT_SIZE = 14
plt.rcParams.update({"font.size": FONT_SIZE})

def style_axis(ax):
    for side in ("top", "right", "left", "bottom"):
        ax.spines[side].set_visible(True)
        ax.spines[side].set_linewidth(1.2)
    ax.tick_params(axis="both", which="major", direction="out", width=1.2, length=5, top=True, right=True)
    ax.tick_params(axis="both", which="minor", direction="out", width=1.0, length=3, top=True, right=True)

Gmax = G[idx].max() * 1e6
Y_E, Y_V = Gmax * 1.20, Gmax * 1.08   # fixed row heights: energies row, gate-voltage row
fig, ax = plt.subplots(figsize=(15.0, 5.0))
ax.plot(Vg, np.asarray(G) * 1e6, lw=0.7, color="black")
ax.plot(Vpeak, G[idx] * 1e6, "v", color="#d6482a", ms=5)
ax.text(Vg.min() + 0.01, Y_E, "$E_\\mathrm{add}$ =", ha="left", va="center", fontsize=FONT_SIZE)
ax.text(Vg.min() + 0.01, Y_V, "$\\Delta V_\\mathrm{GCS}$ =", ha="left", va="center", fontsize=FONT_SIZE)
for v0, v1, e, dv in zip(Vpeak[:-1], Vpeak[1:], Eadd, dV_mV):
    xm = (v0 + v1) / 2
    ax.text(xm, Y_E, f"{e:.1f} meV", ha="center", va="center", fontsize=FONT_SIZE)
    ax.text(xm, Y_V, f"{dv:.0f} mV", ha="center", va="center", fontsize=FONT_SIZE)
ax.set_ylim(top=Gmax * 1.45)
ax.set_xlabel("$V_\\mathrm{GCS}$ (V)")
ax.set_ylabel("G ($\\mu$S)")
ax.set_title(f"$E_C$ = {Ec:.1f} $\\pm$ {Eadd.std():.1f} meV  ($\\alpha$ = {ALPHA})   |   "
             f"$\\Delta V_\\mathrm{{GCS}}$ = {Vc_mV:.0f} $\\pm$ {dV_mV.std():.0f} mV", fontsize=FONT_SIZE)
style_axis(ax)
plt.tight_layout(pad=0.4)

FIGDIR = os.path.join(os.path.dirname(__file__), "figs")
os.makedirs(FIGDIR, exist_ok=True)
BASE = os.path.join(FIGDIR, os.path.basename(__file__).replace(".py", ""))
fig.savefig(BASE + ".png", dpi=600, bbox_inches="tight")
fig.savefig(BASE + ".pdf", bbox_inches="tight")
fig.savefig(BASE + ".svg", bbox_inches="tight")

plt.show()
