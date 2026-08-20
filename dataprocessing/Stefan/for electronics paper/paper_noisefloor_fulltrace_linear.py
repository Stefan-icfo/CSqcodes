import os
import numpy as np
import matplotlib.pyplot as plt
import qcodes as qc
from dataprocessing.extract_fkts import *
from utils.CS_utils import *
from database import *

# full (non-reduced) traces of every survey run, placed at true frequency, LINEAR x-axis,
# one figure per dataset. Companion to the log-scale median-point survey in
# paper_noisefloor_v47_v49.py (which compresses each run to 1 point for the >100 MHz tiles).
# NOTE: only v49's sweep reaches 700 MHz; v47's coherent survey tops out at true 100 MHz
# (run 72) -- the few isolated tiles beyond that (~117.5, ~135 MHz) are not part of the
# sweep and are left out here.

F_MIX, RBW, WIN, GLITCH_HW = 2.5e6, 1.676, 1001, 1
FMIN = 1.0
GAIN = 200 * 5.65   # amplification chain
Z    = 7.5e3        # Ohm, V -> I conversion

V47 = dict(label="v47 (8 Dec)", color="#1baf7a",
           db=r'D:\databases CD12_B5_F4\CD12_B5_F4v47_08_12_25.db', ref=72,
           runs=[78, 80, 82, 84, 86, 88, 90, 93, 95, 97, 99, 101, 103, 105, 107, 109, 111,
                 114, 116, 118, 9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 30, 32, 34, 36, 38,
                 40, 42, 44, 46, 48, 51, 53, 55, 57, 59, 61, 63, 65, 67, 69, 72,
                 138, 894, 904, 923, 983])  # isolated tiles beyond the 100 MHz survey (~117.5, ~135 MHz);
                                            # NOT a continuation of the sweep -- v47 has nothing near 700 MHz
V49 = dict(label="v49 (26 Dec)", color="#2a78d6",
           db=r'D:\databases CD12_B5_F4\CD12_B5_F4v49_15_12_25.db', ref=188,
           runs=[152, 155, 158, 161, 164, 167, 170, 173, 176, 179, 182, 185, 188, 191, 194])

def get_spec(run_id):
    f, s = extract_1d(run_id, data_1d_name="V_fft_avg_avg",
                      setpoint_name="freq_param", plot=False, return_exp_name=False)
    return np.asarray(f, float), np.asarray(s, float)

def rolling_mean(y, win):
    pad = win // 2
    return np.convolve(np.pad(y, pad, mode="edge"), np.ones(win) / win, mode="valid")

def build_ref_norm(run_id):
    f, s = get_spec(run_id)
    clean = s.copy()
    i0 = np.argmax(clean)
    clean[max(0, i0 - GLITCH_HW):i0 + GLITCH_HW + 1] = np.nan
    bad = np.isnan(clean)
    clean[bad] = np.interp(f[bad], f[~bad], clean[~bad])
    ref = rolling_mean(clean, WIN)
    return ref / ref.max()

plt.rcParams.update({
    "font.size": 8, "axes.linewidth": 0.6, "legend.frameon": False,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True,
})
FIGDIR = os.path.join(os.path.dirname(__file__), "figs")
os.makedirs(FIGDIR, exist_ok=True)
BASE = os.path.join(FIGDIR, os.path.basename(__file__).replace(".py", ""))

for ds in (V47, V49):
    qc.config["core"]["db_location"] = ds["db"]
    ref_norm = build_ref_norm(ds["ref"])
    fig, ax = plt.subplots(figsize=(3.4, 2.6))
    fmax = 0.0
    for run_id in ds["runs"]:
        f, s = get_spec(run_id)
        i0 = np.argmax(s)                          # this tile's own drive-tone bin
        keep = np.ones(s.size, bool)
        keep[max(0, i0 - GLITCH_HW):i0 + GLITCH_HW + 1] = False
        R = ref_norm if s.size == ref_norm.size else np.interp(
            np.linspace(0, 1, s.size), np.linspace(0, 1, ref_norm.size), ref_norm)
        ft = f - F_MIX
        m = (ft >= FMIN) & keep
        asd = (s[m] / R[m]) / np.sqrt(RBW) / (GAIN * Z) * 1e15   # fA/sqrt(Hz)
        ax.plot(ft[m] / 1e6, asd, lw=0.3, color=ds["color"], alpha=0.8)
        fmax = max(fmax, ft[m].max())
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(0.5, fmax / 1e6 * 1.05)
    ax.set_xlabel("frequency (MHz)")
    ax.set_ylabel(r"$\sqrt{S_I}$ (fA/$\sqrt{\mathrm{Hz}}$)")
    ax.grid(True, which="major", color="#e1e0d9", lw=0.4)
    ax.set_axisbelow(True)
    ax.set_title(f"{ds['label']}: full traces, true freq, linear axis "
                 f"(max {fmax/1e6:.1f} MHz)", fontsize=7)
    plt.tight_layout(pad=0.3)
    tag = ds["label"].split()[0]
    plt.savefig(BASE + f"_{tag}.png", dpi=300, bbox_inches="tight")
    plt.savefig(BASE + f"_{tag}.pdf", bbox_inches="tight")
    print(f"{ds['label']}: {len(ds['runs'])} runs, max true freq {fmax/1e6:.3f} MHz")
plt.show()
