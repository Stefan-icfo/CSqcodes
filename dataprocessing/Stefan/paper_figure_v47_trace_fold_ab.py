import os
import numpy as np
from scipy.ndimage import median_filter, binary_dilation
import matplotlib.pyplot as plt
import qcodes as qc
from dataprocessing.extract_fkts import *
from utils.CS_utils import *
from database import *

# Combined two-panel publication figure:
#  (a) v47 full broadband trace, true freq, log-x (paper_noisefloor_fulltrace_linear.py)
#  (b) v47/v49 lowest-frequency tile, +f/-f sidebands folded (paper_noisefloor_bareamp_ref.py)

RBW  = 1.676
GAIN = 200 * 5.65   # amplification chain
Z    = 7.5e3        # Ohm, V -> I conversion
GLITCH_HW = 1
FMIN = 1.0

def get_spec(run_id):
    f, s = extract_1d(run_id, data_1d_name="V_fft_avg_avg",
                      setpoint_name="freq_param", plot=False, return_exp_name=False)
    return np.asarray(f, float), np.asarray(s, float)

def rolling_mean(y, win):
    if win % 2 == 0:
        win += 1
    pad = win // 2
    return np.convolve(np.pad(y, pad, mode="edge"), np.ones(win) / win, mode="valid")

# ---------------- panel (a): v47 full broadband trace ----------------
F_MIX_A = 2.5e6
WIN_A = 1001
V47_DB  = r'D:\databases CD12_B5_F4\CD12_B5_F4v47_08_12_25.db'
V47_REF = 72
V47_RUNS = [78, 80, 82, 84, 86, 88, 90, 93, 95, 97, 99, 101, 103, 105, 107, 109, 111,
            114, 116, 118, 9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 30, 32, 34, 36, 38,
            40, 42, 44, 46, 48, 51, 53, 55, 57, 59, 61, 63, 65, 67, 69, 72,
            138, 894, 904, 923, 983]   # + isolated tiles beyond the 100 MHz survey

def build_dome_ref(db, run_id, win):
    qc.config["core"]["db_location"] = db
    f, s = get_spec(run_id)
    clean = s.copy()
    i0 = np.argmax(clean)
    clean[max(0, i0 - GLITCH_HW):i0 + GLITCH_HW + 1] = np.nan
    bad = np.isnan(clean)
    clean[bad] = np.interp(f[bad], f[~bad], clean[~bad])
    ref = rolling_mean(clean, win)
    return ref / ref.max()

def panel_a_data():
    ref_norm = build_dome_ref(V47_DB, V47_REF, WIN_A)
    qc.config["core"]["db_location"] = V47_DB
    traces, fmax = [], 0.0
    for run_id in V47_RUNS:
        f, s = get_spec(run_id)
        i0 = np.argmax(s)                          # this tile's own drive-tone bin
        keep = np.ones(s.size, bool)
        keep[max(0, i0 - GLITCH_HW):i0 + GLITCH_HW + 1] = False
        R = ref_norm if s.size == ref_norm.size else np.interp(
            np.linspace(0, 1, s.size), np.linspace(0, 1, ref_norm.size), ref_norm)
        ft = f - F_MIX_A
        m = (ft >= FMIN) & keep
        asd = (s[m] / R[m]) / np.sqrt(RBW) / (GAIN * Z) * 1e15   # fA/sqrt(Hz)
        traces.append((ft[m] / 1e6, asd))
        fmax = max(fmax, ft[m].max())
    return traces, fmax

# ---------------- panel (b): folded sidebands (bare-amp reference) ----------------
CALIB_DB  = r'D:\other databases\calibrations_0726.dB'
CALIB_RUN = 10
PEAK_MEDWIN = 101
PEAK_THRESH = 2.5
PEAK_PAD    = 15
SMOOTH_HZ   = 4000

TARGETS = [
    dict(label="v47 (8 Dec)", color="#1baf7a", db=V47_DB, run=78, f_mix=2.5e6),
    dict(label="v49 (26 Dec)", color="#2a78d6",
         db=r'D:\databases CD12_B5_F4\CD12_B5_F4v49_15_12_25.db', run=152, f_mix=2.5e6),
]

def build_bareamp_ref():
    qc.config["core"]["db_location"] = CALIB_DB
    fcal, vcal = get_spec(CALIB_RUN)
    local_bg = median_filter(vcal, size=PEAK_MEDWIN, mode="nearest")
    is_peak = vcal > PEAK_THRESH * local_bg
    is_peak = binary_dilation(is_peak, iterations=PEAK_PAD)
    clean = vcal.copy()
    clean[is_peak] = np.nan
    bad = np.isnan(clean)
    clean[bad] = np.interp(fcal[bad], fcal[~bad], clean[~bad])
    bin_hz = np.median(np.diff(fcal))
    win = max(3, int(round(SMOOTH_HZ / bin_hz)))
    if win % 2 == 0:
        win += 1
    ref_smooth = median_filter(clean, size=win, mode="nearest")
    return ref_smooth / ref_smooth.max()

def fold_spectrum(ft, asd):
    eps = 0.5 * np.median(np.diff(np.sort(ft)))   # excludes the centre/DC bin (no mirror partner)
    mp, mn = ft > eps, ft < -eps
    fp, ap = ft[mp], asd[mp]
    fn, an = -ft[mn], asd[mn]
    op, on_ = np.argsort(fp), np.argsort(fn)
    fp, ap = fp[op], ap[op]
    fn, an = fn[on_], an[on_]
    an_i = np.interp(fp, fn, an)
    return fp, np.sqrt((ap**2 + an_i**2) / 2)

def panel_b_data():
    ref_norm = build_bareamp_ref()
    out = []
    for t in TARGETS:
        qc.config["core"]["db_location"] = t["db"]
        f, s = get_spec(t["run"])
        R = ref_norm if s.size == ref_norm.size else np.interp(
            np.linspace(0, 1, s.size), np.linspace(0, 1, ref_norm.size), ref_norm)
        ft = f - t["f_mix"]
        asd = (s / R) / np.sqrt(RBW) / (GAIN * Z) * 1e15   # fA/sqrt(Hz)
        ffold, afold = fold_spectrum(ft, asd)
        out.append((ffold, afold, t["label"], t["color"]))
    return out

# ---------------- assemble the combined figure ----------------
plt.rcParams.update({
    "font.size": 11, "axes.linewidth": 0.6, "legend.frameon": False,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True,
})

traces_a, fmax_a = panel_a_data()
data_b = panel_b_data()

fig, (axa, axb) = plt.subplots(1, 2, figsize=(7.0, 2.8))

for x, y in traces_a:
    axa.plot(x, y, lw=0.3, color="#1baf7a", alpha=0.8)
axa.set_xscale("log"); axa.set_yscale("log")
axa.set_xlim(0.5, fmax_a / 1e6 * 1.05)
axa.set_xlabel("frequency (MHz)")
axa.set_ylabel(r"$\sqrt{S_I}$ (fA/$\sqrt{\mathrm{Hz}}$)")
axa.grid(True, which="major", color="#e1e0d9", lw=0.4)
axa.set_axisbelow(True)

for ffold, afold, label, color in data_b:
    axb.plot(ffold / 1e3, afold, lw=0.4, color=color, alpha=0.85, label=label)
axb.set_yscale("log")
axb.set_xlabel("frequency (kHz)")
axb.set_ylabel(r"$\sqrt{S_I}$ folded (fA/$\sqrt{\mathrm{Hz}}$)")
axb.grid(True, which="major", color="#e1e0d9", lw=0.4)
axb.set_axisbelow(True)
axb.legend(fontsize=10, loc="upper right", handletextpad=0.4)

for ax, letter in [(axa, "a"), (axb, "b")]:
    ax.text(-0.20, 1.04, letter, transform=ax.transAxes, fontsize=14, fontweight="bold",
            va="bottom", ha="right")

plt.tight_layout(pad=0.4, w_pad=2.2)
FIGDIR = os.path.join(os.path.dirname(__file__), "figs")
os.makedirs(FIGDIR, exist_ok=True)
BASE = os.path.join(FIGDIR, os.path.basename(__file__).replace(".py", ""))
plt.savefig(BASE + ".png", dpi=300, bbox_inches="tight")
plt.savefig(BASE + ".pdf", bbox_inches="tight")
plt.show()
