import os
import numpy as np
from scipy.ndimage import median_filter, binary_dilation
import matplotlib.pyplot as plt
import qcodes as qc
from dataprocessing.extract_fkts import *
from utils.CS_utils import *
from database import *

# Compensate the LOWEST-frequency (baseband) tile of v47 and v49 using a directly
# measured "bare amplifier" filter shape (calibrations_0726.dB, run 10) instead of the
# previous RLC-resonance-shaped white-noise reference (which was measured near the LC
# tank's resonance, ~100-200 MHz -- physically the wrong reference for a baseband tile).
# Run 10's own window is centered at true 0 Hz (output freq 1.25 MHz), same width as
# every other tile (~109.9 kHz) -- it is the correct calibration for this frequency range.
# It is close to flat but has a few sharp narrowband spikes that get median-filtered out.

CALIB_DB  = r'D:\other databases\calibrations_0726.dB'
CALIB_RUN = 10
PEAK_MEDWIN = 101   # bins, local-median baseline window for peak detection
PEAK_THRESH = 2.5   # flag bins > this x the local median as spikes
PEAK_PAD    = 15    # bins, widen each flagged spike to swallow its skirt
SMOOTH_HZ   = 4000  # Hz, final rolling-mean smoothing width

RBW = 1.676
GAIN = 200 * 5.65   # amplification chain
Z    = 7.5e3        # Ohm, V -> I conversion

TARGETS = [
    dict(label="v47 (8 Dec)", color="#1baf7a",
         db=r'D:\databases CD12_B5_F4\CD12_B5_F4v47_08_12_25.db', run=78, f_mix=2.5e6),
    dict(label="v49 (26 Dec)", color="#2a78d6",
         db=r'D:\databases CD12_B5_F4\CD12_B5_F4v49_15_12_25.db', run=152, f_mix=2.5e6),
]

def get_spec(run_id):
    f, s = extract_1d(run_id, data_1d_name="V_fft_avg_avg",
                      setpoint_name="freq_param", plot=False, return_exp_name=False)
    return np.asarray(f, float), np.asarray(s, float)

def rolling_mean(y, win):
    if win % 2 == 0:
        win += 1
    pad = win // 2
    return np.convolve(np.pad(y, pad, mode="edge"), np.ones(win) / win, mode="valid")

# ---- build the bare-amplifier reference: remove sharp spikes, keep the mild real roll-off ----
qc.config["core"]["db_location"] = CALIB_DB
fcal, vcal = get_spec(CALIB_RUN)
local_bg = median_filter(vcal, size=PEAK_MEDWIN, mode="nearest")
is_peak = vcal > PEAK_THRESH * local_bg
print(f"calibration run {CALIB_RUN}: {is_peak.sum()} of {vcal.size} bins flagged as spikes "
      f"(> {PEAK_THRESH}x local median)")
is_peak = binary_dilation(is_peak, iterations=PEAK_PAD)   # swallow spike skirts
print(f"  -> {is_peak.sum()} bins after +-{PEAK_PAD}-bin padding")
clean = vcal.copy()
clean[is_peak] = np.nan
bad = np.isnan(clean)
clean[bad] = np.interp(fcal[bad], fcal[~bad], clean[~bad])
bin_hz = np.median(np.diff(fcal))
win = max(3, int(round(SMOOTH_HZ / bin_hz)))
if win % 2 == 0:
    win += 1
ref_smooth = median_filter(clean, size=win, mode="nearest")   # median: robust to any leftover spike residue
ref_norm = ref_smooth / ref_smooth.max()
print(f"bin spacing {bin_hz:.2f} Hz -> smoothing window {win} bins ({win*bin_hz/1e3:.2f} kHz)")

plt.rcParams.update({
    "font.size": 8, "axes.linewidth": 0.6, "legend.frameon": False,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True,
})
FIGDIR = os.path.join(os.path.dirname(__file__), "figs")
os.makedirs(FIGDIR, exist_ok=True)
BASE = os.path.join(FIGDIR, os.path.basename(__file__).replace(".py", ""))

# fig 1: calibration filter, raw vs spike-removed/smoothed
fig, ax = plt.subplots(figsize=(3.4, 2.6))
ax.plot((fcal - 1.25e6) / 1e3, vcal, lw=0.3, color="#898781", alpha=0.6, label="run 10 raw")
ax.plot((fcal - 1.25e6) / 1e3, ref_smooth, lw=1.0, color="#e34948", label="spikes removed + smoothed")
ax.set_yscale("log")
ax.set_xlabel("offset from window centre (kHz)"); ax.set_ylabel("V (arb.)")
ax.legend(fontsize=6, loc="lower center", handletextpad=0.4)
ax.set_title("bare-amplifier calibration filter (no RLC)", fontsize=7)
plt.tight_layout(pad=0.3)
plt.savefig(BASE + "_calibshape.png", dpi=300, bbox_inches="tight")
plt.savefig(BASE + "_calibshape.pdf", bbox_inches="tight")

# fig 2: v47 and v49 lowest-frequency tiles, compensated with the bare-amp reference
fig, ax = plt.subplots(figsize=(3.4, 2.6))
for t in TARGETS:
    qc.config["core"]["db_location"] = t["db"]
    f, s = get_spec(t["run"])
    R = ref_norm if s.size == ref_norm.size else np.interp(
        np.linspace(0, 1, s.size), np.linspace(0, 1, ref_norm.size), ref_norm)
    ft = f - t["f_mix"]
    asd = (s / R) / np.sqrt(RBW) / (GAIN * Z) * 1e15   # fA/sqrt(Hz)
    ax.plot(ft / 1e3, asd, lw=0.4, color=t["color"], alpha=0.85, label=t["label"])
ax.set_yscale("log")
ax.set_xlabel("frequency (kHz)")
ax.set_ylabel(r"$\sqrt{S_I}$ (fA/$\sqrt{\mathrm{Hz}}$)")
ax.grid(True, which="major", color="#e1e0d9", lw=0.4)
ax.set_axisbelow(True)
ax.set_title("lowest-frequency tile, compensated with bare-amp filter", fontsize=7)
ax.legend(fontsize=7, loc="upper right", handletextpad=0.4)
plt.tight_layout(pad=0.3)
plt.savefig(BASE + ".png", dpi=300, bbox_inches="tight")
plt.savefig(BASE + ".pdf", bbox_inches="tight")

# fig 3: fold +f and -f sidebands onto each other (both resolve the same true PSD at low
# frequency). Combine in POWER, not amplitude: asd_fold = sqrt((asd(+f)^2 + asd(-f)^2)/2).
# (A direct sum of amplitudes /(2*sqrt2) would silently assume the two sidebands are
# independent ADDITIVE contributions rather than two estimates of the SAME quantity --
# for equal sidebands that formula returns A/sqrt2 instead of the correct A.)
def fold_spectrum(ft, asd):
    eps = 0.5 * np.median(np.diff(np.sort(ft)))   # excludes the centre/DC bin (fp resid ~ 0, no mirror partner)
    mp, mn = ft > eps, ft < -eps
    fp, ap = ft[mp], asd[mp]
    fn, an = -ft[mn], asd[mn]
    op, on_ = np.argsort(fp), np.argsort(fn)
    fp, ap = fp[op], ap[op]
    fn, an = fn[on_], an[on_]
    an_i = np.interp(fp, fn, an)
    return fp, np.sqrt((ap**2 + an_i**2) / 2)

fig, ax = plt.subplots(figsize=(3.4, 2.6))
for t in TARGETS:
    qc.config["core"]["db_location"] = t["db"]
    f, s = get_spec(t["run"])
    R = ref_norm if s.size == ref_norm.size else np.interp(
        np.linspace(0, 1, s.size), np.linspace(0, 1, ref_norm.size), ref_norm)
    ft = f - t["f_mix"]
    asd = (s / R) / np.sqrt(RBW) / (GAIN * Z) * 1e15   # fA/sqrt(Hz)
    ffold, afold = fold_spectrum(ft, asd)
    ax.plot(ffold / 1e3, afold, lw=0.4, color=t["color"], alpha=0.85, label=t["label"])
ax.set_yscale("log")
ax.set_xlabel("frequency (kHz)")
ax.set_ylabel(r"$\sqrt{S_I}$ folded (fA/$\sqrt{\mathrm{Hz}}$)")
ax.grid(True, which="major", color="#e1e0d9", lw=0.4)
ax.set_axisbelow(True)
ax.set_title("+f/-f sidebands folded (power-averaged)", fontsize=7)
ax.legend(fontsize=7, loc="upper right", handletextpad=0.4)
plt.tight_layout(pad=0.3)
plt.savefig(BASE + "_folded.png", dpi=300, bbox_inches="tight")
plt.savefig(BASE + "_folded.pdf", bbox_inches="tight")
plt.show()
