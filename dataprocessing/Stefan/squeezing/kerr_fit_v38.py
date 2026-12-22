# -*- coding: utf-8 -*-
"""kerr_fit_v38 (21 Dec 2026; memo memos/kerr_calibration_v38): kerr_fit.py with the thermal calibration on the SUMMED undriven area
(thermal_sum = sideband_dk/sb_mf.py's A0, +-90 kHz; #10 +-44.9 kHz, its sweep ends at +-54.9 kHz) instead of the fitted Area_th, the
mode temperature as kerr_fit's default (max(cryostat, 60 mK): 60 mK for group A), the group-A 3418 uV row dropped (user rule), the
gate-group calibration from kerr_v38/cal_groups.json (absent: own references) and the DK fit drawn as in "dkover". Reads and writes
kerr_v38/ only; kerr_fit.py and kerr_v34..v37 are untouched.  usage: python -B kerr_fit_v38.py [dataset numbers]

Kerr/Duffing extraction from driven satellite spectra (see kerr_fit_spec_driven_and_thermal.md).
Stage 0: fit each dataset's own thermal spectrum (Kerr-broadened lineshape, adapted from
dataprocessing/Julie/mech_motion_figures.py) -> omega0, bare Gamma, K_th.
Stage 1: locate the drive tone, ridge-track a simultaneous tone+2-satellite fit from high to low drive.
Stage 2: Route B (calibration-free-in-shape K via thermal equipartition), Route A (cubic cross-check),
consistency battery (R vs R_pred, Gamma_sat flatness, satellite-area flatness).
All frequency-like quantities are kept in LINEAR Hz/kHz (never angular) - K/2pi, n_d etc. then fall
out directly in the units the spec reports, using h (not hbar) wherever hbar*omega would appear.
"""
import os, re, sys, datetime, hashlib, pickle, csv, json
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from scipy.signal import find_peaks
from scipy import constants as const
import qcodes as qc

kB, h = const.k, const.h

ROOT = r"D:\databases CD12_B5_F4"
HERE = os.path.dirname(os.path.abspath(__file__))
FIGS, CACHE = os.path.join(HERE, "figs"), os.path.join(HERE, ".cache")
ROWS = os.path.join(HERE, "rowdata")
TEMP_LOG = os.path.join(HERE, "..", "..", "..", "minmaxtemp_triton2_CD12_B5_F4.txt")

_db = lambda n: os.path.join(ROOT, "CD12_B5_F4%s.db" % n)
V2, V4, V5, V8, V11 = map(_db, ("v2", "v4_compacted", "v5", "v8", "v11"))

# Probe settings of group A (memo v33), with T_mode >= 60 mK (memos v32, v33: 50 mK):
#   MIRROR: taken with the probe tone above the mode, so the recorded spectrum is mirrored about fF
#   OWN:    thermal reference (line shape and area) = mean of the ladder's own rows up to OWN_MAX uV, tone bins
#           interpolated, in place of a reference run taken at another probe setting (above ~30 uV the drive
#           adds a pedestal next to the tone)
# "v32" (argument, or env KERR_V32=1 for the scripts importing this): none of these, cryostat temperature, as up to
# memo v32.  Everything is then read and written under kerr_v32/ (HERE); caches and therm_avg.npz stay in SQ.
V32 = os.environ.get("KERR_V32") == "1" or "v32" in sys.argv
SQ = HERE
MIRROR, OWN, OWN_MAX, TH_BIN = {"3 v4 29"}, {"4 v4 152", "5 v5 4"}, 30, 8
if V32:
    HERE = os.path.join(SQ, "kerr_v32"); FIGS, ROWS, MIRROR, OWN = HERE, os.path.join(HERE, "rowdata"), set(), set()
# "t200" (argument, or env KERR_T200=1): memo v34's working assumption, T_mode = 200 mK in every dataset and one
# calibration per gate group (kerr_v34/cal_groups.json from kerr_v34/cal_groups.py: K x s, n_d / s).  Reads and
# writes under kerr_v34/.
T200 = not V32 and (os.environ.get("KERR_T200") == "1" or "t200" in sys.argv)
if T200:
    HERE = os.path.join(SQ, "kerr_v34"); FIGS, ROWS = HERE, os.path.join(HERE, "rowdata")
# "dk" (argument, or env KERR_DK=1): undriven line with the full Dykman-Krivoglaz shape (valid at any R; formula memo of
# 26 Nov 2026, Eqs. 1.5/1.7, as dk_compare.py) instead of the quasistatic superposition [G Eq. 4].  With t200: kerr_v36/.
DK = os.environ.get("KERR_DK") == "1" or "dk" in sys.argv
_DKFLAG = [DK]                                   # what the thermal line shape currently uses (run_all toggles it)
if DK and T200:
    HERE = os.path.join(SQ, "kerr_v36"); FIGS, ROWS = HERE, os.path.join(HERE, "rowdata")
# "dkover" (with t200, not dk): v34 unchanged, plus the DK fit (same Gamma setting, eta <= 40) drawn on the thermal panel.
# Reads and writes kerr_v37/ (cal_groups.json, higher_params.json copied from kerr_v34/).
DKOVER = T200 and not DK and "dkover" in sys.argv
if DKOVER:
    HERE = os.path.join(SQ, "kerr_v37"); FIGS, ROWS = HERE, os.path.join(HERE, "rowdata")
# env FE_FILTER (finite_exc/fe_data.FILT; memos/readout_filter/readout_filter_v2): readout-filter reanalysis of #1 only.  cached() removes each
# spectrum's far level (90-110 kHz from the tone) and divides by the readout shape h (finite_exc/out_filter/<FILT>/h_<FILT>.npz); thermal-fit
# cache keys of #1 are tagged; run as main, run_all writes to <HERE>/out_filter/<FILT>/ (cal_groups.json, higher_params.json still from HERE).
FILT, FLAB = os.environ.get("FE_FILTER", ""), "1 v2 951"
assert not (V32 or T200 or DK or FILT), "kerr_fit_v38 runs alone (no v32, t200, dk or FE_FILTER)"
HERE = os.path.join(SQ, "kerr_v38"); FIGS, ROWS, DKOVER = HERE, os.path.join(HERE, "rowdata"), True


HCAP = 40.0                                       # kHz: h held at its +-HCAP value beyond (1/h <= 2.9); thermal fit of #1 within +-HCAP
_w = re.search(r"w(\d+(?:\.\d+)?)$", FILT)         # FE_FILTER=emp<w>, e.g. empw15: thermal fits of #1 within +-w kHz, quasistatic eta unbounded
THWIN = min(float(_w.group(1)), HCAP) if _w else HCAP   # never beyond +-HCAP, where h is held constant
def _hz():
    return np.load(os.path.join(SQ, "finite_exc", "out_filter", FILT, "h_%s.npz" % FILT))

def _filt(x_MHz, S):
    """rows S (P - N on x_MHz) minus their far level at 90-110 kHz from the tone, divided by the readout shape h (capped beyond +-HCAP)"""
    z = _hz(); fF = float(z["fF_Hz"]); f = x_MHz * 1e6; d = np.abs(f - fF) / 1e3
    far = (d > 90) & (d < 110); return (S - np.median(S[:, far], 1)[:, None]) / np.interp(np.clip(f, fF - HCAP * 1e3, fF + HCAP * 1e3), z["fs_Hz"], z["h"])

# (label, db, bg, drive ids, thermal run, gate group)
# opts: {"method": "legacy"|"detect", ...}.  legacy = the original tracker; detect = detection-gated
# tracker with single-satellite support.  Chosen per dataset -- #10 is already right under legacy and
# must not move, so it stays there.
DATASETS = [
    ("1 v2 951",   V2,  1187, range(951, 1026, 2),  1185, "A",
     {"method": "detect", "gamma_from_satellites": True,
      "drive_min_uV": 250, "drive_max_uV": 6000}),
    # 3 and 4 share thermal run 117 / bg 119, whose Kerr fit was not trusted; retried here with the
    # detection-gated tracker and Gamma taken from their own satellites rather than from that fit
    ("3 v4 29",    V4,   119, range(29, 116, 2),      117, "A",
     {"method": "detect", "gamma_from_satellites": True, "gamma_estimator": "asymptote",
      "drive_min_uV": 398, "drive_max_uV": 7943,                     # 10**2.6 .. 10**3.9
      "excl_kHz": [(-28.5, -27.5), (-15.6, -14.6),                   # fixed spurious lines
                   (14.6, 15.6), (16.8, 17.4), (27.5, 28.5)]}),
    ("4 v4 152",   V4,   119, range(152, 225, 2),     117, "A",
     {"method": "detect", "gamma_from_satellites": True, "gamma_estimator": "asymptote"}),
    ("5 v5 4",     V5,   156, range(4, 65, 2),        154, "A",
     {"method": "detect", "drive_min_uV": 316, "gamma_fix_kHz": 0.450}),   # 10**2.5
    ("6 v5 66",    V5,   156, range(66, 153, 2),      154, "A",
     # shares thermal run 154 / bg 156 with #5, i.e. the same cooldown and mode, so it takes the
     # same Gamma (450 Hz, read off #5's Gamma_sat asymptote).  Measuring it from #6's own satellites
     # is impossible: the thermal-fit Gamma of 3.042 kHz puts the pinning floor at 0.456 kHz, right on
     # top of the true satellite width, so all but one row is flagged as bound-pinned.
     # the old 10**3.5 drive ceiling was there to stop the tracker locking onto the fixed +15 kHz
     # line, which is the strongest thing on the upper side once the ridge passes ~10 kHz.  With that
     # line (and its -15 kHz partner, plus the pair at +-94.9 kHz) excluded, the ridge can be followed
     # to the top of the ladder instead.
     # gsat_max is a multiple of the *thermal-fit* Gamma, which here is the untrusted 3.042 kHz, so
     # the default 2.0 would admit satellites up to 6.1 kHz wide -- six times the real width.  Scale
     # it so the ceiling lands at ~2x the pinned 450 Hz instead; the top rows of the ladder, whose
     # Gsat runs 1.4-3.0 kHz, fail [H, Eq. 11] and are not satellites in the sense being fitted.
     {"method": "detect", "drive_min_uV": 100, "gsat_max": 0.30,
      "excl_kHz": [(-95.4, -94.4), (-15.5, -14.5), (14.5, 15.5), (94.4, 95.4)],
      "gamma_fix_kHz": 0.450}),
    # the arc opens fast here (1.7 -> 24 kHz) and is the strongest candidate in every row, but weak
    # leftovers sit at the previous position, so proximity picking crawls instead of following it
    ("7 v8 1074",  V8,  1158, range(1074, 1155, 2),  1156, "B",
     {"method": "detect", "drive_min_uV": 1000,                          # 10**3.0
      "pick_by": "height",
      "gamma_from_satellites": True, "gamma_estimator": "asymptote"}),
    # drive sits far from the thermal peak here (|dw| ~ 49 kHz), and satellites only appear above
    # log10(drive) ~ 3.8; below that there is nothing to fit
    # the satellites here are genuinely broad (several kHz), so the Gsat < 2*Gamma width cut -- which
    # exists to catch mode-envelope fits at low drive -- rejects real fits.  The drive window already
    # excludes the low-drive region, so the cut is redundant and is opened up.
    ("8 v8 1381",  V8,  1465, range(1381, 1462, 2),  1463, "C",
     # was detect from 10**3.8 with gsat_max 20: it kept one row of a clear arc.  Same tracker as #10.
     {"method": "legacy", "drive_min_uV": 5012, "monotonic_tol": 0.9,       # 10**3.7, above the jump
      "wsat_smooth_mad": 4.0, "wsat_stuck": (3, 0.01), "reseed": (0.55, 1.1),
      "notch_lines": {"thr": 3.0, "frac": 0.5, "keep_kHz": 2.0, "pad": 3}}),   # thermal-fit Gamma kept: high-drive widths unreliable
    ("9 v8 1708",  V8,  1792, range(1708, 1789, 2),  1790, "C",
     # was detect over 10**2 .. 10**3.7 only; the arc continues to the top of the ladder.  Same tracker as #10.
     # Gamma pinned to 2.699 kHz, the asymptote of the low-drive satellite widths (10**2..10**3.7) used before;
     # the high-drive satellite widths are not reliable enough to set it
     {"method": "legacy", "drive_min_uV": 100, "monotonic_tol": 0.9, "gamma_fix_kHz": 2.6992871935536447,
      "plot_drive_min": 2e3, "plot_gsat_drive_max": 2e4,
      "wsat_smooth_mad": 4.0, "wsat_stuck": (3, 0.01), "reseed": (0.55, 1.1),
      "notch_lines": {"thr": 3.0, "frac": 0.5, "keep_kHz": 2.0, "pad": 3}}),   # thermal-fit Gamma kept: high-drive widths unreliable
    ("10 v11 2948",V11, 3032, range(2948, 3029, 2),  3030, "D",
     # was {"method": "legacy", "monotonic_tol": 0.9, "wsat_smooth_mad": 2.0, "wsat_stuck": (3, 0.01)}:
     # it lost the rows whose satellites cross the fixed lines at +-14-15 kHz and the top of the ladder.
     # The fixed lines are now removed from the spectrum and the tracker re-seeds on the strongest peak.
     {"method": "legacy", "drive_min_uV": 500, "monotonic_tol": 0.9, "dw_valid": True,   # 10**2.7
      "wsat_smooth_mad": 4.0, "wsat_stuck": (3, 0.01), "reseed": (0.55, 1.1),
      "notch_lines": {"thr": 3.0, "frac": 0.5, "keep_kHz": 2.0, "pad": 3}}),
]
DATASETS = [d[:6] + (dict(d[6], excl_kHz=[(-b, -a) for a, b in d[6]["excl_kHz"]]),) if d[0] in MIRROR else d
            for d in DATASETS]                    # exclusion bands mirrored with the spectrum


def load_psd(run_id):
    ds = qc.load_by_id(run_id)
    p = ds.get_parameter_data()["avg_avg_psd_nodrive"]
    y = np.asarray(p["avg_avg_psd_nodrive"]).ravel()
    x = np.asarray(p["freq_param"]).ravel() / 1e6
    i = np.argsort(x)
    return x[i], y[i], ds


def extract_drive_amplitude(name):
    for pat in (r"[dD]rive\s*([0-9]+)\s*u[V]?", r"_(\d+)u_(?=1Dcs)", r"_(\d+)u(?:_|$)", r"\b(\d+)u\b"):
        m = re.search(pat, name)
        if m:
            return int(m.group(1))


def load_dataset(db, bg_id, ids, thermal_id):
    qc.config["core"]["db_location"] = db
    x_bg, y_bg, _ = load_psd(bg_id)
    x_th_raw, y_th_raw, th_ds = load_psd(thermal_id)
    n = min(len(y_th_raw), len(y_bg))
    x_th, y_th = x_th_raw[:n], y_th_raw[:n] - y_bg[:n]
    th_ts = th_ds.run_timestamp_raw

    xs, ys, drives = [], [], []
    for rid in ids:
        x, y, ds = load_psd(rid)
        d = extract_drive_amplitude(ds.exp_name)
        if d is None or len(y) == 0:
            continue
        n = min(len(y), len(y_bg))
        xs.append(x[:n]); ys.append(y[:n] - y_bg[:n]); drives.append(d)
    m = min(map(len, ys))
    spec, drives = np.array([s[:m] for s in ys]), np.array(drives)
    o = np.argsort(drives)
    return xs[0][:m], spec[o], drives[o], x_th, y_th, th_ts


def cached(tag, db, bg_id, ids, thermal_id):
    x, spec, drives, x_th, y_th, th_ts = _cached(tag, db, bg_id, ids, thermal_id)
    lab = ([d[0] for d in DATASETS if d[1] == db and d[3][0] == list(ids)[0]] or [""])[0]
    if FILT and lab == FLAB:                     # readout filter (FE_FILTER): far level removed, then divided by h
        spec, y_th = _filt(x, spec), _filt(x_th, np.asarray(y_th)[None])[0]
    if lab in MIRROR:
        spec, y_th = spec[:, ::-1], y_th[::-1]
    if lab in OWN:
        m = np.abs(x - x[np.argmax(spec.mean(0))]) < 2e-4
        low = spec[drives <= OWN_MAX].copy()
        for r in low:
            r[m] = np.interp(x[m], x[~m], r[~m])
        x_th, y_th = x, low.mean(0)
    return x, spec, drives, x_th, y_th, th_ts


def _cached(tag, db, bg_id, ids, thermal_id):
    ids = list(ids)
    f = os.path.join(CACHE, "%s_%d-%d_bg%d_psd.npz" % (tag, ids[0], ids[-1], bg_id))
    if os.path.exists(f):
        z = np.load(f)
        return z["x"], z["spec"], z["drives"], z["x_th"], z["y_th"], float(z["th_ts"])
    x, spec, drives, x_th, y_th, th_ts = load_dataset(db, bg_id, ids, thermal_id)
    os.makedirs(CACHE, exist_ok=True)
    np.savez_compressed(f, x=x, spec=spec, drives=drives, x_th=x_th, y_th=y_th, th_ts=th_ts)
    return x, spec, drives, x_th, y_th, th_ts


def temp_range_K(unix_ts):
    date = datetime.datetime.fromtimestamp(unix_ts).strftime("%Y-%m-%d")
    with open(TEMP_LOG) as fh:
        next(fh)
        for line in fh:
            d, lo, hi = line.split()
            if d == date:
                return float(lo), float(hi)
    raise RuntimeError("no temperature log entry for %s" % date)


# ---------- Stage 0: thermal lineshape (Kerr-broadened), adapted from dataprocessing/Julie/mech_motion_figures.py ----------
_EPS_GRID = np.linspace(0.0, 12.0, 400)
_W_EPS = _EPS_GRID * np.exp(-_EPS_GRID)


def _lor(d, g, A):
    return A * g * g / (g * g + d * d)


_DS, _NS = 0.01, 2 ** 15                         # DK kernel grid in s = Gamma t; z = (f - f0)/Gamma up to +-314
_S = np.arange(_NS) * _DS; _WS = np.ones(_NS); _WS[0] = 0.5
_ZG = np.fft.fftshift(np.fft.fftfreq(_NS, _DS)) * 2 * np.pi


def _dk_shape(z, alpha):
    """Re int_0^inf R(s) e^{izs} ds / pi, R = 4e^{(1-2a)s}/[(1+b)+(1-b)e^{-2as}]^2, a = sqrt(1+4i alpha), b = (1+2i alpha)/a:
    the formula memo's Eq. (1.7) (complex conjugate, same real part); area 1 in z, alpha = eta/2 = K(nbar+1/2)/2Gamma"""
    a = np.sqrt(1 + 4j * alpha); b = (1 + 2j * alpha) / a
    g = 4 * np.exp((1 - 2 * a) * _S) / ((1 + b) + (1 - b) * np.exp(-2 * a * _S)) ** 2
    return np.interp(z, _ZG, np.fft.fftshift((_NS * np.fft.ifft(g * _WS)).real) * _DS / np.pi)


def _kerr_scaled(df_kHz, df0, G_kHz, eta, A_fWkHz, floor_fW):
    if _DKFLAG[0]:
        return floor_fW + A_fWkHz * _dk_shape((df_kHz - df0) / G_kHz, eta / 2) / G_kHz
    beta_kHz = eta * G_kHz
    d = df_kHz[:, None] - (df0 + beta_kHz * _EPS_GRID)[None, :]
    lor = (G_kHz / np.pi) / (d * d + G_kHz * G_kHz)
    return floor_fW + A_fWkHz * np.trapz(_W_EPS[None, :] * lor, _EPS_GRID, axis=1)


def _kerr2_scaled(df_kHz, df0, G_kHz, e1, e2, A_fWkHz, floor_fW):
    c = df0 + G_kHz * (e1 * _EPS_GRID + e2 * _EPS_GRID ** 2)
    d = df_kHz[:, None] - c[None, :]
    lor = (G_kHz / np.pi) / (d * d + G_kHz * G_kHz)
    return floor_fW + A_fWkHz * np.trapz(_W_EPS[None, :] * lor, _EPS_GRID, axis=1)


_HP = {}


def _higher_params():
    """Parameters of the two-parameter thermal fits, written by higher_params.py."""
    if not _HP:
        p = os.path.join(HERE, "higher_params.json")
        if os.path.exists(p):
            _HP.update(json.load(open(p)))
    return _HP


def _curve_span(x, y, frac=0.02, pad=0.35):
    """x-range over which a fitted lineshape stays above `frac` of its height, padded."""
    z = y - np.median(np.r_[y[:50], y[-50:]])
    m = z > frac * z.max()
    if m.sum() < 3:
        return float(x.min()), float(x.max())
    lo, hi = float(x[m].min()), float(x[m].max())
    w = hi - lo
    return lo - pad * w, hi + pad * w


def _kfmt(v):
    return "%.1f" % v if abs(v) < 100 else "%.0f" % v


def _stamp(ax, txt, avoid=()):
    """Put the label in whichever corner is furthest from the plotted points, so it cannot sit on
    top of the data -- on #10 only two rows survive the cuts and the fixed top-right box hid them."""
    cand = [(0.97, 0.94, "right", "top"), (0.03, 0.94, "left", "top"),
            (0.97, 0.06, "right", "bottom"), (0.03, 0.06, "left", "bottom")]
    cand = [c for i, c in enumerate(cand) if i not in avoid]
    pts = []
    for ln in ax.get_lines():
        xd, yd = np.asarray(ln.get_xdata(), float), np.asarray(ln.get_ydata(), float)
        m = np.isfinite(xd) & np.isfinite(yd)
        if m.any():
            a = ax.transAxes.inverted().transform(
                ax.transData.transform(np.column_stack([xd[m], yd[m]])))
            pts.append(a[(a[:, 0] > -.05) & (a[:, 0] < 1.05) & (a[:, 1] > -.05) & (a[:, 1] < 1.05)])
    pts = [p for p in pts if len(p)]
    x, y, ha, va = cand[0]
    if pts:
        P = np.vstack(pts)
        x, y, ha, va = max(cand, key=lambda c: np.min(np.hypot(P[:, 0] - c[0], P[:, 1] - c[1])))
    ax.text(x, y, txt, transform=ax.transAxes, ha=ha, va=va, fontsize=12,
            fontweight="bold", bbox=dict(fc="white", ec="0.5", boxstyle="round,pad=0.3"))


def _lorentz_scaled(df_kHz, df0, G_kHz, A_fWkHz, floor_fW):
    return floor_fW + _lor(df_kHz - df0, G_kHz, A_fWkHz) / (np.pi * G_kHz)


def _smooth(y, k=7):
    return y if k < 3 or len(y) < 2 * k else np.convolve(y, np.ones(k) / k, mode="same")


def _guesses(df_kHz, psd_fw):
    ys = _smooth(psd_fw)
    peak = int(np.argmax(ys))
    df0 = float(df_kHz[peak])
    ne = max(5, len(df_kHz) // 6)
    floor = float(np.mean(np.concatenate([psd_fw[:ne], psd_fw[-ne:]])))
    peak_ht = max(ys[peak] - floor, 0.05 * ys[peak])
    above = ys > floor + peak_ht / 2
    idx = np.where(above)[0]
    G_kHz = 0.5 * (df_kHz[idx[-1]] - df_kHz[idx[0]]) if above.sum() >= 2 else (df_kHz[-1] - df_kHz[0]) * 0.005
    return df0, max(G_kHz, 1e-6), peak_ht * np.pi * G_kHz, floor


def th_bin(tag, freq_MHz, psd_WHz):
    """kHz-wide lines on 3.35 Hz bins: the thermal fits of MIRROR and OWN are made on the TH_BIN-bin average"""
    if tag not in MIRROR | OWN:
        return freq_MHz, psd_WHz
    n = len(psd_WHz) // TH_BIN * TH_BIN
    return tuple(np.asarray(a)[:n].reshape(-1, TH_BIN).mean(1) for a in (freq_MHz, psd_WHz))


def fit_thermal_kerr_cached(tag, freq_MHz, psd_WHz, raw=False, **kw):
    """13-seed thermal fit costs ~10 min and depends only on the undriven spectrum and its own
    settings -- never on the drive window or the validity cuts.  Keyed on the spectrum itself so a
    stale cache cannot survive a change of thermal run."""
    freq_MHz, psd_WHz = th_bin(tag, freq_MHz, psd_WHz)
    fk = FILT and tag.startswith(FLAB) and not raw     # filtered #1: fit within +-THWIN (default HCAP) of the tone only (decision 1a); raw: unfiltered spectrum
    if fk:
        m = np.abs(freq_MHz * 1e6 - float(_hz()["fF_Hz"])) < THWIN * 1e3; freq_MHz, psd_WHz = freq_MHz[m], psd_WHz[m]
        if THWIN < HCAP:
            kw.setdefault("eta_max", 1e3)          # narrowed window: quasistatic eta unbounded (the DK fits keep their eta <= 40)
    key ="%s%s%s_%s_%s" % (tag, ("_f" + FILT) if fk else "", "_dk" if _DKFLAG[0] else "", hashlib.md5(psd_WHz.tobytes()).hexdigest()[:12],
                        "_".join("%s=%s" % kv for kv in sorted(kw.items())))
    f = os.path.join(CACHE, "th_%s.pkl" % key)
    if os.path.exists(f):
        with open(f, "rb") as fh:
            return pickle.load(fh)
    th = fit_thermal_kerr(freq_MHz, psd_WHz, **kw)
    os.makedirs(CACHE, exist_ok=True)
    with open(f, "wb") as fh:
        pickle.dump(th, fh)
    return th


def fit_thermal_kerr(freq_MHz, psd_WHz, n_fwhm=40, peak_weight=3.0, eta_max=15.0, G_fix_kHz=None,
                     seeds=None, floor_min=None):          # floor_min: lower bound on the fitted floor (fW/Hz), e.g. 0
    pivot = float(np.median(freq_MHz)) * 1e6
    df_kHz = (freq_MHz * 1e6 - pivot) / 1e3
    psd_fw = psd_WHz * 1e15
    span = df_kHz[-1] - df_kHz[0]

    df0_g, G_g, A_g, fl_g = _guesses(df_kHz, psd_fw)
    m1 = np.abs(df_kHz - df0_g) < n_fwhm * G_g
    if m1.sum() < 20:
        m1 = np.ones_like(df_kHz, bool)
    fl_pad = abs(fl_g) * 5 + 1  # background-subtracted floor can be slightly negative from noise
    lo = [df0_g - 0.5 * span, G_g * 0.05, 0.0, -fl_pad if floor_min is None else floor_min]
    hi = [df0_g + 0.5 * span, G_g * 20, np.inf, fl_pad]
    lor_popt, _ = curve_fit(_lorentz_scaled, df_kHz[m1], psd_fw[m1],
                             p0=np.clip([df0_g, G_g, A_g, fl_g], lo, hi),
                             bounds=(lo, hi), maxfev=20000)

    df0_0, G_0, A_0, fl_0 = lor_popt
    m2 = np.abs(df_kHz - df0_0) < n_fwhm * G_0
    if m2.sum() < 20:
        m2 = np.ones_like(df_kHz, bool)
    df_w, psd_w = df_kHz[m2], psd_fw[m2]
    weight = 1.0 + (peak_weight - 1.0) * np.exp(-((df_w - df0_0) / (2.0 * G_0)) ** 2)
    sigma = 1.0 / weight
    fl_pad2 = abs(fl_0) * 3 + 1
    lo2 = [df0_0 - 0.3 * span, G_0 * 0.25, -eta_max, A_0 * 0.1, -fl_pad2 if floor_min is None else floor_min]
    hi2 = [df0_0 + 0.3 * span, G_0 * 4.0, eta_max, A_0 * 10.0, fl_pad2]
    if G_fix_kHz:                      # Gamma pinned to the satellite HWHM ([H] Eq. 11 says they are
        lo2[1] = G_fix_kHz * 0.999     # the same quantity), leaving f0, beta, A and the floor free
        hi2[1] = G_fix_kHz * 1.001
        G_0 = G_fix_kHz

    best = dict(popt=None, rss=np.inf)
    for eta0 in (seeds if seeds is not None
                 else (-10, -5, -2.5, -1.5, -0.8, -0.3, 0.0, 0.3, 0.8, 1.5, 2.5, 5, 10)):
        try:
            popt, pcov = curve_fit(_kerr_scaled, df_w, psd_w, p0=[df0_0, G_0, eta0, A_0, fl_0],
                                    bounds=(lo2, hi2), sigma=sigma, maxfev=30000)
            rss = float(np.sum(((psd_w - _kerr_scaled(df_w, *popt)) * weight) ** 2))
            if rss < best["rss"]:
                best.update(popt=popt, pcov=pcov, rss=rss)
        except (RuntimeError, ValueError):
            continue
    if best["popt"] is None:
        df0_k, G_k, A_k, fl_k = lor_popt
        popt_s, perr_s = np.array([df0_k, G_k, 0.0, A_k, fl_k]), np.full(5, np.nan)
    else:
        popt_s, perr_s = best["popt"], np.sqrt(np.diag(best["pcov"]))

    df0_k, G_k, eta, A_fWkHz, fl_fW = popt_s
    f0_hz, G_hz = pivot + df0_k * 1e3, G_k * 1e3
    beta_hz = eta * G_hz
    area_fW = A_fWkHz * 1e3  # normalized-Lorentzian-sum shape integrates to 1 over d(df_kHz); see derivation in plan
    return dict(f0=f0_hz, Gamma=G_hz, beta=beta_hz, area_W=area_fW * 1e-15,
                perr=perr_s, eta=eta, rss=best["rss"], pivot=pivot, popt_scaled=popt_s)


# ---------- Stage 1: tone location + ridge-tracked tone+2-satellite fit ----------
def stage1_model(gtone_kHz):
    def model(df_kHz, wsat, Gsat, Iminus, Iplus, Atone, floor):
        return floor + _lor(df_kHz, gtone_kHz, Atone) + _lor(df_kHz + wsat, Gsat, Iminus) + _lor(df_kHz - wsat, Gsat, Iplus)
    return model


def find_tone(x_MHz, spec_WHz):
    """fF from the mean row (robust: tone is the one feature fixed in every row); width from the same
    half-max-crossing estimator _guesses() uses elsewhere. A local 1-bin-neighbor estimate was tried
    first but is fragile when the tone is barely resolved (it returned ~1 bin on the 65535-point
    datasets, which then starved the tone subtraction in _seed_peaks and made seeding lock onto the
    tone's own unsubtracted residual instead of the true, far-away satellite)."""
    mean_row = spec_WHz.mean(axis=0)
    fF_idx = int(np.argmax(mean_row))
    fF_MHz = x_MHz[fF_idx]
    dbin_kHz = (x_MHz[1] - x_MHz[0]) * 1e3
    df_kHz = (x_MHz - fF_MHz) * 1e3
    _, gtone_kHz, _, _ = _guesses(df_kHz, mean_row * 1e15)
    return fF_MHz, max(gtone_kHz, dbin_kHz * 0.5)


def _seed_peaks(df_kHz, row_fw, gtone_kHz):
    """Subtract the fitted tone shape (not just mask it - its 1/d^2 tail reaches far given the huge
    SNR here) and find_peaks on the residual, so seeding isn't fooled by the tone's own wing."""
    floor = np.median(row_fw)
    near = np.abs(df_kHz) <= max(gtone_kHz, df_kHz[1] - df_kHz[0])
    tone_amp = max(row_fw[near].max() - floor, 0.0) if near.any() else 0.0
    resid = row_fw - floor - _lor(df_kHz, gtone_kHz, tone_amp)
    noise = 1.4826 * np.median(np.abs(resid - np.median(resid)))
    pk, props = find_peaks(resid, prominence=max(3 * noise, 1e-9))
    if len(pk) == 0:
        return None
    order_pk = pk[np.argsort(-props["prominences"])]
    return df_kHz[order_pk], resid[order_pk]


def stage1_model_one(gtone_kHz, sign):
    """single-satellite variant: several datasets show only the upper sideband (confirmed visually
    on the heatmaps), and forcing a mirror partner onto noise drags wsat off and pins Gsat."""
    def model(df_kHz, wsat, Gsat, Isat, Atone, floor):
        return floor + _lor(df_kHz, gtone_kHz, Atone) + _lor(df_kHz - sign * wsat, Gsat, Isat)
    return model


def detect_satellites(df_kHz, row_fw, gtone_kHz, y_th_fW, f0_off_kHz, Gamma_bare_kHz, snr=5.0,
                      excl_kHz=None):
    """Candidate satellite positions in ONE row, before any tracking.  Subtracts the fitted tone
    shape and (if given) the undriven thermal spectrum, then requires a find_peaks prominence of
    snr x the residual MAD noise.  Candidates inside the tone core, or within 3*Gamma of the thermal
    peak at f0, are discarded - the latter is what made low-drive rows lock onto the thermal peak
    instead of a satellite.  Returns (positions_kHz, heights_fW, noise_fW) sorted by height."""
    floor = float(np.median(row_fw))
    dbin = abs(df_kHz[1] - df_kHz[0])
    near = np.abs(df_kHz) <= max(gtone_kHz, dbin)
    tone_amp = max(row_fw[near].max() - floor, 0.0) if near.any() else 0.0
    resid = row_fw - floor - _lor(df_kHz, gtone_kHz, tone_amp)
    if y_th_fW is not None:
        resid = resid - (y_th_fW - np.median(y_th_fW))
    noise = 1.4826 * np.median(np.abs(resid - np.median(resid))) + 1e-30
    pk, props = find_peaks(resid, prominence=snr * noise)
    if len(pk) == 0:
        return np.array([]), np.array([]), noise
    pos, ht = df_kHz[pk], resid[pk]
    keep = np.abs(pos) > max(2 * gtone_kHz, 2 * dbin)
    if f0_off_kHz is not None:
        keep &= np.abs(pos - f0_off_kHz) > 3 * Gamma_bare_kHz
    # fixed spurious lines: present at the same frequency in every row, often far stronger than the
    # real satellites, so they capture the seed and the tracker never leaves them
    for lo, hi in (excl_kHz or []):
        keep &= ~((pos > lo) & (pos < hi))
    pos, ht = pos[keep], ht[keep]
    o = np.argsort(-ht)
    return pos[o], ht[o], noise


def _pick(pos, ht, ref, growing, tol=0.4, by="proximity"):
    """closest candidate to ref |wsat|, subject to the backbone being monotonic in drive: stepping
    to a higher drive wsat may not shrink, stepping to a lower drive it may not grow (tol slack).
    This is what rejects the inward-going secondary branches at high drive."""
    if not len(pos):
        return None
    w = np.abs(pos)
    ok = (w > ref * (1 - tol)) if growing else (w < ref * (1 + tol))
    ok &= (w > ref * (1 - 3 * tol)) & (w < ref * (1 + 3 * tol))
    if not ok.any():
        return None
    # "proximity" prefers the candidate nearest the previous wsat, which on a fast-opening arc means
    # preferring not to move: a weak leftover at the old position beats the real arc a row further out.
    # "height" takes the most significant candidate inside the same monotonicity window instead.
    i = np.where(ok)[0][np.argmax(ht[ok]) if by == "height" else np.argmin(np.abs(w[ok] - ref))]
    return pos[i], ht[i]


"""Baseline tracker, kept verbatim: it works on datasets whose satellite arc is strong and
continuous (e.g. #10), where the detection-based tracker below is a regression.  Selected
per dataset via the DATASETS opts, since no single method suits all of them."""
def ridge_track_legacy(x_MHz, spec_WHz, drives, fF_MHz, gtone_kHz, Gamma_bare_kHz, y_th_fW=None,
                       drive_min_uV=None, drive_max_uV=None, wsat_excl_kHz=None,
                       monotonic_tol=None, smooth_mad=None, stuck=None, reseed=None):
    df_kHz = (x_MHz - fF_MHz) * 1e3
    span = df_kHz[-1] - df_kHz[0]
    dbin_kHz = abs(df_kHz[1] - df_kHz[0])
    min_win = max(30 * gtone_kHz, 30 * dbin_kHz)
    model = stage1_model(gtone_kHz)
    order = [k for k in np.argsort(drives)[::-1]                       # high drive first
             if (drive_min_uV is None or drives[k] >= drive_min_uV)
             and (drive_max_uV is None or drives[k] <= drive_max_uV)]
    rows = {}
    prev = None
    for k in order:
        row_fw = spec_WHz[k] * 1e15
        if prev is None:
            seeded = _seed_peaks(df_kHz, row_fw, gtone_kHz)
            if seeded is not None:
                pos, hts = seeded
                wsat0 = abs(pos[0])
                Istrong = max(hts[0], 1e-9)
                # only credit the mirror side with real amplitude if a genuine opposite-sign peak
                # near -pos[0] exists - otherwise most datasets are one-sided (confirmed visually) and
                # seeding it equal to the strong side lets curve_fit chase noise there and drag wsat off
                mirror = [h for p, h in zip(pos[1:], hts[1:])
                          if np.sign(p) != np.sign(pos[0]) and abs(abs(p) - wsat0) < 0.3 * wsat0]
                Iweak = max(mirror[0], 1e-9) if mirror else Istrong * 0.02
                Im0, Ip0 = (Istrong, Iweak) if pos[0] < 0 else (Iweak, Istrong)
            else:
                wsat0, Im0, Ip0 = span * 0.2, row_fw.max() * 0.05, row_fw.max() * 0.05
            Gsat0 = max(Gamma_bare_kHz, gtone_kHz)
            floor0 = float(np.median(row_fw))
            tone0 = max(row_fw[np.abs(df_kHz) <= gtone_kHz].max() - floor0, 1e-9)
            p0 = [wsat0, Gsat0, Im0, Ip0, tone0, floor0]
            win = max(3 * (wsat0 + Gsat0), min_win)
        else:
            p0 = list(prev)
            win = max(3 * (prev[0] + prev[1]), min_win)
        # fit only a window around the tone+expected-satellite region - the full span can pull in
        # unrelated distant structure (filter-shape residue, other lines) that the model has no way
        # to represent, which was inflating Gamma_sat and biasing wsat (see plan for the diagnosis)
        if reseed:
            # start the fit on the strongest smoothed peak (thermal reference subtracted) within
            # reseed[0]..reseed[1] x the previous wsat (anywhere for the first row): a local fit cannot
            # jump the several-kHz steps of a steep backbone onto a ~1 kHz wide satellite
            nsm = max(1, int(0.4 / dbin_kHz))
            sm = np.convolve(row_fw - (y_th_fW if y_th_fW is not None else np.median(row_fw)),
                             np.ones(nsm) / nsm, "same")
            af = np.abs(df_kHz)
            lo_w = reseed[0] * prev[0] if prev is not None else 0.0
            hi_w = reseed[1] * prev[0] if prev is not None else np.inf
            cand = (af > max(lo_w, 3 * gtone_kHz, 1.0)) & (af < min(hi_w, span * 0.5 - 1.0))
            seed = None
            if cand.any():
                i = int(np.argmax(np.where(cand, sm, -np.inf)))
                seed = float(af[i])
                p0[0] = seed
                hpk = max(sm[i], 1e-9) * np.pi * max(p0[1], Gamma_bare_kHz)   # Lorentzian area guess
                p0[2], p0[3] = (hpk, 0.05 * hpk) if df_kHz[i] < 0 else (0.05 * hpk, hpk)
                win = max(3 * (p0[0] + p0[1]), min_win)
        win = min(win, span * 0.5)
        m = np.abs(df_kHz) < win
        if m.sum() < 20:
            m = np.ones_like(df_kHz, bool)
        lo = [max(gtone_kHz * 0.3, 1e-6), Gamma_bare_kHz * 0.1, 0, 0, 0, -np.inf]
        hi = [win, Gamma_bare_kHz * 20 + gtone_kHz * 20, np.inf, np.inf, np.inf, np.inf]
        if reseed and seed is not None:              # keep wsat on the seeded peak
            lo[0], hi[0] = 0.9 * seed, min(1.1 * seed, win)
        p0c = np.clip(p0, lo, [b if np.isfinite(b) else 1e30 for b in hi])
        try:
            popt, pcov = curve_fit(model, df_kHz[m], row_fw[m], p0=p0c, bounds=(lo, hi), maxfev=40000)
        except (RuntimeError, ValueError):
            continue
        refined = False
        if reseed and seed is not None and (abs(popt[0] - seed) > 0.03 * seed or popt[1] > 3 * Gamma_bare_kHz):
            # refine on the dominant satellite alone: at the top of a steep ladder the weak partner is
            # not at exactly -wsat and the symmetric two-satellite model compromises between them
            s = 1.0 if df_kHz[i] > 0 else -1.0
            mm = np.abs(df_kHz - s * seed) < 2.5
            L1 = lambda f, A, c, g, b0, b1: A / (1 + ((f - c) / g) ** 2) + b0 + b1 * (f - c)
            try:
                q, _ = curve_fit(L1, df_kHz[mm], row_fw[mm], p0=[max(sm[i], 1e-9), s * seed, popt[1], 0.0, 0.0],
                                 maxfev=20000)
                if 0.9 * seed <= abs(q[1]) <= 1.1 * seed and Gamma_bare_kHz * 0.1 < abs(q[2]) < Gamma_bare_kHz * 20:
                    popt = popt.copy()
                    popt[0], popt[1] = abs(q[1]), abs(q[2])
                    refined = True                    # effectively a one-sided fit
            except (RuntimeError, ValueError):
                pass
        # Tone power measured directly (sum over a window near the tone), NOT from the fitted Lorentzian
        # width: a coherent drive tone is a delta function up to instrument resolution, so its true
        # width is ~1 bin, not a free parameter the model should integrate over.
        # Baseline: the undriven thermal reference spectrum itself, point-by-point, not a flat floor -
        # the drive sits close to resonance (small delta_omega), so the real on-resonance thermal
        # motional peak is still present in this window even after off-resonance background subtraction,
        # and a flat floor doesn't remove it (a fitted floor parameter was tried and is worse: it can
        # drift far from the true local background, e.g. -2355 fW/Hz on data that sits in 0-5 fW/Hz).
        # Subtracting the thermal spectrum directly cancels that shared thermal contribution and leaves
        # just the drive-induced power, without assuming the baseline is flat under the peak.
        # Window: wide enough to catch real coherent broadening (phase/amplitude jitter, drift) beyond
        # a single instrument-resolution bin, but capped well inside this row's own fitted satellite
        # position - the satellites are a physically distinct quantity (fluctuation power reshaped by
        # the nonlinearity, not part of the coherent drive), and at low drive they sit close enough to
        # the tone that an uncapped window could start counting real satellite power as tone power.
        tone_win = max(10 * gtone_kHz, 10 * dbin_kHz)
        tone_win = max(min(tone_win, 0.4 * popt[0]), 3 * dbin_kHz)
        near_tone = np.abs(df_kHz) <= tone_win
        if y_th_fW is not None:
            baseline = y_th_fW[near_tone]
        else:
            baseline = np.median(row_fw)
        tone_direct_fW = np.sum(row_fw[near_tone] - baseline) * dbin_kHz * 1e3
        if wsat_excl_kHz and any(a <= popt[0] <= b for a, b in wsat_excl_kHz):
            prev = popt                      # keep tracking through it, but do not report the row
            continue
        rows[k] = np.append(np.append(popt, tone_direct_fW), 1.0 if refined else 2.0)
        prev = popt
    if stuck and len(rows) >= 3:
        # a satellite locked onto a fixed noise line gives the same wsat at several different drives,
        # while the real backbone moves.  Consecutive such rows defeat any smooth-curve outlier test
        # (the fit bends to follow them), so detect the repetition directly.
        n_min, rtol = stuck
        ks = sorted(rows, key=lambda j: drives[j])
        w = np.array([rows[k][0] for k in ks])
        for i in range(len(ks)):
            grp = [j for j in range(len(ks)) if abs(w[j] - w[i]) <= rtol * w[i]]
            if len(grp) >= n_min:
                for j in grp:
                    rows.pop(ks[j], None)
    if smooth_mad and len(rows) >= 6:
        ks = sorted(rows, key=lambda j: drives[j])
        lw = np.log(np.clip([rows[k][0] for k in ks], 1e-9, None))
        ld = np.log(np.asarray([drives[k] for k in ks], float))
        ok = np.ones(len(ks), bool)
        for _ in range(2):
            if ok.sum() < 5:
                break
            r = lw - np.polyval(np.polyfit(ld[ok], lw[ok], 2), ld)
            m = 1.4826 * np.median(np.abs(r[ok] - np.median(r[ok]))) + 1e-12
            ok = np.abs(r - np.median(r[ok])) < smooth_mad * m
        print("  backbone outlier scan (drive uV, wsat kHz, log-residual, keep):")
        rr = lw - np.polyval(np.polyfit(ld[ok], lw[ok], 2), ld)
        for k, keep, res in zip(ks, ok, rr):
            print("     %8.0f  %7.2f  %+7.3f  %s" % (drives[k], rows[k][0], res, "keep" if keep else "DROP"))
        for k, keep in zip(ks, ok):
            if not keep:
                del rows[k]
    if monotonic_tol:
        run = 0.0
        for k in sorted(rows, key=lambda j: drives[j]):
            if rows[k][0] < monotonic_tol * run:
                del rows[k]
            else:
                run = max(run, rows[k][0])
    return rows



def ridge_track(x_MHz, spec_WHz, drives, fF_MHz, gtone_kHz, Gamma_bare_kHz, y_th_fW=None,
                f0_off_kHz=None, snr=5.0, mirror_frac=0.15, gsat_max_kHz=None, wsat_min_kHz=None,
                drive_min_uV=None, drive_max_uV=None, mode_mask=6.0, excl_kHz=None,
                pick_by="proximity", pick_tol=0.4):
    """Detect first, fit second.  Rows with no significant satellite are simply absent from the
    result (previously they were fitted anyway and produced a phantom wsat).  Seeding starts from
    the row with the most significant detection rather than from the highest drive, and tracking
    runs outward from there in both directions with the monotonicity constraint of _pick()."""
    df_kHz = (x_MHz - fF_MHz) * 1e3
    span = df_kHz[-1] - df_kHz[0]
    dbin_kHz = abs(df_kHz[1] - df_kHz[0])
    min_win = max(30 * gtone_kHz, 30 * dbin_kHz)

    inwin = [k for k in range(len(drives))
             if (drive_min_uV is None or drives[k] >= drive_min_uV)
             and (drive_max_uV is None or drives[k] <= drive_max_uV)]
    det = {k: detect_satellites(df_kHz, spec_WHz[k] * 1e15, gtone_kHz, y_th_fW, f0_off_kHz,
                                Gamma_bare_kHz, snr, excl_kHz) for k in inwin}
    sig = {k: (v[1][0] / v[2] if len(v[0]) else 0.0) for k, v in det.items()}
    order = [k for k in np.argsort(drives) if k in det]    # low -> high drive, inside the window
    seed = max(sig, key=lambda k: sig[k])
    if sig[seed] <= 0:
        return {}

    picks = {}
    seed_i = order.index(seed)
    picks[seed] = det[seed][0][0]
    for direction in (+1, -1):
        ref = abs(picks[seed])
        i = seed_i + direction
        while 0 <= i < len(order):
            k = order[i]
            got = _pick(det[k][0], det[k][1], ref, growing=(direction > 0), tol=pick_tol, by=pick_by)
            if got is None:
                break                                      # stop at the onset of the satellite
            picks[k] = got[0]
            ref = abs(got[0])
            i += direction

    rows, reject = {}, {}
    for k, p_main in picks.items():
        row_fw = spec_WHz[k] * 1e15
        pos, ht, noise = det[k]
        wsat0 = abs(p_main)
        sign = 1.0 if p_main > 0 else -1.0
        mirror = [(p, h) for p, h in zip(pos, ht)
                  if np.sign(p) != np.sign(p_main) and abs(abs(p) - wsat0) < 0.3 * wsat0
                  and h >= mirror_frac * ht[np.argmin(np.abs(pos - p_main))]]
        two_sided = bool(mirror)
        Gsat0 = max(Gamma_bare_kHz, gtone_kHz)
        floor0 = float(np.median(row_fw))
        tone0 = max(row_fw[np.abs(df_kHz) <= gtone_kHz].max() - floor0, 1e-9)
        Istrong = max(ht[np.argmin(np.abs(pos - p_main))], 1e-9)
        win = min(max(3 * (wsat0 + Gsat0), min_win), span * 0.5)
        m = np.abs(df_kHz) < win
        # the driven mode itself sits at f0, i.e. at -dw in this frame.  When |dw| is large (dataset 8:
        # 49 kHz) it lies inside the fit window as a strong feature the model cannot represent, and the
        # optimiser swallows it by broadening Gsat without limit.  Mask it, as detection already does.
        if f0_off_kHz is not None and abs(f0_off_kHz) > 3 * Gamma_bare_kHz:
            m &= np.abs(df_kHz - f0_off_kHz) > mode_mask * Gamma_bare_kHz
        if m.sum() < 20:
            m = np.ones_like(df_kHz, bool)
        gs_lo, gs_hi = Gamma_bare_kHz * 0.1, Gamma_bare_kHz * 20 + gtone_kHz * 20
        try:
            if two_sided:
                Iweak = max(mirror[0][1], 1e-9)
                Im0, Ip0 = (Istrong, Iweak) if p_main < 0 else (Iweak, Istrong)
                lo = [max(gtone_kHz * 0.3, 1e-6), gs_lo, 0, 0, 0, -np.inf]
                hi = [win, gs_hi, np.inf, np.inf, np.inf, np.inf]
                p0 = np.clip([wsat0, Gsat0, Im0, Ip0, tone0, floor0], lo,
                             [b if np.isfinite(b) else 1e30 for b in hi])
                popt, _ = curve_fit(stage1_model(gtone_kHz), df_kHz[m], row_fw[m], p0=p0,
                                    bounds=(lo, hi), maxfev=40000)
                wsat, Gsat, Im, Ip, Atone, floor = popt
                nsat = 2
            else:
                lo = [max(gtone_kHz * 0.3, 1e-6), gs_lo, 0, 0, -np.inf]
                hi = [win, gs_hi, np.inf, np.inf, np.inf]
                p0 = np.clip([wsat0, Gsat0, Istrong, tone0, floor0], lo,
                             [b if np.isfinite(b) else 1e30 for b in hi])
                popt, _ = curve_fit(stage1_model_one(gtone_kHz, sign), df_kHz[m], row_fw[m], p0=p0,
                                    bounds=(lo, hi), maxfev=40000)
                wsat, Gsat, Isat, Atone, floor = popt
                Im, Ip = (Isat, 0.0) if sign < 0 else (0.0, Isat)
                nsat = 1
        except (RuntimeError, ValueError) as e:
            reject["fit failed"] = reject.get("fit failed", 0) + 1
            continue
        if gsat_max_kHz and Gsat > gsat_max_kHz:
            reject["Gsat>%.1f kHz" % gsat_max_kHz] = reject.get("Gsat>%.1f kHz" % gsat_max_kHz, 0) + 1
            continue
        if wsat < max(3 * gtone_kHz, wsat_min_kHz or 0.0):
            reject["wsat too small"] = reject.get("wsat too small", 0) + 1
            continue
        tone_win = max(10 * gtone_kHz, 10 * dbin_kHz)
        tone_win = max(min(tone_win, 0.4 * wsat), 3 * dbin_kHz)
        near_tone = np.abs(df_kHz) <= tone_win
        baseline = y_th_fW[near_tone] if y_th_fW is not None else np.median(row_fw)
        tone_direct_fW = np.sum(row_fw[near_tone] - baseline) * dbin_kHz * 1e3
        rows[k] = np.array([wsat, Gsat, Im, Ip, Atone, floor, tone_direct_fW, nsat])
    if reject:
        print("  tracker: %d rows in window, %d tracked, %d kept; rejected: %s"
              % (len(inwin), len(picks), len(rows),
                 ", ".join("%s x%d" % (k, v) for k, v in sorted(reject.items()))))
    return rows





def notch_fixed_lines(x_MHz, spec_WHz, y_th_fW, fF_MHz, thr=3.0, frac=0.5, keep_kHz=2.0, pad=3, win=301):
    """Remove narrow drive-independent lines: bins standing thr x above the row's running median in more
    than frac of the rows, away from the tone (|f - fF| > keep_kHz), widened by pad bins, are replaced by
    that running median in every row and in the thermal reference.  Satellites (~Gamma wide) survive."""
    from scipy.ndimage import median_filter, binary_dilation
    df = (x_MHz - fF_MHz) * 1e3
    med = np.array([median_filter(s, win) for s in spec_WHz])
    mask = (np.mean(spec_WHz > thr * med, 0) > frac) & (np.abs(df) > keep_kHz)
    mask = binary_dilation(mask, iterations=pad)
    spec = np.where(mask, med, spec_WHz)
    y = np.where(mask, median_filter(y_th_fW, win), y_th_fW)
    print("  notched %d bins of fixed lines (%d groups)" % (mask.sum(), np.sum(np.diff(mask.astype(int)) == 1)))
    return spec, y


def plot_ridge(label, x_MHz, spec_WHz, drives, fF_MHz, rows, stack_drives=None, mark_row=None, shade=None):
    """Standalone, full-size heatmap + tracked satellites -- the view used to judge whether the
    ridge follows the real sidebands.  Same content as the first panel of the 6-panel figure, but
    large enough to read."""
    order = sorted(rows.keys())
    wsat = np.array([rows[k][0] for k in order])
    nsat = np.array([rows[k][7] if len(rows[k]) > 7 else 2 for k in order])
    Im = np.array([rows[k][2] for k in order])
    Ip = np.array([rows[k][3] for k in order])
    drv = drives[order]
    ctr = fF_MHz
    fig, ax = plt.subplots(figsize=(12, 8))
    z = spec_WHz * 1e15
    # block-average the frequency axis down to ~ the pixel count, then draw each cell as a sharp pixel
    k = max(1, z.shape[1] // 1200)
    z = z[:, :z.shape[1] // k * k].reshape(z.shape[0], -1, k).mean(2)
    im = ax.imshow(z, aspect="auto", origin="lower", cmap="plasma", vmin=0, interpolation="nearest",
                   vmax=np.percentile(z, 99.5),
                   extent=[(x_MHz[0] - ctr) * 1e3, (x_MHz[-1] - ctr) * 1e3,
                           np.log10(drives.min()), np.log10(drives.max())])
    fig.colorbar(im, ax=ax, pad=0.015, extend="max").set_label("PSD (fW/Hz)")
    lo = Im > 0
    hi = Ip > 0
    ax.plot(-wsat[lo], np.log10(drv[lo]), ".", ms=5, color="cyan", label="fitted $-\omega_j$")
    ax.plot(wsat[hi], np.log10(drv[hi]), ".", ms=5, color="lime", label="fitted $+\omega_j$")
    one = nsat == 1
    if one.any():
        ax.plot(np.where(Ip > 0, wsat, -wsat)[one], np.log10(drv[one]), "o", ms=9, mfc="none",
                mec="white", mew=.8, label="one-sided fit")
    # What the satellite panels below are built from.  A shaded span would cover excluded rows that
    # happen to lie between the used ones (#10), so mark each contributing row with its own tick.
    sd = sorted(stack_drives or [])
    x0, x1 = (x_MHz[0] - ctr) * 1e3, (x_MHz[-1] - ctr) * 1e3
    for i, dv in enumerate(sd):
        ax.plot([x0, x0 + 0.05 * (x1 - x0)], [np.log10(dv)] * 2, "-", color="w", lw=2.0, alpha=0.9,
                label=("rows averaged, right panel (%d)" % len(sd)) if not i else None)
    if mark_row:
        ax.axhline(np.log10(mark_row), color="w", lw=1.1, alpha=0.9, ls="--",
                   label="single row, left panel (%.0f uV)" % mark_row)
    if shade:                                   # (lowest drive uV, label): drive range marked elsewhere, e.g. in a memo
        ax.axhspan(np.log10(shade[0]), np.log10(drives.max()), color="w", alpha=0.3, lw=0, label=shade[1])
    ax.set_xlabel("f - fF (kHz)")
    ax.set_ylabel("log10(drive uV)")
    ax.set_title("%s  heatmap + tracked satellites  (%d of %d rows fitted)"
                 % (label, len(order), len(drives)))
    ax.legend(loc="upper left", fontsize=9, framealpha=.4)
    plt.tight_layout()
    plt.savefig(os.path.join(FIGS, "ridge_%s.png" % label.replace(" ", "_")), dpi=140)
    plt.close(fig)


def plot_row_fits(label, x_MHz, spec_WHz, drives, fF_MHz, gtone_kHz, rows, nr=3, nc=4):
    """The fit itself, row by row: data vs the fitted tone+satellite model, for a set of drives
    spanning the ladder.  The y-range is clipped to a few times the satellite height, otherwise the
    drive tone swamps everything and the satellites -- the thing being fitted -- are invisible."""
    keys = sorted(rows.keys(), key=lambda k: drives[k])
    if not keys:
        return
    df_kHz = (x_MHz - fF_MHz) * 1e3
    sel = [keys[int(round(i))] for i in np.linspace(0, len(keys) - 1, min(nr * nc, len(keys)))]
    fig, axs = plt.subplots(nr, nc, figsize=(3.9 * nc, 2.9 * nr))
    for ax, k in zip(np.ravel(axs), sel):
        wsat, Gsat, Im, Ip, Atone, floor = rows[k][:6]
        nsat = int(rows[k][7]) if len(rows[k]) > 7 else 2
        win = max(3 * (wsat + Gsat), 30 * gtone_kHz)
        m = np.abs(df_kHz) < win
        d = spec_WHz[k][m] * 1e15
        ax.plot(df_kHz[m], d, "-", lw=.6, color="0.45")
        ax.plot(df_kHz[m], stage1_model(gtone_kHz)(df_kHz[m], wsat, Gsat, Im, Ip, Atone, floor),
                "r-", lw=1.1)
        for sgn, I in ((-1.0, Im), (1.0, Ip)):
            if I > 0:
                ax.axvline(sgn * wsat, color="tab:green", ls=":", lw=1)
        top = max(3 * max(Im, Ip), 5 * (np.median(d) - floor + 1e-9)) + floor
        ax.set_ylim(min(floor - abs(floor) * .5 - 1e-9, d.min()), top if top > floor else None)
        ax.set_title("%.3g uV | wsat %.2f Gsat %.2f | %d-sided" % (drives[k], wsat, Gsat, nsat),
                     fontsize=7)
        ax.tick_params(labelsize=7)
    for ax in np.ravel(axs)[len(sel):]:
        ax.axis("off")
    fig.suptitle("%s -- row fits (grey = data, red = model, dotted = fitted satellite)" % label,
                 fontsize=10)
    fig.supxlabel("f - fF (kHz)", fontsize=9)
    fig.supylabel("fW/Hz", fontsize=9)
    plt.tight_layout()
    plt.savefig(os.path.join(FIGS, "rowfits_%s.png" % label.replace(" ", "_")), dpi=115)
    plt.close(fig)


def symmetry_check(x_MHz, spec_WHz, drives, fF_MHz, gtone_kHz, Gamma_bare_kHz):
    """Free-position fit on the highest-drive row: report how far the satellite midpoint sits from fF."""
    df_kHz = (x_MHz - fF_MHz) * 1e3
    row_fw = spec_WHz[np.argmax(drives)] * 1e15
    span = df_kHz[-1] - df_kHz[0]

    def model(d, pm, pp, Gsat, Im, Ip, At, fl):
        return fl + _lor(d, gtone_kHz, At) + _lor(d - pm, Gsat, Im) + _lor(d - pp, Gsat, Ip)

    seeded = _seed_peaks(df_kHz, row_fw, gtone_kHz)
    if seeded is None or len(seeded[0]) < 1:
        return np.nan
    pos, hts = seeded
    guess = sorted(pos[:2]) if len(pos) >= 2 else sorted([pos[0], -pos[0]])
    hguess = max(hts[0], 1e-9)
    floor0 = float(np.median(row_fw))
    tone0 = max(row_fw[np.abs(df_kHz) <= gtone_kHz].max() - floor0, 1e-9)
    p0 = [guess[0], guess[1], Gamma_bare_kHz, hguess, hguess, tone0, floor0]
    win = min(max(3 * (abs(guess[0]) + abs(guess[1]) + Gamma_bare_kHz), 30 * gtone_kHz), span * 0.5)
    m = np.abs(df_kHz) < win
    if m.sum() < 20:
        m = np.ones_like(df_kHz, bool)
    lo = [-win, -win, Gamma_bare_kHz * 0.1, 0, 0, 0, -np.inf]
    hi = [win, win, Gamma_bare_kHz * 20 + gtone_kHz * 20, np.inf, np.inf, np.inf, np.inf]
    p0 = np.clip(p0, lo, [b if np.isfinite(b) else 1e30 for b in hi])
    try:
        popt, _ = curve_fit(model, df_kHz[m], row_fw[m], p0=p0, bounds=(lo, hi), maxfev=40000)
        return 0.5 * (popt[0] + popt[1])  # should be ~0 (fF)
    except (RuntimeError, ValueError):
        return np.nan


# ---------- Stage 2: Route A/B + consistency battery ----------
def route_A_cubic(Vd_uV, wsat_kHz, fF_MHz, Gamma_kHz):
    Vd = Vd_uV * 1e-6

    def predict(Vd, gamma_det, kappa, delta_omega):
        out = np.empty_like(Vd)
        for i, v in enumerate(Vd):
            C = (kappa * v) ** 2 / (4 * fF_MHz ** 2)
            D = 3 * gamma_det * C / (8 * fF_MHz)
            coeffs = [1, -2 * delta_omega, delta_omega ** 2 + Gamma_kHz ** 2, -D]
            r = np.roots(coeffs)
            r = r[np.abs(r.imag) < 1e-9 * max(1, np.abs(r).max())].real
            r = r[r > 0]
            u = r.max() if len(r) else np.nan
            out[i] = np.sqrt(max((u - delta_omega) * (3 * u - delta_omega), 0))
        return out

    kappa0 = wsat_kHz[-1] / (Vd[-1] ** (2 / 3))
    gamma0 = 1.0
    try:
        popt, pcov = curve_fit(predict, Vd, wsat_kHz, p0=[gamma0, kappa0, 0.0], maxfev=4000,
                                bounds=([1e-6, 1e-6, -Gamma_kHz * 5], [1e6, 1e6, Gamma_kHz * 5]))
        return dict(gamma_det=popt[0], kappa=popt[1], delta_omega=popt[2], ok=True)
    except (RuntimeError, ValueError):
        return dict(ok=False)


def consistency(u, delta_omega):
    r = (3 * u - delta_omega) / (u - delta_omega)
    return ((np.sqrt(r) + 1) / (np.sqrt(r) - 1)) ** 2


# ---------- main ----------
_TAVG = None
# Datasets whose thermal spectrum is taken from the drift-aligned average of the unlocked low-drive
# rows rather than the dedicated thermal run.  This replaces Area_th as well as the lineshape, so it
# moves n_d and hence K -- see therm_avg.png.  Only #7 for now: its dedicated run carries eight bins
# across the linewidth, and the averaged one is the clear improvement of the four tested.
USE_TAVG = {"7 v8 1074", "6 v5 66"}


def thermal_override(label, x_th, y_th):
    global _TAVG
    if label not in USE_TAVG:
        return x_th, y_th
    if _TAVG is None:
        p = os.path.join(SQ, "therm_avg.npz")
        _TAVG = dict(np.load(p)) if os.path.exists(p) else {}
    k = label.replace(" ", "_")
    if k + "_x" not in _TAVG:
        return x_th, y_th
    print("  thermal: low-drive average (%d pts) in place of the dedicated run"
          % len(_TAVG[k + "_x"]))
    return _TAVG[k + "_x"], _TAVG[k + "_y"]


FKW = {}                                          # extra thermal-fit options; "floor0" on the command line: floor >= 0
T_MIN = 0.0 if V32 else 0.2 if T200 else 0.06     # mode temperature >= 60 mK ("v32 t50": 50 mK, outputs to kerr_50mK/)
_cal = os.path.join(HERE, "cal_groups.json")
CAL = json.load(open(_cal)) if os.path.exists(_cal) else {}


def thermal_sum(label, x_th, y_th, fF_MHz):
    """model-free thermal area (fW) = sideband_dk/sb_mf.py's A0: undriven spectrum on ~70-Hz bins, fixed lines (excl_kHz) bridged
    +-0.3 kHz, minus its far level (median at F..F+20 kHz from fF; F = 90 kHz, or span - 10 kHz where the sweep is shorter: #10),
    summed within +-F of fF, the fF bin left out"""
    n = max(1, int(round(70e-6 / np.median(np.diff(x_th))))); m = len(x_th) // n * n
    x, y = (np.asarray(a)[:m].reshape(-1, n).mean(1) for a in (x_th, np.asarray(y_th) * 1e15))
    df = (x - fF_MHz) * 1e3; bad = np.zeros_like(df, bool)
    for lo, hi in [d for d in DATASETS if d[0] == label][0][6].get("excl_kHz", []):
        bad |= (df > lo - 0.3) & (df < hi + 0.3)
    y = np.where(bad, np.interp(df, df[~bad], y[~bad]), y)
    F = min(90.0, -df[0] - 10, df[-1] - 10)
    y = y - np.median(y[(np.abs(df) > F) & (np.abs(df) < F + 20)])
    return float(y[(np.abs(df) < F) & (df != 0)].sum() * np.median(np.diff(x)) * 1e6)


def run_all(only=None, no_gamma_sub=False):
  # no_gamma_sub: ignore the per-dataset Gamma substitution and keep the thermal-fit Gamma, so the two
  # treatments can be compared on the same rows
  os.makedirs(FIGS, exist_ok=True)
  summary = []

  for label, db, bg, ids, thermal_id, group, opts in DATASETS:
      if only and label.split()[0] not in only:
          continue
      if no_gamma_sub:
          opts = {k: v for k, v in opts.items()
                  if k not in ("gamma_from_satellites", "gamma_fix_kHz")}
      tag = re.search(r"F4(v\w+?)(?:\.db)?$", db).group(1)
      print("=== %s (bg %d, thermal %d) ===" % (label, bg, thermal_id))
      x, spec, drives, x_th, y_th, th_ts = cached(os.path.basename(db)[:-3], db, bg, ids, thermal_id)
      x_th_raw, y_th_raw = x_th, y_th            # the dedicated run, kept for the Area_th scale
      x_th, y_th = thermal_override(label, x_th, y_th)

      T_lo, T_hi = temp_range_K(th_ts)
      T_mid = 0.5 * (T_lo + T_hi)
      rT = T_mid / max(T_mid, T_MIN); T_mid = max(T_mid, T_MIN)   # mode-temperature floor ("t50")

      _DKFLAG[0] = False                            # dk: satellite tracking on the quasistatic fit, as v34
      gfix = None
      th = fit_thermal_kerr_cached(label, x_th, y_th, **FKW)
      f0_MHz, Gamma_kHz = th["f0"] / 1e6, th["Gamma"] / 1e3
      if FILT and label == FLAB:                    # filter: tracker cuts and seeds from the unfiltered line (they scale with this first fit)
          tr = fit_thermal_kerr_cached(label, *thermal_override(label, *_cached(os.path.basename(db)[:-3], db, bg, ids, thermal_id)[3:5]), raw=True, **FKW)
          f0_MHz, Gamma_kHz = tr["f0"] / 1e6, tr["Gamma"] / 1e3
      nbar = 1.0 / (np.expm1(h * th["f0"] / (kB * T_mid)))
      K_th_hz = th["beta"] * h * th["f0"] / (kB * T_mid)

      fF_MHz, gtone_kHz = find_tone(x, spec)
      delta_omega_kHz = (fF_MHz - f0_MHz) * 1e3

      # x and x_th are the same swept frequency parameter from the same acquisition setup (same bin
      # spacing, same start), just independently truncated against their own background runs - align
      # to x's length (edge-padding is fine, only used far from center where any padding would land)
      # so y_th can be subtracted point-by-point from the driven spectrum inside ridge_track.
      y_th_fW = (y_th[:len(x)] if len(y_th) >= len(x) else
                 np.pad(y_th, (0, len(x) - len(y_th)), mode="edge")) * 1e15
      spec_raw = spec                            # the heatmap shows the spectrum as measured
      if opts.get("notch_lines"):
          spec, y_th_fW = notch_fixed_lines(x, spec, y_th_fW, fF_MHz, **opts["notch_lines"])

      # absolute cut thresholds, fixed from the FIRST thermal Gamma; if Gamma is later replaced by
      # the satellite width these must not move with it, or the cuts retune themselves by 5x
      gsat_max_kHz = opts.get("gsat_max", 2.0) * Gamma_kHz
      wsat_min_kHz = max(3 * gtone_kHz, opts.get("wsat_min_frac", 0.5) * Gamma_kHz)
      if opts.get("method", "legacy") == "legacy":
          rows = ridge_track_legacy(x, spec, drives, fF_MHz, gtone_kHz, Gamma_kHz, y_th_fW,
                                    drive_min_uV=opts.get("drive_min_uV"),
                                    drive_max_uV=opts.get("drive_max_uV"),
                                    wsat_excl_kHz=opts.get("wsat_excl_kHz"),
                                    monotonic_tol=opts.get("monotonic_tol"),
                                    smooth_mad=opts.get("wsat_smooth_mad"),
                                    stuck=opts.get("wsat_stuck"), reseed=opts.get("reseed"))
      else:
          rows = ridge_track(x, spec, drives, fF_MHz, gtone_kHz, Gamma_kHz, y_th_fW,
                             f0_off_kHz=-delta_omega_kHz,
                             snr=opts.get("snr", 5.0), mirror_frac=opts.get("mirror_frac", 0.15),
                             gsat_max_kHz=gsat_max_kHz, wsat_min_kHz=wsat_min_kHz,
                             drive_min_uV=opts.get("drive_min_uV"), drive_max_uV=opts.get("drive_max_uV"),
                             excl_kHz=opts.get("excl_kHz"),
                             pick_by=opts.get("pick_by", "proximity"), pick_tol=opts.get("pick_tol", 0.4))
      if opts.get("gamma_fix_kHz"):
          print("  Gamma: thermal fit %.3f kHz -> fixed at %.3f kHz (Gamma_sat asymptote)"
                % (Gamma_kHz, opts["gamma_fix_kHz"]))
          gfix = opts["gamma_fix_kHz"]
          th = fit_thermal_kerr_cached(label, x_th, y_th, G_fix_kHz=opts["gamma_fix_kHz"], **FKW)
          f0_MHz, Gamma_kHz = th["f0"] / 1e6, th["Gamma"] / 1e3
          K_th_hz = th["beta"] * h * th["f0"] / (kB * T_mid)
          delta_omega_kHz = (fF_MHz - f0_MHz) * 1e3
      if opts.get("gamma_from_satellites") and rows:
          gs = np.array([rows[k][1] for k in sorted(rows)])
          ws = np.array([rows[k][0] for k in sorted(rows)])
          # select on the fit being real (not pinned at either bound), NOT on wsat > 3*Gsat: that
          # condition presupposes a small Gamma, so using it here makes the correction unmeasurable
          # exactly on the datasets that need it (dataset 5: no row passes, step silently skipped)
          gs_lo, gs_hi = Gamma_kHz * 0.15, (Gamma_kHz * 20 + gtone_kHz * 20) * 0.99
          good = gs[(gs > gs_lo) & (gs < gs_hi)]
          if good.size < 3:
              print("  gamma_from_satellites: only %d unpinned rows (need 3) -- SKIPPED, Gamma stays %.3f kHz"
                    % (good.size, Gamma_kHz))
          if good.size >= 3:
              if opts.get("gamma_estimator") == "asymptote":
                  ok_idx = np.where((gs > gs_lo) & (gs < gs_hi))[0]
                  dv = np.array([drives[k] for k in sorted(rows)])[ok_idx]
                  top = ok_idx[dv >= np.percentile(dv, 67)]
                  G_sat_kHz = float(np.median(gs[top])) if top.size else float(np.median(good))
              else:
                  G_sat_kHz = float(np.median(good))
              print("  Gamma: thermal fit %.3f kHz -> satellites %.3f kHz; refitting thermal with it fixed"
                    % (Gamma_kHz, G_sat_kHz))
              gfix = G_sat_kHz
              th = fit_thermal_kerr_cached(label, x_th, y_th, G_fix_kHz=G_sat_kHz, **FKW)
              f0_MHz, Gamma_kHz = th["f0"] / 1e6, th["Gamma"] / 1e3
              K_th_hz = th["beta"] * h * th["f0"] / (kB * T_mid)
              delta_omega_kHz = (fF_MHz - f0_MHz) * 1e3
              if opts.get("method", "legacy") == "legacy":
                  rows = ridge_track_legacy(x, spec, drives, fF_MHz, gtone_kHz, Gamma_kHz, y_th_fW,
                                            drive_min_uV=opts.get("drive_min_uV"),
                                            drive_max_uV=opts.get("drive_max_uV"),
                                            wsat_excl_kHz=opts.get("wsat_excl_kHz"),
                                            monotonic_tol=opts.get("monotonic_tol"),
                                            smooth_mad=opts.get("wsat_smooth_mad"),
                                            stuck=opts.get("wsat_stuck"), reseed=opts.get("reseed"))
              elif not (FILT and label == FLAB):    # filter: keep the first pass (same w_j as unfiltered); this re-track locks onto 5.0 kHz at 4.92 mV
                rows = ridge_track(x, spec, drives, fF_MHz, gtone_kHz, Gamma_kHz, y_th_fW,
                                 f0_off_kHz=-delta_omega_kHz,
                                 snr=opts.get("snr", 5.0), mirror_frac=opts.get("mirror_frac", 0.15),
                                 gsat_max_kHz=gsat_max_kHz, wsat_min_kHz=wsat_min_kHz,
                                 drive_min_uV=opts.get("drive_min_uV"), drive_max_uV=opts.get("drive_max_uV"),
                                 excl_kHz=opts.get("excl_kHz"),
                                 pick_by=opts.get("pick_by", "proximity"), pick_tol=opts.get("pick_tol", 0.4))
      if DK:                                       # tracking above on the quasistatic fit; f0, Gamma, beta, area now DK
          Gamma_trk, _DKFLAG[0] = Gamma_kHz, True
          th = fit_thermal_kerr_cached(label, x_th, y_th, eta_max=40.0, seeds=(-10, -5, -2.5, -1.5, -0.8, -0.3, 0.0, 0.3, 0.8, 1.5, 2.5, 5, 10, 20, 30), **({"G_fix_kHz": gfix} if gfix else {}), **FKW)
          f0_MHz, Gamma_kHz = th["f0"] / 1e6, th["Gamma"] / 1e3
          nbar = 1.0 / (np.expm1(h * th["f0"] / (kB * T_mid)))
          K_th_hz = th["beta"] * h * th["f0"] / (kB * T_mid)
          delta_omega_kHz = (fF_MHz - f0_MHz) * 1e3
      plot_ridge(label, x, spec_raw, drives, fF_MHz, rows)
      plot_row_fits(label, x, spec, drives, fF_MHz, gtone_kHz, rows)
      mid_off_kHz = symmetry_check(x, spec, drives, fF_MHz, gtone_kHz, Gamma_kHz)

      if group == "A":                             # v38: the group-A 3418 uV row is disregarded (user rule, 7 Dec 2026); after tracking
          rows = {k: v for k, v in rows.items() if drives[k] != 3418}   # and Gamma_sat, so Gamma, f0, dw and the thermal fits are as before
      order = sorted(rows.keys())
      wsat = np.array([rows[k][0] for k in order])
      Gsat = np.array([rows[k][1] for k in order])
      Im = np.array([rows[k][2] for k in order])
      Ip = np.array([rows[k][3] for k in order])
      area_tone_fW = np.array([rows[k][6] for k in order])  # direct few-bin measurement, not Lorentzian-fit area
      nsat = np.array([rows[k][7] for k in order])          # 1 = only one sideband was detectable
      drv = drives[order]

      # Im/Ip are peak heights (my _lor convention); true area = pi*peak*HWHM*1000 (kHz->Hz integration, see plan)
      total_sat_area_fW = np.pi * (Im + Ip) * Gsat * 1e3
      Area_th_fW = th["area_W"] * 1e15
      if label in USE_TAVG:
          # The averaged low-drive spectrum gives the better *lineshape* (f0, Gamma, beta, K_th) but
          # not the right absolute scale: on #7 its area is 5x smaller than the dedicated run's, and
          # since Area_th enters K through n_d while K_th does not depend on it at all, adopting it
          # wholesale moved K by 5x and destroyed the agreement between the two routes (14.1 vs 17.3
          # Hz became 2.9 vs 20).  Two independent measurements agreeing to 18% is not an accident,
          # so the normalisation is taken from the thermal run and only the lineshape from the average.
          th_scale = fit_thermal_kerr_cached(label + "_areascale", x_th_raw, y_th_raw,
                                             G_fix_kHz=Gamma_kHz, **FKW)
          Area_th_fW = th_scale["area_W"] * 1e15
          print("  Area_th: %.4g fW from the dedicated thermal run (lineshape from the average)"
                % Area_th_fW)
      Area_fit_fW, Area_th_fW = Area_th_fW, thermal_sum(label, x_th_raw, y_th_raw, fF_MHz)   # v38: summed area of the undriven reference x_th_raw, as sb_mf
      print("  Area_th: summed %.6g fW = %.4f x fitted %.6g fW" % (Area_th_fW, Area_th_fW / Area_fit_fW, Area_fit_fW))
      # n_d = energy ratio (Area_tone/Area_th, gain cancels) x thermal energy in phonon units (nbar+0.5).
      # NOT /kB*T_mid - that's a different quantity and was a bug here (~5-24x too-large K).
      n_d = (area_tone_fW / Area_th_fW) * (nbar + 0.5)
      s_cal = CAL.get(label, 1.0)                  # "t200": the gate group's calibration, K and K_th x s
      n_d, K_th_hz, rT = n_d / s_cal, K_th_hz * s_cal, rT * s_cal
      # Gsat pinned at its own lower bound (ridge_track: Gamma_bare_kHz*0.1) means the optimizer wanted
      # an even narrower width and got stopped by the wall - not a real fit, and it inflates K since a
      # too-small Gsat masquerades as a well-resolved satellite. Exclude these rows outright.
      G_trk = Gamma_trk if DK else Gamma_kHz      # dk: the pinning cut stays on the tracking Gamma (same rows)
      gs_hi_bound = G_trk * 20 + gtone_kHz * 20
      pinned = (Gsat < G_trk * 0.15) | (Gsat > 0.98 * gs_hi_bound)
      smooth_ok = np.ones_like(wsat, bool)
      if opts.get("wsat_smooth_mad"):
          lw, ld = np.log(np.clip(wsat, 1e-9, None)), np.log(drv)
          for _ in range(2):
              if smooth_ok.sum() < 5:
                  break
              c = np.polyfit(ld[smooth_ok], lw[smooth_ok], 2)
              r = lw - np.polyval(c, ld)
              mad = 1.4826 * np.median(np.abs(r[smooth_ok] - np.median(r[smooth_ok]))) + 1e-12
              smooth_ok = np.abs(r - np.median(r[smooth_ok])) < opts["wsat_smooth_mad"] * mad
      resolved_G = (wsat > 3 * Gsat) & ~pinned & smooth_ok
      resolved_dw = wsat > 3 * abs(delta_omega_kHz)
      # u = K*n_d must be > 0 for a hardening spring.  Inverting [H, Eq. 5], u <= 0 whenever
      # wsat <= |dw| with dw < 0: no solution consistent with the model, so such a row is not a
      # measurement of negative K.  For dw > 0 this never bites, so datasets 1 and 5 are unaffected.
      u_all = (2 * delta_omega_kHz + np.sqrt(delta_omega_kHz ** 2 + 3 * wsat ** 2)) / 3
      valid = resolved_G & (u_all > 0)
      # opt-in: also drop ill-conditioned rows.  NB the sensitivity du/dwsat = wsat/sqrt(dw^2+3wsat^2)
      # does NOT vanish there -- it sits between 0.50 and 0.577 over the whole range.  What blows up
      # is the *fractional* error: u -> 0 as wsat -> |dw| while du/dwsat stays ~0.5, so du/u diverges.
      # Only bites for dw < 0; for dw > 0, u >= 2dw/3 is bounded away from zero.
      if opts.get("dw_valid"):
          valid &= resolved_dw
      # report the satellite width against the thermal-fit Gamma for every dataset, whether or not
      # the substitution of Sec. 2 is applied, so the two can always be compared
      # one-sided fits (incl. the re-seeded rows of a split satellite) do not give a reliable width
      gm = (Gsat > Gamma_kHz * 0.15) & (Gsat < 0.98 * gs_hi_bound) & (nsat == 2)
      gs_ok = Gsat[gm]
      if gs_ok.size:
          dv_ok = drv[gm]
          asym = np.median(gs_ok[dv_ok >= np.percentile(dv_ok, 67)])
          print("  Gamma_sat: median %.3f kHz, asymptote %.3f kHz  vs thermal-fit Gamma %.3f kHz  (ratio %.2f)"
                % (np.median(gs_ok), asym, Gamma_kHz, Gamma_kHz / asym))
      print("  rows: %d fitted, %d resolved, %d physical(u>0), %d used%s;  |dw|=%.2f kHz"
            % (len(order), resolved_G.sum(), (resolved_G & (u_all > 0)).sum(), valid.sum(),
               "  [wsat>3|dw| enforced]" if opts.get("dw_valid") else "", abs(delta_omega_kHz)))
      u_meas = (2 * delta_omega_kHz + np.sqrt(delta_omega_kHz ** 2 + 3 * wsat ** 2)) / 3
      K_row = np.where(n_d > 0, u_meas * 1e3 / np.where(n_d > 0, n_d, np.nan), np.nan)  # kHz->Hz
      # spec's Sec 4 validity window wants n_d >> nbar (coherent-dominated) on top of wsat > 3*Gamma_sat,
      # but a fixed multiple of nbar isn't robust: achieved n_d spans ~0.1 to ~80 across these datasets,
      # so any absolute threshold either wipes out otherwise-good datasets or admits clearly bad ones.
      # Adaptive version, used only for the K MEAN (not the diagnostics above): restrict to the upper
      # half (by n_d) of the already-resolved rows - favors the best-supported end of each dataset's own
      # range without a universal constant. Low-n_d rows still show in the K-vs-drive plot for inspection.
      valid_n = valid & (n_d > 0)
      valid_K = (valid_n & (n_d >= np.median(n_d[valid_n]))) if valid_n.sum() >= 4 else valid_n
      K_valid = K_row[valid_K]
      in_mean = valid_K.copy()
      if K_valid.size:  # robust outlier rejection: a stray near-zero n_d blows K up by orders of magnitude
          med = np.nanmedian(K_valid)
          mad = np.nanmedian(np.abs(K_valid - med)) * 1.4826 + 1e-30
          in_mean[valid_K] = np.abs(K_valid - med) < 10 * mad
          K_valid = K_valid[np.abs(K_valid - med) < 10 * mad]
      K_mean, K_std = (np.nanmean(K_valid), np.nanstd(K_valid)) if K_valid.size else (np.nan, np.nan)
      # how much does the hand-chosen wsat > f*|dw| threshold move the answer?  The quoted K_std is
      # the scatter of rows selected for being flat, so it cannot represent this.
      if opts.get("dw_valid"):
          print("  threshold sensitivity (K over rows with wsat > f*|dw|):")
          for f in (0, 1, 2, 3, 4, 5):
              v = resolved_G & (u_all > 0) & (wsat > f * abs(delta_omega_kHz)) & (n_d > 0)
              if v.sum():
                  kk = K_row[v]
                  print("     f=%d  n=%2d  K = %7.1f  (spread %.1f, min %.1f, max %.1f)"
                        % (f, v.sum(), np.nanmean(kk), np.nanstd(kk), np.nanmin(kk), np.nanmax(kk)))
      K_Tsys = K_mean * (T_hi - T_lo) / (2 * T_mid) if np.isfinite(K_mean) else np.nan
      # the wsat > f*|dw| threshold is a judgement, and K depends on it far more strongly than on the
      # within-plateau scatter; carry that spread as a systematic instead of quoting scatter alone
      K_sel = np.nan
      if opts.get("dw_valid"):
          ks = []
          for f in (2, 3, 4, 5):
              v = resolved_G & (u_all > 0) & (wsat > f * abs(delta_omega_kHz)) & (n_d > 0)
              if v.sum() >= 2:
                  ks.append(np.nanmean(K_row[v]))
          if len(ks) >= 2:
              K_sel = 0.5 * (max(ks) - min(ks))
      K_unc = np.sqrt(np.nansum([K_std ** 2, K_Tsys ** 2, 0.0 if np.isnan(K_sel) else K_sel ** 2]))
      if np.isfinite(K_sel):
          print("  uncertainty: scatter %.1f, T %.1f, threshold %.1f  ->  %.1f Hz"
                % (K_std, K_Tsys, K_sel, K_unc))

      R_meas = np.where((nsat == 2) & (Im > 0), Ip / np.where(Im > 0, Im, np.nan), np.nan)
      R_pred = consistency(u_meas, delta_omega_kHz)

      # every fitted row, numerically, with the reason it was or was not used: re-cutting the drive
      # window or a threshold is then arithmetic on this file, not a refit
      os.makedirs(ROWS, exist_ok=True)
      cols = ["drive_uV", "log10_drive", "wsat_kHz", "Gsat_kHz", "I_minus_fW", "I_plus_fW", "n_sidebands",
              "area_tone_fW", "sat_area_fW", "n_d", "u_kHz", "K_row_Hz", "R_meas", "R_pred",
              "Gsat_pinned", "smooth_ok", "resolved_G", "resolved_dw", "u_positive", "valid", "in_K_mean"]
      with open(os.path.join(ROWS, "rows_%s.csv" % label.replace(" ", "_")), "w", newline="") as fh:
          w = csv.writer(fh)
          w.writerow(["# %s  Gamma=%.4f kHz  dw=%.4f kHz  f0=%.6f MHz  Area_th=%.6g fW  nbar=%.4g"
                      % (label, Gamma_kHz, delta_omega_kHz, f0_MHz, Area_th_fW, nbar)])
          w.writerow(cols)
          for i in range(len(order)):
              w.writerow(["%d" % drv[i], "%.4f" % np.log10(drv[i]), "%.6g" % wsat[i], "%.6g" % Gsat[i],
                          "%.6g" % Im[i], "%.6g" % Ip[i], "%d" % nsat[i], "%.6g" % area_tone_fW[i],
                          "%.6g" % total_sat_area_fW[i], "%.6g" % n_d[i], "%.6g" % u_meas[i],
                          "%.6g" % K_row[i], "%.6g" % R_meas[i], "%.6g" % R_pred[i],
                          int(pinned[i]), int(smooth_ok[i]), int(resolved_G[i]), int(resolved_dw[i]),
                          int(u_all[i] > 0), int(valid[i]), int(in_mean[i])])

      A = (route_A_cubic(drv[valid].astype(float), wsat[valid], fF_MHz, Gamma_kHz) if valid.sum() >= 4
           else dict(ok=False))

      note = "possible bistability" if "8 v8" in label else ""
      if pinned.sum():
          note = (note + "; " if note else "") + "%d rows Gsat-pinned, excluded" % pinned.sum()
      summary.append(dict(label=label, group=group, T_mid_mK=T_mid * 1e3, T_lo_mK=T_lo * 1e3, T_hi_mK=T_hi * 1e3,
                           fF_MHz=fF_MHz, f0_MHz=f0_MHz, delta_omega_kHz=delta_omega_kHz, Gamma_kHz=Gamma_kHz,
                           K_hz=K_mean, K_unc_hz=K_unc, K_th_hz=K_th_hz, n_d_lo=np.nanmin(n_d[valid]) if valid.any() else np.nan,
                           n_d_hi=np.nanmax(n_d[valid]) if valid.any() else np.nan, mid_off_kHz=mid_off_kHz,
                           routeA_ok=A["ok"], note=note, **({"cal_s": s_cal} if CAL else {}), Area_sum_fW=Area_th_fW, Area_fit_fW=Area_fit_fW,
                           K_own_hz=K_mean / s_cal))

      print("  T=%.1f(+%.1f/-%.1f)mK  fF=%.6fMHz f0=%.6fMHz dw=%.3fkHz Gamma=%.3fkHz" %
            (T_mid * 1e3, (T_hi - T_mid) * 1e3, (T_mid - T_lo) * 1e3, fF_MHz, f0_MHz, delta_omega_kHz, Gamma_kHz))
      print("  K = %.4g +/- %.2g Hz   K_th(single-point) = %.4g Hz   n_d range [%.3g, %.3g]" %
            (K_mean, K_unc, K_th_hz, summary[-1]["n_d_lo"], summary[-1]["n_d_hi"]))
      print("  satellite midpoint offset from fF: %.4f kHz   Route A converged: %s   %s" % (mid_off_kHz, A["ok"], note))
      if A["ok"]:
          print("  Route A: gamma_det=%.4g kappa=%.4g delta_omega=%.4g kHz" % (A["gamma_det"], A["kappa"], A["delta_omega"]))
      area_spread = (np.nanmax(total_sat_area_fW[valid]) / np.nanmin(total_sat_area_fW[valid])
                     if valid.sum() > 1 else np.nan)
      print("  total satellite area max/min over valid rows (heating monitor, want ~1): %.3g" % area_spread)

      fig, axs = plt.subplots(2, 3, figsize=(16, 9))
      pm = drv >= opts.get("plot_drive_min", 0)          # display only: top-row cut, fits unchanged
      axs[0, 0].loglog(drv[pm], area_tone_fW[pm], ".")
      axs[0, 0].set_title("P_tone vs drive"); axs[0, 0].set_xlabel("drive (uV)"); axs[0, 0].set_ylabel("tone area (fW)")

      # three mutually exclusive classes, so no row is drawn twice and each marker means one thing.
      # The old legend called every wsat<3|dw| row excluded; that cut is only enforced where
      # dw_valid is set, so elsewhere those rows are used and were being drawn on top of themselves.
      # Why the grey ones go: u -> 0 as wsat -> |dw| while du/dwsat stays ~0.5, so the fractional
      # error on K diverges (\S Uncertainties).
      # both roots of the satellite inversion per row: K+ (hardening, blue) and K- = 4*dw/(3*n_d) - K+
      # (softening, red); only drive-independence separates them, so both are drawn and both stamped
      K_minus_row = np.where(n_d > 0, 4 * delta_omega_kHz * 1e3 / (3 * np.where(n_d > 0, n_d, np.nan)) - K_row, np.nan)
      series = [(valid, dict(marker="o", color="C0"), dict(marker="s", color="C3"), "valid"),
                (resolved_G & (u_all > 0) & ~valid, dict(marker="o", mfc="none", color="C0", alpha=0.5),
                 dict(marker="s", mfc="none", color="C3", alpha=0.5), "excluded: large error on K"),
                (resolved_G & ~(u_all > 0), dict(marker="x", color="0.4"), None, "no solution")]
      for m, kwp, kwm, lb in series:
          m = m & pm
          if m.any() and np.isfinite(K_row[m]).any():
              axs[0, 1].semilogx(drv[m], K_row[m], ls="none", label="K$^+$ " + lb if kwm else lb, **kwp)
              if kwm:
                  axs[0, 1].semilogx(drv[m], K_minus_row[m], ls="none", label="K$^-$ " + lb, **kwm)
      Km = np.nanmean(K_minus_row[in_mean]) if in_mean.any() else np.nan
      axs[0, 1].axhline(K_mean, ls="--", color="C0", lw=1)
      if np.isfinite(Km):
          axs[0, 1].axhline(Km, ls="--", color="C3", lw=1)
      axs[0, 1].axhline(0, color="0.7", lw=0.6)
      axs[0, 1].legend(fontsize=6.5, loc="lower left")
      axs[0, 1].set_title("K vs drive: hardening $K^+$ (blue), softening $K^-$ (red)", fontsize=10)
      axs[0, 1].set_xlabel("drive (uV)"); axs[0, 1].set_ylabel("K (Hz)")
      s_K = "K$^+$ = %s Hz\nK$^-$ = %s Hz" % (_kfmt(K_mean), _kfmt(Km))
      _stamp(axs[0, 1], s_K, avoid=(3,))      # lower left is the legend's

      pg = ~pinned & pm & (drv <= opts.get("plot_gsat_drive_max", np.inf))
      axs[0, 2].semilogx(drv[pg], Gsat[pg], "o")   # bound-pinned fits are not widths
      axs[0, 2].axhline(Gamma_kHz, ls="--", color="k", label="bare Gamma")
      axs[0, 2].legend(); axs[0, 2].set_title("Gamma_sat vs drive"); axs[0, 2].set_xlabel("drive (uV)"); axs[0, 2].set_ylabel("kHz")

      # sensor Coulomb peak with the sit position, cached by sitpos_fig.py
      cbf = os.path.join(CACHE, "cb_%s.npz" % label.replace(" ", "_"))
      if os.path.exists(cbf):
          z = np.load(cbf, allow_pickle=True)
          axs[1, 0].plot(z["v"], z["g"] * 1e6, lw=1.0)
          axs[1, 0].axvline(float(z["sit"]), color="r", ls="--", lw=1.2)
          axs[1, 0].plot(float(z["peak"]), float(z["gmax"]) * 1e6, "k.", ms=6)
          axs[1, 0].set_title("sensor Coulomb peak: sit %s peak at %.0f%% of max"
                              % (str(z["side"]), 100 * float(z["frac"])), fontsize=10)
          axs[1, 0].set_xlabel("V_ch06 (V)"); axs[1, 0].set_ylabel("G (uS)")
      else:
          axs[1, 0].text(0.5, 0.5, "no conductance sweep", ha="center", va="center",
                         transform=axs[1, 0].transAxes)
          axs[1, 0].set_title("sensor Coulomb peak", fontsize=10)

      df0_k = th["popt_scaled"][0]  # pivot-frame tone offset (kHz); xf (f0-relative) = xf_pivot - df0_k
      xf = (x_th * 1e6 - th["pivot"]) / 1e3 - df0_k
      ff = np.linspace(xf.min(), xf.max(), 4000)
      c1 = _kerr_scaled(ff + df0_k, *th["popt_scaled"])
      axs[1, 1].plot(xf, y_th * 1e15, ".", ms=2)
      axs[1, 1].plot(ff, c1, "-", label="quasistatic")
      axs[1, 1].set_title("thermal spectrum + Kerr fit"); axs[1, 1].set_xlabel("f - f0 (kHz)"); axs[1, 1].set_ylabel("fW/Hz")
      # Gamma alongside K_th here only: it is the width this lineshape was fitted with, so it belongs
      # with the one-parameter result.  The higher-order panel uses the same Gamma and does not repeat it.
      if DKOVER:                                   # same spectrum, window, weights and Gamma setting; f - f0 of the quasistatic fit
          _DKFLAG[0] = True
          td = fit_thermal_kerr_cached(label, x_th, y_th, eta_max=40.0, seeds=(-10, -5, -2.5, -1.5, -0.8, -0.3, 0.0, 0.3, 0.8,
                                       1.5, 2.5, 5, 10, 20, 30), **({"G_fix_kHz": gfix} if gfix else {}), **FKW)
          Kd = td["beta"] * h * td["f0"] / (kB * T_mid) * s_cal
          axs[1, 1].plot(ff, _kerr_scaled(ff + df0_k + (th["pivot"] - td["pivot"]) / 1e3, *td["popt_scaled"]), "-", color="C3",
                         label="Dykman-Krivoglaz: $K_{th}$ = %s Hz" % _kfmt(Kd))
          _DKFLAG[0] = False
          axs[1, 1].get_lines()[1].set_label("quasistatic: $K_{th}$ = %s Hz" % _kfmt(K_th_hz))
          axs[1, 1].legend(fontsize=9.5, loc="upper left" if Kd > 0 else "upper right", framealpha=0.85)   # on the floor side
          axs[1, 1].set_title("thermal spectrum + Kerr fit, $\\Gamma$ = %.0f Hz%s" % (
              Gamma_kHz * 1e3, " (fixed)" if gfix else " (QS), %.0f Hz (DK)" % td["Gamma"]), fontsize=11)
      else:
          _stamp(axs[1, 1], "K_th = %s Hz\n$\\Gamma$ = %.0f Hz" % (_kfmt(K_th_hz), Gamma_kHz * 1e3))

      # same spectrum with the higher-order shell centres f(eps) = f0 + G(eta1 eps + eta2 eps^2)
      hp = _higher_params().get(label)
      if hp:
          p2 = hp["popt2"]
          x2 = (x_th * 1e6 - hp["pivot"]) / 1e3 - p2[0]
          f2 = np.linspace(x2.min(), x2.max(), 4000)
          c2 = _kerr2_scaled(f2 + p2[0], *p2)
          axs[1, 2].plot(x2, y_th * 1e15, ".", ms=2)
          axs[1, 2].plot(f2, c2, "-", color="C3")
          axs[1, 2].set_title(r"thermal spectrum + higher-order fit: $\eta_1$=%.2f, $\eta_2$=%.2f" % (p2[2], p2[3]))
          k2 = hp.get("K2", float("nan")) * rT ** 2
          _stamp(axs[1, 2], "K$_1$ = %s Hz\nK$_2$ = %s Hz/n$^2$"
                 % (_kfmt(hp["kth2"] * rT), "%.2f" % k2 if abs(k2) < 10 else _kfmt(k2)))
      else:
          axs[1, 2].text(0.5, 0.5, "no higher-order fit", ha="center", va="center",
                         transform=axs[1, 2].transAxes)
          axs[1, 2].set_title("thermal spectrum + higher-order fit")
      axs[1, 2].set_xlabel("f - f0 (kHz)"); axs[1, 2].set_ylabel("fW/Hz")

      # both thermal panels span the fitted lineshape, not the whole sweep: the line is a few kHz
      # wide on a window of tens, so unzoomed the fit is invisible against the floor
      lo, hi = _curve_span(ff, c1)
      if hp:
          l2, h2 = _curve_span(f2, c2)
          lo, hi = min(lo, l2), max(hi, h2)
      # never show more than the window the fits were made over (higher_order.py uses 40*Gamma):
      # the 2-parameter form throws its high-eps shells far outside it, so beyond the window the
      # curve is extrapolation, not fit
      win = 40.0 * th["popt_scaled"][1]
      lo, hi = max(lo, -win), min(hi, win)
      for a, xd in ((axs[1, 1], xf), (axs[1, 2], x2 if hp else xf)):
          a.set_xlim(lo, hi)
          m = (xd >= lo) & (xd <= hi)
          if m.sum() > 5:
              yv = (y_th * 1e15)[m]
              pad = 0.08 * (yv.max() - yv.min() + 1e-12)
              a.set_ylim(yv.min() - pad, yv.max() + pad * (4.5 if DKOVER and a is axs[1, 1] else 1))   # dkover: room for the legend

      gtxt = ""
      if os.path.exists(cbf):
          gg = np.load(cbf, allow_pickle=True)["gates"]
          gtxt = "   gates ch01-07: " + ", ".join("%.5g" % v for v in gg)
      fig.suptitle("%s   group %s   T=%.0f mK, summed thermal area (v38)   f0=%.6f MHz   Gamma=%.3f kHz   "
                   "dw = fF-f0 = %+.3f kHz (%+.1f Gamma)\n%s%s"
                   % (label, group, T_mid * 1e3, f0_MHz, Gamma_kHz, delta_omega_kHz,
                      delta_omega_kHz / Gamma_kHz, gtxt.strip(),
                      "   K, K_th on the gate group's calibration: x%.3g" % s_cal if s_cal != 1 else ""), fontsize=16)
      fig.tight_layout(rect=(0, 0, 1, 0.945))
      fig.savefig(os.path.join(FIGS, "kerr_%s.png" % label.replace(" ", "_")), dpi=130)
      plt.close(fig)

  print("\n%-14s %2s %9s %10s %10s %8s %10s %10s %14s %10s" %
        ("dataset", "grp", "T(mK)", "fF(MHz)", "f0(MHz)", "dw(kHz)", "Gamma(kHz)", "K(Hz)", "K_th(Hz)", "note"))
  for s in summary:
      print("%-14s %2s %9.1f %10.5f %10.5f %8.3f %10.3f %9.3g\xb1%.2g %10.3g %14s" %
            (s["label"], s["group"], s["T_mid_mK"], s["fF_MHz"], s["f0_MHz"], s["delta_omega_kHz"], s["Gamma_kHz"],
             s["K_hz"], s["K_unc_hz"], s["K_th_hz"], s["note"]))

  if only:
      return summary
  p = os.path.join(os.path.dirname(ROWS), "kerr_summary.csv")       # next to its rowdata ("v32 t50": kerr_50mK/)
  with open(p, "w", newline="") as f:
      w = csv.DictWriter(f, fieldnames=list(summary[0].keys()))
      w.writeheader(); w.writerows(summary)
  print("\nwrote", p)

if __name__ == "__main__":
    import sys
    args = sys.argv[1:]
    ng = "nogamma" in args
    if "floor0" in args:
        FKW["floor_min"] = 0.0
        args = [a for a in args if a != "floor0"]
    if "t50" in args and V32:
        T_MIN, FIGS = 0.05, os.path.join(SQ, "kerr_50mK"); ROWS = os.path.join(FIGS, "rowdata")
    args = [a for a in args if a not in ("nogamma", "t50", "v32", "v33", "t200", "dk", "dkover")]
    if FILT:                                     # readout-filter reanalysis: outputs in <HERE>/out_filter/<FILT>/
        FIGS = os.path.join(HERE, "out_filter", FILT); ROWS = os.path.join(FIGS, "rowdata")
    run_all(args or None, no_gamma_sub=ng)
