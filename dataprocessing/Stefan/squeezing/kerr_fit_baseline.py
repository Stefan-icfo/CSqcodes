# -*- coding: utf-8 -*-
"""Kerr/Duffing extraction from driven satellite spectra (see kerr_fit_spec_driven_and_thermal.md).
Stage 0: fit each dataset's own thermal spectrum (Kerr-broadened lineshape, adapted from
dataprocessing/Julie/mech_motion_figures.py) -> omega0, bare Gamma, K_th.
Stage 1: locate the drive tone, ridge-track a simultaneous tone+2-satellite fit from high to low drive.
Stage 2: Route B (calibration-free-in-shape K via thermal equipartition), Route A (cubic cross-check),
consistency battery (R vs R_pred, Gamma_sat flatness, satellite-area flatness).
All frequency-like quantities are kept in LINEAR Hz/kHz (never angular) - K/2pi, n_d etc. then fall
out directly in the units the spec reports, using h (not hbar) wherever hbar*omega would appear.
"""
import os, re, datetime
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
TEMP_LOG = os.path.join(HERE, "..", "..", "..", "minmaxtemp_triton2_CD12_B5_F4.txt")

_db = lambda n: os.path.join(ROOT, "CD12_B5_F4%s.db" % n)
V2, V4, V5, V8, V11 = map(_db, ("v2", "v4_compacted", "v5", "v8", "v11"))

# (label, db, bg, drive ids, thermal run, gate group)
DATASETS = [
    ("1 v2 951",   V2,  1187, range(951, 1026, 2),  1185, "A"),
    ("3 v4 29",    V4,   119, range(29, 116, 2),      117, "A"),
    ("4 v4 152",   V4,   119, range(152, 225, 2),     117, "A"),
    ("5 v5 4",     V5,   156, range(4, 65, 2),        154, "A"),
    ("6 v5 66",    V5,   156, range(66, 153, 2),      154, "A"),
    ("7 v8 1074",  V8,  1158, range(1074, 1155, 2),  1156, "B"),
    ("8 v8 1381",  V8,  1465, range(1381, 1462, 2),  1463, "C"),
    ("9 v8 1708",  V8,  1792, range(1708, 1789, 2),  1790, "C"),
    ("10 v11 2948",V11, 3032, range(2948, 3029, 2),  3030, "D"),
]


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


def _kerr_scaled(df_kHz, df0, G_kHz, eta, A_fWkHz, floor_fW):
    beta_kHz = eta * G_kHz
    d = df_kHz[:, None] - (df0 + beta_kHz * _EPS_GRID)[None, :]
    lor = (G_kHz / np.pi) / (d * d + G_kHz * G_kHz)
    return floor_fW + A_fWkHz * np.trapz(_W_EPS[None, :] * lor, _EPS_GRID, axis=1)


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


def fit_thermal_kerr(freq_MHz, psd_WHz, n_fwhm=40, peak_weight=3.0, eta_max=15.0):
    pivot = float(np.median(freq_MHz)) * 1e6
    df_kHz = (freq_MHz * 1e6 - pivot) / 1e3
    psd_fw = psd_WHz * 1e15
    span = df_kHz[-1] - df_kHz[0]

    df0_g, G_g, A_g, fl_g = _guesses(df_kHz, psd_fw)
    m1 = np.abs(df_kHz - df0_g) < n_fwhm * G_g
    if m1.sum() < 20:
        m1 = np.ones_like(df_kHz, bool)
    fl_pad = abs(fl_g) * 5 + 1  # background-subtracted floor can be slightly negative from noise
    lo = [df0_g - 0.5 * span, G_g * 0.05, 0.0, -fl_pad]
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
    lo2 = [df0_0 - 0.3 * span, G_0 * 0.25, -eta_max, A_0 * 0.1, -fl_pad2]
    hi2 = [df0_0 + 0.3 * span, G_0 * 4.0, eta_max, A_0 * 10.0, fl_pad2]

    best = dict(popt=None, rss=np.inf)
    for eta0 in (-10, -5, -2.5, -1.5, -0.8, -0.3, 0.0, 0.3, 0.8, 1.5, 2.5, 5, 10):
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


def ridge_track(x_MHz, spec_WHz, drives, fF_MHz, gtone_kHz, Gamma_bare_kHz, y_th_fW=None):
    df_kHz = (x_MHz - fF_MHz) * 1e3
    span = df_kHz[-1] - df_kHz[0]
    dbin_kHz = abs(df_kHz[1] - df_kHz[0])
    min_win = max(30 * gtone_kHz, 30 * dbin_kHz)
    model = stage1_model(gtone_kHz)
    order = np.argsort(drives)[::-1]  # high drive first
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
        win = min(win, span * 0.5)
        m = np.abs(df_kHz) < win
        if m.sum() < 20:
            m = np.ones_like(df_kHz, bool)
        lo = [max(gtone_kHz * 0.3, 1e-6), Gamma_bare_kHz * 0.1, 0, 0, 0, -np.inf]
        hi = [win, Gamma_bare_kHz * 20 + gtone_kHz * 20, np.inf, np.inf, np.inf, np.inf]
        p0c = np.clip(p0, lo, [b if np.isfinite(b) else 1e30 for b in hi])
        try:
            popt, pcov = curve_fit(model, df_kHz[m], row_fw[m], p0=p0c, bounds=(lo, hi), maxfev=40000)
        except (RuntimeError, ValueError):
            continue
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
        rows[k] = np.append(popt, tone_direct_fW)
        prev = popt
    return rows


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
def run_all():
  os.makedirs(FIGS, exist_ok=True)
  summary = []

  for label, db, bg, ids, thermal_id, group in DATASETS:
      tag = re.search(r"F4(v\w+?)(?:\.db)?$", db).group(1)
      print("=== %s (bg %d, thermal %d) ===" % (label, bg, thermal_id))
      x, spec, drives, x_th, y_th, th_ts = cached(os.path.basename(db)[:-3], db, bg, ids, thermal_id)

      T_lo, T_hi = temp_range_K(th_ts)
      T_mid = 0.5 * (T_lo + T_hi)

      th = fit_thermal_kerr(x_th, y_th)
      f0_MHz, Gamma_kHz = th["f0"] / 1e6, th["Gamma"] / 1e3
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

      rows = ridge_track(x, spec, drives, fF_MHz, gtone_kHz, Gamma_kHz, y_th_fW)
      mid_off_kHz = symmetry_check(x, spec, drives, fF_MHz, gtone_kHz, Gamma_kHz)

      order = sorted(rows.keys())
      wsat = np.array([rows[k][0] for k in order])
      Gsat = np.array([rows[k][1] for k in order])
      Im = np.array([rows[k][2] for k in order])
      Ip = np.array([rows[k][3] for k in order])
      area_tone_fW = np.array([rows[k][6] for k in order])  # direct few-bin measurement, not Lorentzian-fit area
      drv = drives[order]

      # Im/Ip are peak heights (my _lor convention); true area = pi*peak*HWHM*1000 (kHz->Hz integration, see plan)
      total_sat_area_fW = np.pi * (Im + Ip) * Gsat * 1e3
      Area_th_fW = th["area_W"] * 1e15
      # n_d = energy ratio (Area_tone/Area_th, gain cancels) x thermal energy in phonon units (nbar+0.5).
      # NOT /kB*T_mid - that's a different quantity and was a bug here (~5-24x too-large K).
      n_d = (area_tone_fW / Area_th_fW) * (nbar + 0.5)
      # Gsat pinned at its own lower bound (ridge_track: Gamma_bare_kHz*0.1) means the optimizer wanted
      # an even narrower width and got stopped by the wall - not a real fit, and it inflates K since a
      # too-small Gsat masquerades as a well-resolved satellite. Exclude these rows outright.
      pinned = Gsat < Gamma_kHz * 0.15
      valid = (wsat > 3 * Gsat) & ~pinned  # resolved-satellite rows: used for Route A, plots, area/offset diagnostics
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
      if K_valid.size:  # robust outlier rejection: a stray near-zero n_d blows K up by orders of magnitude
          med = np.nanmedian(K_valid)
          mad = np.nanmedian(np.abs(K_valid - med)) * 1.4826 + 1e-30
          K_valid = K_valid[np.abs(K_valid - med) < 10 * mad]
      K_mean, K_std = (np.nanmean(K_valid), np.nanstd(K_valid)) if K_valid.size else (np.nan, np.nan)
      K_Tsys = K_mean * (T_hi - T_lo) / (2 * T_mid) if np.isfinite(K_mean) else np.nan
      K_unc = np.hypot(K_std, K_Tsys)

      R_meas = np.where(Im > 0, Ip / Im, np.nan)
      R_pred = consistency(u_meas, delta_omega_kHz)

      A = (route_A_cubic(drv[valid].astype(float), wsat[valid], fF_MHz, Gamma_kHz) if valid.sum() >= 4
           else dict(ok=False))

      note = "possible bistability" if "8 v8" in label else ""
      if pinned.sum():
          note = (note + "; " if note else "") + "%d rows Gsat-pinned, excluded" % pinned.sum()
      summary.append(dict(label=label, group=group, T_mid_mK=T_mid * 1e3, T_lo_mK=T_lo * 1e3, T_hi_mK=T_hi * 1e3,
                           fF_MHz=fF_MHz, f0_MHz=f0_MHz, delta_omega_kHz=delta_omega_kHz, Gamma_kHz=Gamma_kHz,
                           K_hz=K_mean, K_unc_hz=K_unc, K_th_hz=K_th_hz, n_d_lo=np.nanmin(n_d[valid]) if valid.any() else np.nan,
                           n_d_hi=np.nanmax(n_d[valid]) if valid.any() else np.nan, mid_off_kHz=mid_off_kHz,
                           routeA_ok=A["ok"], note=note))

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
      ctr = fF_MHz
      axs[0, 0].imshow(spec, aspect="auto", origin="lower", cmap="plasma", vmin=0, vmax=np.percentile(spec, 99.5),
                        extent=[(x[0] - ctr) * 1e3, (x[-1] - ctr) * 1e3, np.log10(drives.min()), np.log10(drives.max())])
      axs[0, 0].plot(-wsat, np.log10(drv), ".", ms=3, color="cyan")
      axs[0, 0].plot(wsat, np.log10(drv), ".", ms=3, color="lime")
      axs[0, 0].set_title("%s heatmap + ridge" % label); axs[0, 0].set_xlabel("f - fF (kHz)"); axs[0, 0].set_ylabel("log10(drive uV)")

      axs[0, 1].loglog(drv, area_tone_fW, ".")
      axs[0, 1].set_title("P_tone vs drive"); axs[0, 1].set_xlabel("drive (uV)"); axs[0, 1].set_ylabel("tone area (fW)")

      axs[0, 2].semilogx(drv[valid], K_row[valid], "o")
      axs[0, 2].axhline(K_mean, ls="--", color="k")
      axs[0, 2].set_title("K vs drive (should be flat)"); axs[0, 2].set_xlabel("drive (uV)"); axs[0, 2].set_ylabel("K (Hz)")

      axs[1, 0].semilogx(drv, R_meas, "o", label="measured")
      axs[1, 0].semilogx(drv, R_pred, "-", label="predicted")
      axs[1, 0].legend(); axs[1, 0].set_title("R = I+/I-"); axs[1, 0].set_xlabel("drive (uV)")

      axs[1, 1].semilogx(drv, Gsat, "o")
      axs[1, 1].axhline(Gamma_kHz, ls="--", color="k", label="bare Gamma")
      axs[1, 1].legend(); axs[1, 1].set_title("Gamma_sat vs drive"); axs[1, 1].set_xlabel("drive (uV)"); axs[1, 1].set_ylabel("kHz")

      df0_k = th["popt_scaled"][0]  # pivot-frame tone offset (kHz); xf (f0-relative) = xf_pivot - df0_k
      xf = (x_th * 1e6 - th["pivot"]) / 1e3 - df0_k
      axs[1, 2].plot(xf, y_th * 1e15, ".", ms=2)
      ff = np.linspace(xf.min(), xf.max(), 2000)
      axs[1, 2].plot(ff, _kerr_scaled(ff + df0_k, *th["popt_scaled"]), "-")
      axs[1, 2].set_title("thermal spectrum + Kerr fit"); axs[1, 2].set_xlabel("f - f0 (kHz)"); axs[1, 2].set_ylabel("fW/Hz")

      fig.suptitle("%s  group %s  T=%.0fmK" % (label, group, T_mid * 1e3))
      fig.tight_layout()
      fig.savefig(os.path.join(FIGS, "kerr_%s.png" % label.replace(" ", "_")), dpi=130)
      plt.close(fig)

  print("\n%-14s %2s %9s %10s %10s %8s %10s %10s %14s %10s" %
        ("dataset", "grp", "T(mK)", "fF(MHz)", "f0(MHz)", "dw(kHz)", "Gamma(kHz)", "K(Hz)", "K_th(Hz)", "note"))
  for s in summary:
      print("%-14s %2s %9.1f %10.5f %10.5f %8.3f %10.3f %9.3g\xb1%.2g %10.3g %14s" %
            (s["label"], s["group"], s["T_mid_mK"], s["fF_MHz"], s["f0_MHz"], s["delta_omega_kHz"], s["Gamma_kHz"],
             s["K_hz"], s["K_unc_hz"], s["K_th_hz"], s["note"]))

  import csv
  with open(os.path.join(HERE, "kerr_summary.csv"), "w", newline="") as f:
      w = csv.DictWriter(f, fieldnames=list(summary[0].keys()))
      w.writeheader(); w.writerows(summary)
  print("\nwrote", os.path.join(HERE, "kerr_summary.csv"))

if __name__ == "__main__":
    run_all()
