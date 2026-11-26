# -*- coding: utf-8 -*-
"""Duffing/Kerr K from directly driven foldover spectra (backbone), calibrated against the
adjacent undriven thermal PSD.  Independent cross-check of the satellite route in kerr_fit.py.

Chain:  demod2 (RLC mixdown, tc~6 ms) gives the coherent response amplitude V_r [V] vs drive freq.
        The undriven thermal PSD (same input, demod3 -> FFT, W/Hz via V^2/(50*rbw)) gives the
        thermal mean square in the SAME detector units:  <v^2>_th = 50 * Area_th.
        Equipartition ->  n_d = (V_pk^2 / <v^2>_th) * (nbar + 1/2).
        Backbone      ->  f_pk = f0 + K * n_d, i.e. K = c * <v^2>_th / (nbar+1/2)
                          with c the slope of a straight-line fit of f_pk against V_pk^2.
"""
import os, re, json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import constants as const
import qcodes as qc

from kerr_fit import fit_thermal_kerr, load_psd, temp_range_K, ROOT, FIGS, _kerr_scaled

kB, h = const.k, const.h
HERE = os.path.dirname(os.path.abspath(__file__))
_db = lambda n: os.path.join(ROOT, "CD12_B5_F4%s.db" % n)

# label, db, drive run ids, thermal id, background id, memo counterpart (tag, K_driven, K_th) or None
DATASETS = [
    ("A v11 3034", _db("v11"), range(3034, 3082), 3030, 3032, ("memo #10", 74.0, -74.0)),
    ("B v8 1160",  _db("v8"),  range(1160, 1170), 1156, 1158, ("memo #7", 101.0, 9.1)),
    ("C v9 758",   _db("v9"),  range(758, 770),    747,  749,  None),
    ("D v9 376",   _db("v9"),  range(376, 417),    508,  510,  None),
    ("E v9 83",    _db("v9"),  range(83, 94),      307,  309,  None),
    ("F v8 460",   _db("v8"),  range(460, 481),    563,  565,  None),
    ("G v8 1297",  _db("v8"),  range(1297, 1308), 1463, 1465,  None),
    ("H v8 67",    _db("v8"),  range(67, 76),       77,   79,  None),
    ("J v8 1862",  _db("v8"),  range(1862, 1885), 1972, 1974,  None),
    # base-temperature group A (33-43 mK).  No off-mode background runs exist in these databases,
    # so bg_id is None and the thermal fit's floor absorbs the baseline (see thermal()).
    ("K v1 509",   _db(""),    range(509, 516),    517, None,  None),
    ("L v1 403",   _db(""),    range(403, 409),    410, None,  None),
    ("M v1 268",   _db(""),    range(268, 281),    319, None,  None),
    ("N v1 233",   _db(""),    range(233, 258),    319, None,  None),
    ("O v1 379",   _db(""),    range(379, 386),    355, None,  None),
    ("P v4 1",     _db("v4_compacted"), range(1, 7), 16, None,  None),
]

_amp = re.compile(r"simple_mech__([0-9.]+)mV")


def load_drive(rid):
    """complex demod response vs drive frequency; None if the run is not a usable freq sweep"""
    ds = qc.load_by_id(rid)
    m = _amp.search(ds.exp_name)
    p = ds.get_parameter_data()
    if not m or "V_r" not in p:
        return None
    k = [c for c in p["V_r"] if c != "V_r"][0]
    f = np.asarray(p["V_r"][k]).ravel()
    v = np.asarray(p["V_r"]["V_r"]).ravel()
    ph = np.asarray(p["Phase"]["Phase"]).ravel()
    if len(f) < 200:
        return None
    i = np.argsort(f)
    return dict(rid=rid, amp=float(m.group(1)), f=f[i], c=v[i] * np.exp(1j * ph[i]), ts=ds.run_timestamp_raw)


def peak(d, edge=0.15, smooth=9):
    """complex off-resonance background subtraction, then smoothed |.| maximum"""
    f, c = d["f"], d["c"]
    m = f < f.min() + edge * (f.max() - f.min())
    c = c - np.median(c[m].real) - 1j * np.median(c[m].imag)
    rs = np.convolve(np.abs(c), np.ones(smooth) / smooth, mode="same")
    i = int(np.argmax(rs))
    noise = float(np.std(np.abs(c)[m]))
    return f[i], rs[i], f, rs, rs[i] / noise if noise > 0 else np.inf


def thermal(db, th_id, bg_id):
    """bg_id=None: no off-mode background run exists (v1-v5), so the fit's own floor parameter
    absorbs the baseline instead -- fine for a narrow peak, but it cannot remove baseline structure"""
    qc.config["core"]["db_location"] = db
    x_th, y_th, ds = load_psd(th_id)
    if bg_id is None:
        x, y = x_th, y_th
    else:
        x_bg, y_bg, _ = load_psd(bg_id)
        n = min(len(y_th), len(y_bg))
        x, y = x_th[:n], y_th[:n] - y_bg[:n]
    r = fit_thermal_kerr(x, y)
    r["x"], r["y"], r["ts"] = x, y, ds.run_timestamp_raw
    r["df_bin"] = float(np.median(np.diff(x))) * 1e6
    try:
        r["rbw"] = float(qc.load_by_id(th_id - 1).metadata.get("rbw", np.nan))
    except Exception:
        r["rbw"] = np.nan
    r["avg_num"] = r["df_bin"] / r["rbw"]
    off = np.abs(x * 1e6 - r["f0"]) > 20 * r["Gamma"]
    if off.sum() < 20:                       # window too narrow for a 20*Gamma sideband
        off = np.abs(x * 1e6 - r["f0"]) > 4 * r["Gamma"]
    r["snr"] = (y.max() - np.median(y[off])) / np.std(y[off]) if off.sum() > 5 else np.nan
    return r


def lowdrive_fwhm(rows, pk, edge=0.15):
    """FWHM of the weakest-drive trace, on the (unambiguous) drive-frequency axis -- a check that
    the FFT frequency axis of the thermal spectrum (bin width from rbw) is scaled correctly."""
    i = int(np.argmin([r["amp"] for r in rows]))
    f, r = pk[i][2], pk[i][3]
    j = int(np.argmax(r))
    half = 0.5 * (r[j] + np.median(r[f < f.min() + edge * (f.max() - f.min())]))
    a = np.where(r[:j] < half)[0]
    b = np.where(r[j:] < half)[0]
    if not len(a) or not len(b):
        return np.nan
    return float(f[j + b[0]] - f[a[-1]])


def _lin(u, y):
    """y = a + b*u with errors; u pre-scaled for conditioning"""
    A = np.vstack([np.ones_like(u), u]).T
    (a, b), *_ = np.linalg.lstsq(A, y, rcond=None)
    r = y - A @ [a, b]
    cov = np.linalg.inv(A.T @ A) * (r @ r) / max(len(y) - 2, 1)
    ss = np.sum((y - y.mean()) ** 2)
    return a, b, np.sqrt(cov[1, 1]), 1 - (r @ r) / ss if ss > 0 else np.nan


def fit_backbone(fpk, Rpk, ts, r2_min=0.97, kmin=5):
    """f_pk = f0 + c*V_pk^2 on the largest low-amplitude subset that still satisfies it (R^2>r2_min).
    Rows above that cut are where the charge-sensing transduction no longer tracks displacement."""
    o = np.argsort(Rpk)
    u = (Rpk[o] * 1e6) ** 2                       # uV^2, keeps the normal equations well conditioned
    y = fpk[o]
    kbest, ok_any = min(kmin, len(u)), False
    for k in range(min(kmin, len(u)), len(u) + 1):
        if _lin(u[:k], y[:k])[3] > r2_min:
            kbest, ok_any = k, True
    if kbest < kmin:                 # with <kmin rows a straight line is not constrained: 2 points
        ok_any = False               # give R^2=1 by construction, which is not evidence of anything
    a, b, be, r2 = _lin(u[:kbest], y[:kbest])
    f0, c, c_err = a, b * 1e12, be * 1e12         # back to Hz / V^2
    t = (ts[o] - ts.min()) / 3600.
    A2 = np.vstack([np.ones(kbest), u[:kbest], t[:kbest]]).T
    (_, cd, drift), *_ = np.linalg.lstsq(A2, y[:kbest], rcond=None)
    d = y[:kbest] - f0
    ok = d > 0.05 * d.max()
    p = np.polyfit(np.log(Rpk[o][:kbest][ok]), np.log(d[ok]), 1)[0] if ok.sum() > 3 else np.nan
    return dict(f0=f0, c=c, c_err=c_err, r2=r2, n_used=kbest, ok=ok_any, V_cut=np.sqrt(u[kbest - 1]) * 1e-6,
                c_drift=cd * 1e12, drift_Hz_per_h=drift, p_law=p)


def run(label, db, ids, th_id, bg_id, memo, plot=True, snr_min=6.0):
    qc.config["core"]["db_location"] = db
    rows = [r for r in (load_drive(i) for i in ids) if r]
    pk = [peak(r) for r in rows]
    keep = [j for j, p in enumerate(pk) if p[4] > snr_min]
    rows, pk = [rows[j] for j in keep], [pk[j] for j in keep]
    amp = np.array([r["amp"] for r in rows])
    ts = np.array([r["ts"] for r in rows], float)
    fpk = np.array([p[0] for p in pk])
    Rpk = np.array([p[1] for p in pk])
    o = np.argsort(amp)
    amp, ts, fpk, Rpk = amp[o], ts[o], fpk[o], Rpk[o]
    rows, pk = [rows[i] for i in o], [pk[i] for i in o]

    th = thermal(db, th_id, bg_id)
    lo, hi = temp_range_K(th["ts"])
    T = 0.5 * (lo + hi)
    nbar = 1.0 / np.expm1(h * th["f0"] / (kB * T))
    # the fridge log gives only a daily min/max; on days where that range is wide the mean is a poor
    # estimate, so carry K at both ends (K ~ 1/(nbar+1/2)) as an explicit systematic
    nb_lo = 1.0 / np.expm1(h * th["f0"] / (kB * lo))
    nb_hi = 1.0 / np.expm1(h * th["f0"] / (kB * hi))
    v2 = 50.0 * th["area_W"]

    bb = fit_backbone(fpk, Rpk, ts)
    nd = Rpk ** 2 / v2 * (nbar + 0.5)
    used = Rpk <= bb["V_cut"] * 1.000001
    # the thermal reference must be the same mode: its f0 has to lie inside the driven sweep window
    fwin = (min(r["f"].min() for r in rows), max(r["f"].max() for r in rows))
    same_mode = fwin[0] <= th["f0"] <= fwin[1]
    bb["ok"] = bb["ok"] and same_mode
    s = v2 / (nbar + 0.5)
    out = dict(label=label, th_id=th_id, bg_id=bg_id, n=len(rows), n_used=bb["n_used"], r2=bb["r2"], ok=bb["ok"],
               T=T, T_lo=lo, T_hi=hi, fwhm_lowdrive=lowdrive_fwhm(rows, pk), same_mode=same_mode,
               f_win_lo=fwin[0], f_win_hi=fwin[1],
               f0_th=th["f0"], Gamma=th["Gamma"], area_W=th["area_W"], eta=th["eta"], th_snr=th["snr"],
               rbw=th["rbw"], avg_num=th["avg_num"], df_bin=th["df_bin"],
               nbar=nbar, v2_th=v2, v_rms_th=np.sqrt(v2),
               f0_bb=bb["f0"], c=bb["c"], p_law=bb["p_law"], drift_Hz_per_h=bb["drift_Hz_per_h"],
               K=bb["c"] * s, K_err=bb["c_err"] * s, K_drift=bb["c_drift"] * s,
               K_Tlo=bb["c"] * v2 / (nb_lo + 0.5), K_Thi=bb["c"] * v2 / (nb_hi + 0.5),
               nd_min=nd[used].min(), nd_max=nd[used].max(), amp_min=amp.min(), amp_max=amp.max(),
               amp_cut=amp[used].max(), df_max=(fpk[used] - bb["f0"]).max(), memo=memo)
    if plot:
        _plot(label, rows, pk, amp, fpk, Rpk, nd, (fpk - bb["f0"]) / nd, th, out, used)
    return out, dict(amp=amp, fpk=fpk, Rpk=Rpk, nd=nd, Krow=(fpk - bb["f0"]) / nd, ts=ts, used=used)


def _plot(label, rows, pk, amp, fpk, Rpk, nd, Krow, th, out, used):
    fig, ax = plt.subplots(2, 3, figsize=(16, 8))
    cm = plt.cm.viridis(np.linspace(0, 1, len(rows)))
    for c, p in zip(cm, pk):
        ax[0, 0].plot(p[2] / 1e6, p[3] * 1e6, color=c, lw=.6)
    ax[0, 0].plot(fpk / 1e6, Rpk * 1e6, "r.-", ms=4, lw=.8)
    ax[0, 0].set_xlabel("drive freq (MHz)")
    ax[0, 0].set_ylabel("|V_r| (uV)")
    ax[0, 0].set_title("%s  foldover traces + backbone" % label)

    ax[0, 1].plot((Rpk[used] * 1e6) ** 2, fpk[used] / 1e6, "o", ms=4, label="used")
    ax[0, 1].plot((Rpk[~used] * 1e6) ** 2, fpk[~used] / 1e6, "x", ms=5, color="0.6", label="excluded")
    xx = np.linspace(0, (Rpk.max() * 1e6) ** 2, 50)
    ax[0, 1].plot(xx, (out["f0_bb"] + out["c"] * xx * 1e-12) / 1e6, "r-", lw=1)
    ax[0, 1].axhline(out["f0_th"] / 1e6, color="g", ls="--", lw=1, label="thermal f0")
    ax[0, 1].set_xlabel("V_pk^2 (uV^2)")
    ax[0, 1].set_ylabel("f_pk (MHz)")
    ax[0, 1].legend(fontsize=8)
    ax[0, 1].set_title("backbone fit, p=%.2f" % out["p_law"])

    ax[0, 2].loglog(amp, Rpk * 1e6, "o-", ms=4)
    ax[0, 2].set_xlabel("drive at instrument (mV)")
    ax[0, 2].set_ylabel("V_pk (uV)")
    ax[0, 2].set_title("response vs drive")

    ax[1, 0].semilogx(nd[used], Krow[used], "o", ms=4)
    ax[1, 0].semilogx(nd[~used], Krow[~used], "x", ms=5, color="0.6")
    ax[1, 0].axhline(out["K"], color="r", lw=1, label="K=%.3g Hz" % out["K"])
    if out["memo"]:
        ax[1, 0].axhline(out["memo"][1], color="k", ls=":", lw=1,
                         label="%s: %.3g Hz" % (out["memo"][0], out["memo"][1]))
        ax[1, 0].axhline(out["memo"][1] / out["avg_num"], color="m", ls="--", lw=1,
                         label="memo/avg_num=%.3g" % (out["memo"][1] / out["avg_num"]))
    ax[1, 0].set_xlabel("n_d (phonons)")
    ax[1, 0].set_ylabel("K per row (Hz)")
    ax[1, 0].legend(fontsize=7)
    ax[1, 0].set_ylim(-2 * abs(out["K"]) - 1, 4 * abs(out["K"]) + 1)

    ax[1, 1].loglog(nd, np.clip(fpk - out["f0_bb"], 1e-3, None), "o", ms=4)
    ax[1, 1].loglog(nd, out["K"] * nd, "r-", lw=1)
    ax[1, 1].set_xlabel("n_d")
    ax[1, 1].set_ylabel("f_pk - f0 (Hz)")

    ax[1, 2].plot(th["x"], th["y"] * 1e15, lw=.6)
    ax[1, 2].plot(th["x"], _kerr_scaled((th["x"] * 1e6 - th["pivot"]) / 1e3, *th["popt_scaled"]), "r-", lw=1)
    ax[1, 2].set_xlabel("f (MHz)")
    ax[1, 2].set_ylabel("PSD (fW/Hz)")
    ax[1, 2].set_title("thermal %s - bg %s;  Gamma=%.0f Hz, area=%.3g W"
                       % (out["th_id"], out["bg_id"], out["Gamma"], out["area_W"]), fontsize=9)
    plt.tight_layout()
    plt.savefig(os.path.join(FIGS, "foldover_%s.png" % label.replace(" ", "_")), dpi=110)
    plt.close(fig)


def main(only=None):
    res, per = [], {}
    for d in DATASETS:
        if only and d[0].split()[0] not in only:
            continue
        try:
            o, p = run(*d)
        except Exception as e:
            print("FAILED", d[0], repr(e))
            continue
        res.append(o)
        per[d[0]] = {k: np.asarray(v).tolist() for k, v in p.items()}
        print("\n=== %s ===" % o["label"])
        print("  thermal %s-bg%s: f0=%.6f MHz  Gamma=%.0f Hz  area=%.4g W  eta=%.2f  T=%.1f mK  nbar=%.1f"
              % (o["th_id"], o["bg_id"], o["f0_th"] / 1e6, o["Gamma"], o["area_W"], o["eta"], o["T"] * 1e3, o["nbar"]))
        print("  rbw=%.4f Hz  bin=%.3f Hz  avg_num=%.2f   <v^2>_th=%.4g V^2 (v_rms=%.3g V)"
              % (o["rbw"], o["df_bin"], o["avg_num"], o["v2_th"], o["v_rms_th"]))
        print("  %d drives %.3g-%.3g mV; %d used (<=%.3g mV, R2=%.4f)  f0_backbone=%.6f MHz (%+.1f kHz vs thermal)  p=%.2f"
              % (o["n"], o["amp_min"], o["amp_max"], o["n_used"], o["amp_cut"], o["r2"],
                 o["f0_bb"] / 1e6, (o["f0_bb"] - o["f0_th"]) / 1e3, o["p_law"]))
        print("  thermal SNR=%.0f;  FWHM(low drive)=%.0f Hz vs 2*Gamma_th=%.0f Hz (axis check)"
              % (o["th_snr"], o["fwhm_lowdrive"], 2 * o["Gamma"]))
        print("  n_d = %.4g .. %.4g phonons   max shift %.1f kHz" % (o["nd_min"], o["nd_max"], o["df_max"] / 1e3))
        print("  K = %.4g +- %.2g Hz/phonon   (drift term: %.4g;  T range %.0f-%.0f mK -> K = %.4g-%.4g)%s"
              % (o["K"], o["K_err"], o["K_drift"], o["T_lo"] * 1e3, o["T_hi"] * 1e3, o["K_Thi"], o["K_Tlo"],
                 "" if o["ok"] else ("   *** REJECT: thermal f0 outside the driven window (%.3f-%.3f MHz) ***"
                                     % (o["f_win_lo"] / 1e6, o["f_win_hi"] / 1e6) if not o["same_mode"]
                                     else "   *** REJECT: no valid V^2 range ***")))
        if o["memo"]:
            print("  memo %s: K_driven=%.3g Hz -> /avg_num = %.3g Hz   (ratio memo/foldover = %.1f)"
                  % (o["memo"][0], o["memo"][1], o["memo"][1] / o["avg_num"], o["memo"][1] / o["K"]))
    if only:
        return res
    json.dump(res, open(os.path.join(HERE, "foldover_summary.json"), "w"), indent=1, default=float)
    json.dump(per, open(os.path.join(HERE, "foldover_rows.json"), "w"), indent=1)
    cols = ["label", "th_id", "bg_id", "n", "T", "f0_th", "Gamma", "area_W", "eta", "rbw", "avg_num",
            "nbar", "v_rms_th", "f0_bb", "p_law", "nd_min", "nd_max", "df_max", "K", "K_err", "K_drift", "K_Tlo", "K_Thi", "T_lo", "T_hi"]
    with open(os.path.join(HERE, "foldover_summary.csv"), "w") as fh:
        fh.write(",".join(cols) + "\n")
        for o in res:
            fh.write(",".join("%s" % o[c] for c in cols) + "\n")
    return res


if __name__ == "__main__":
    import sys
    main(sys.argv[1:] or None)
