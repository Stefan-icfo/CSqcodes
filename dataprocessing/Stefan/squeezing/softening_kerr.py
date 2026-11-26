# -*- coding: utf-8 -*-
"""K from the softening (sit-position) sweeps: at fixed drive, stepping the CS gate across the
Coulomb peak changes the transduction, hence n_d, while the thermal sweep over the SAME gate
positions supplies the calibration at each point.  Fitting  f_pk(gcs) - f0_th(gcs) = a + K*n_d(gcs)
gives K from the slope, so a constant frequency offset between the two blocks (drift between them)
drops out.  Companion to foldover_fit.py.
"""
import os, re, json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import constants as const
import qcodes as qc

from kerr_fit import load_psd, temp_range_K, ROOT, FIGS, _lorentz_scaled, _guesses
from scipy.optimize import curve_fit
from foldover_fit import peak, load_drive, _lin

kB, h = const.k, const.h
HERE = os.path.dirname(os.path.abspath(__file__))
_db = lambda n: os.path.join(ROOT, "CD12_B5_F4%s.db" % n)

# label, db, thermal range, bg id, driven range, drive amplitude to use (mV)
BLOCKS = [
    ("v9 g4dot",   _db("v9"), (787, 990), 785, (95, 220), 20.0),
    ("v9 g3dot",   _db("v9"), (1211, 1943), 1209, (1944, 2026), 0.1),
    ("v31 21e a",  _db("v31_17_11_25"), (34, 251), 32, (283, 306), 2.0),
    ("v31 21e b",  _db("v31_17_11_25"), (372, 770), 370, (283, 306), 2.0),
]

def fit_lorentz(freq_MHz, psd_WHz, n_fwhm=40):
    """plain Lorentzian area -- 100x cheaper than the 13-seed Kerr multistart and enough here,
    since only the area (and the centre) enter the calibration"""
    pivot = float(np.median(freq_MHz)) * 1e6
    df = (freq_MHz * 1e6 - pivot) / 1e3
    y = psd_WHz * 1e15
    df0, G, A, fl = _guesses(df, y)
    m = np.abs(df - df0) < n_fwhm * G
    if m.sum() < 20:
        m = np.ones_like(df, bool)
    fp = abs(fl) * 5 + 1
    lo = [df0 - 0.5 * (df[-1] - df[0]), G * 0.05, 0.0, -fp]
    hi = [df0 + 0.5 * (df[-1] - df[0]), G * 20, np.inf, fp]
    popt, _ = curve_fit(_lorentz_scaled, df[m], y[m], p0=np.clip([df0, G, A, fl], lo, hi),
                        bounds=(lo, hi), maxfev=20000)
    d0, Gk, Ak, flk = popt
    return dict(f0=pivot + d0 * 1e3, Gamma=Gk * 1e3, area_W=Ak * 1e3 * 1e-15, popt=popt, pivot=pivot)


_rxt = re.compile(r"thermalV_gcs_?=\s*([0-9.]+) mV")
_rxd = re.compile(r"driven_vs_sitpos_\s*([0-9.]+)mV.*?simple_mech__([0-9.]+)mV")


def thermal_curve(db, rng, bg_id, snr_min=4.0):
    qc.config["core"]["db_location"] = db
    x_bg, y_bg, _ = load_psd(bg_id)
    out = []
    for rid in range(*rng):
        try:
            ds = qc.load_by_id(rid)
        except Exception:
            continue
        m = _rxt.search(ds.exp_name)
        if not m or "_1D" not in ds.exp_name:
            continue
        try:
            x, y, _ = load_psd(rid)
        except Exception:
            continue
        n = min(len(y), len(y_bg))
        if n < 100:
            continue
        x, y = x[:n], y[:n] - y_bg[:n]
        try:
            r = fit_lorentz(x, y)
        except Exception:
            continue
        off = np.abs(x * 1e6 - r["f0"]) > 20 * r["Gamma"]
        snr = (y.max() - np.median(y[off])) / np.std(y[off]) if off.sum() > 20 else 0
        if snr < snr_min or not np.isfinite(r["area_W"]) or r["area_W"] <= 0:
            continue
        out.append((float(m.group(1)) * 1e-3, r["f0"], r["Gamma"], r["area_W"], ds.run_timestamp_raw, snr))
    a = np.array(out)
    return a[np.argsort(a[:, 0])] if len(a) else a


def driven_curve(db, rng, amp, snr_min=6.0):
    qc.config["core"]["db_location"] = db
    out = []
    for rid in range(*rng):
        try:
            ds = qc.load_by_id(rid)
        except Exception:
            continue
        m = _rxd.search(ds.exp_name)
        if not m or abs(float(m.group(2)) - amp) > 1e-9:
            continue
        d = load_drive(rid)
        if d is None:
            continue
        fp, Rp, _, _, snr = peak(d)
        if snr < snr_min:
            continue
        out.append((float(m.group(1)) * 1e-3, fp, Rp, d["ts"]))
    a = np.array(out)
    return a[np.argsort(a[:, 0])] if len(a) else a


def _align(th, dr, span=0.4e-3, n=161):
    """shift the thermal gcs axis by delta so its f0(gcs) best matches the driven f_pk(gcs) up to a
    constant; returns the interpolated thermal quantities on the driven grid"""
    best = None
    for d in np.linspace(-span, span, n):
        gg = th[:, 0] + d
        m = (dr[:, 0] >= gg.min()) & (dr[:, 0] <= gg.max())
        if m.sum() < 6:
            continue
        f = np.interp(dr[m, 0], gg, th[:, 1])
        r = dr[m, 1] - f
        rss = float(np.sum((r - r.mean()) ** 2)) / m.sum()
        if best is None or rss < best[0]:
            best = (rss, d, m)
    if best is None:
        raise RuntimeError("no overlap")
    _, d, m = best
    gg = th[:, 0] + d
    g = dr[m, 0]
    return d, m, g, dr[m, 1], dr[m, 2], np.interp(g, gg, th[:, 1]), np.exp(np.interp(g, gg, np.log(th[:, 3])))


def run(label, db, th_rng, bg_id, dr_rng, amp, gcs_pad=2e-3):
    th = thermal_curve(db, th_rng, bg_id)
    dr = driven_curve(db, dr_rng, amp)
    if not len(th) or not len(dr):
        raise RuntimeError("empty block (th=%d dr=%d)" % (len(th), len(dr)))
    # some thermal runs carry a nonsense gcs in their experiment name; keep only those near the
    # driven block's gate window
    th = th[(th[:, 0] > dr[:, 0].min() - gcs_pad) & (th[:, 0] < dr[:, 0].max() + gcs_pad)]
    if len(th) < 6:
        raise RuntimeError("only %d thermal points near the driven gate window" % len(th))
    # the CS Coulomb peak drifts by tens of uV between blocks, so a given gcs is not the same point
    # on the flank hours later.  Fix the offset from the two SOFTENING CURVES (frequency only, no
    # amplitude information), then use it for the area interpolation as well.
    shift, ok, g, fpk, Rpk, f0, area = _align(th, dr)
    lo, hi = temp_range_K(th[0, 4])
    T = 0.5 * (lo + hi)
    nbar = 1.0 / np.expm1(h * np.median(th[:, 1]) / (kB * T))
    nd = Rpk ** 2 / (50.0 * area) * (nbar + 0.5)
    d = fpk - f0
    a, K, K_err, r2 = _lin(nd, d)
    out = dict(label=label, amp_mV=amp, n_th=len(th), n_dr=len(dr), n_used=int(ok.sum()),
               shift_uV=float(shift) * 1e6,
               gcs_min=float(g.min()), gcs_max=float(g.max()), T=T, nbar=nbar,
               f0_med=float(np.median(th[:, 1])), Gamma_med=float(np.median(th[:, 2])),
               area_min=float(area.min()), area_max=float(area.max()),
               nd_min=float(nd.min()), nd_max=float(nd.max()),
               offset_Hz=float(a), K=float(K), K_err=float(K_err), r2=float(r2),
               dt_h=float((np.median(dr[:, 3]) - np.median(th[:, 4])) / 3600.))
    _plot(label, th, g, fpk, f0, Rpk, area, nd, d, out)
    return out


def _plot(label, th, g, fpk, f0, Rpk, area, nd, d, out):
    fig, ax = plt.subplots(2, 3, figsize=(16, 8))
    ax[0, 0].plot((th[:, 0] + out["shift_uV"] * 1e-6) * 1e3, th[:, 1] / 1e6, ".", ms=3,
                  label="thermal $f_0$ (shifted %+.0f uV)" % out["shift_uV"])
    ax[0, 0].plot(g * 1e3, fpk / 1e6, "r.-", ms=5, lw=.8, label="driven $f_{pk}$ (%.3g mV)" % out["amp_mV"])
    ax[0, 0].set_xlabel("gcs (mV)"); ax[0, 0].set_ylabel("f (MHz)"); ax[0, 0].legend(fontsize=8)
    ax[0, 0].set_title("%s  softening curves" % label)

    ax[0, 1].semilogy((th[:, 0] + out["shift_uV"] * 1e-6) * 1e3, th[:, 3], ".", ms=3)
    ax[0, 1].set_xlabel("gcs (mV)"); ax[0, 1].set_ylabel("thermal area (W)")
    ax[0, 1].set_title("thermal calibration vs sit position")

    ax[0, 2].plot(g * 1e3, Rpk * 1e6, "o-", ms=4)
    ax[0, 2].set_xlabel("gcs (mV)"); ax[0, 2].set_ylabel("V_pk (uV)")
    ax[0, 2].set_title("driven response vs sit position")

    ax[1, 0].plot(nd, d / 1e3, "o", ms=4)
    xx = np.linspace(0, nd.max(), 20)
    ax[1, 0].plot(xx, (out["offset_Hz"] + out["K"] * xx) / 1e3, "r-", lw=1,
                  label="K=%.3g $\\pm$ %.2g Hz" % (out["K"], out["K_err"]))
    ax[1, 0].set_xlabel("$n_d$"); ax[1, 0].set_ylabel("$f_{pk}-f_{0,th}$ (kHz)")
    ax[1, 0].legend(fontsize=8); ax[1, 0].set_title("R2=%.3f" % out["r2"])

    ax[1, 1].plot(g * 1e3, nd, "o-", ms=4)
    ax[1, 1].set_xlabel("gcs (mV)"); ax[1, 1].set_ylabel("$n_d$ (phonons)")

    ax[1, 2].plot((th[:, 0] + out["shift_uV"] * 1e-6) * 1e3, th[:, 2], ".", ms=3)
    ax[1, 2].set_xlabel("gcs (mV)"); ax[1, 2].set_ylabel("thermal $\\Gamma$ (Hz)")
    plt.tight_layout()
    plt.savefig(os.path.join(FIGS, "softening_%s.png" % label.replace(" ", "_")), dpi=110)
    plt.close(fig)


def main():
    res = []
    for b in BLOCKS:
        try:
            o = run(*b)
        except Exception as e:
            print("FAILED", b[0], repr(e)); continue
        res.append(o)
        print("\n=== %s (drive %.3g mV) ===" % (o["label"], o["amp_mV"]))
        print("  %d thermal + %d driven runs, %d matched over gcs %.4f-%.4f V, dt=%.1f h"
              % (o["n_th"], o["n_dr"], o["n_used"], o["gcs_min"], o["gcs_max"], o["dt_h"]))
        print("  f0=%.6f MHz  Gamma=%.0f Hz  T=%.1f mK  nbar=%.1f  thermal area %.3g-%.3g W"
              % (o["f0_med"] / 1e6, o["Gamma_med"], o["T"] * 1e3, o["nbar"], o["area_min"], o["area_max"]))
        print("  gcs alignment shift %+.0f uV;  n_d = %.3g .. %.3g phonons;  offset %.2f kHz;  R2=%.3f" %
              (o["shift_uV"], o["nd_min"], o["nd_max"], o["offset_Hz"] / 1e3, o["r2"]))
        print("  K = %.4g +- %.2g Hz/phonon" % (o["K"], o["K_err"]))
    json.dump(res, open(os.path.join(HERE, "softening_summary.json"), "w"), indent=1, default=float)
    return res


if __name__ == "__main__":
    main()
