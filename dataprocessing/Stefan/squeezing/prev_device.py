# -*- coding: utf-8 -*-
"""Previous device CD11_D7_C1: K_th from the undriven lineshape at six bath temperatures, and an
independent foldover K from the drive ladder at the same sensor position.  Run lists and data follow
dataprocessing/Julie/mech_motion_figures.py; the thermal fit and the equipartition calibration are
those of kerr_fit.py / foldover_fit.py, so the numbers are comparable with the CD12 tables.

The six temperatures give the test CD12 cannot do: the Kerr lineshape requires beta = K(nbar+1/2),
so beta must grow in proportion to T.  The ladder (2025-03-21) is calibrated against the undriven
spectrum of its own session, 29 min later -- by the next day the mode had drifted 8 kHz."""
import os, re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import qcodes as qc
from scipy import constants as const

from scipy.optimize import curve_fit
from kerr_fit import fit_thermal_kerr_cached, _kerr_scaled, _kerr2_scaled, FIGS, HERE

kB, h = const.k, const.h
DB = r"D:\databases CD11_D7_C1\CD11_D7_C1_part3.db"
THERMAL = [1263, 1265, 1267, 1299, 1303, 1305, 1309, 1311, 1313, 1315,
           1319, 1321, 1323, 1325, 1329, 1331, 1333, 1335, 1339, 1341, 1343, 1345]
DRIVE = [(1188, 0.1), (1187, 1.0), (1186, 10.0), (1185, 10.0)]   # mV on the gate
REF = 1192            # undriven spectrum of the ladder's own session (1190 is the same, coarser)
T_DRIVE = 75.0531     # the ladder is labelled 75 mK
_T = re.compile(r"temp=([0-9.]+)")


def psd(rid):
    p = qc.load_by_id(rid).get_parameter_data()["avg_avg_psd_nodrive"]
    f = np.asarray(p["freq_param"]).ravel()
    y = np.asarray(p["avg_avg_psd_nodrive"]).ravel()
    i = np.argsort(f)
    return f[i], y[i]


def thermal_runs():
    """{T_mK: [(freq_Hz, psd_WHz)]} -- the temperature is written into each run name"""
    out = {}
    for rid in THERMAL:
        T = round(float(_T.search(qc.load_by_id(rid).exp_name).group(1)) * 1e3, 4)
        out.setdefault(T, []).append(psd(rid))
    return out


def average(traces):
    """common frequency grid, then mean -- the repeats share setpoints but not always the length"""
    f0 = traces[0][0]
    return f0, np.mean([np.interp(f0, f, y) for f, y in traces], axis=0)


def driven(rid):
    p = qc.load_by_id(rid).get_parameter_data()
    f = np.asarray(p["V_r"]["zurich_oscs0_freq"]).ravel()
    v = np.asarray(p["V_r"]["V_r"]).ravel()
    ph = np.asarray(p["Phase"]["Phase"]).ravel()
    i = np.argsort(f)
    return f[i], v[i] * np.exp(1j * ph[i])


def peak(f, c, f0, win=25e3, edge=0.15, smooth=9):
    """complex off-resonance background subtraction (foldover_fit.peak), then the smoothed |.|
    maximum inside a window about the thermal f0 -- run 1185 spans 1 MHz and catches other modes"""
    m = f < f.min() + edge * (f.max() - f.min())
    c = c - np.median(c[m].real) - 1j * np.median(c[m].imag)
    r = np.convolve(np.abs(c), np.ones(smooth) / smooth, mode="same")
    w = np.abs(f - f0) < win
    i = np.where(w)[0][np.argmax(r[w])]
    return f[i], r[i], f, r, r[i] / np.std(np.abs(c)[m])


def _lin(u, y):
    A = np.vstack([np.ones_like(u), u]).T
    (a, b), *_ = np.linalg.lstsq(A, y, rcond=None)
    r = y - A @ [a, b]
    cov = np.linalg.inv(A.T @ A) * (r @ r) / max(len(y) - 2, 1)
    ss = np.sum((y - y.mean()) ** 2)
    return a, b, np.sqrt(cov[1, 1]), 1 - (r @ r) / ss if ss > 0 else np.nan


def nbar_half(f0, T_mK):
    return 1.0 / np.expm1(h * f0 / (kB * T_mK * 1e-3)) + 0.5


def fit2(th, f, y):
    """higher-order shell centres f0 + G(e1*eps + e2*eps^2), seeded from the one-parameter fit.
    Gamma is left free: this device has no satellites to pin it to."""
    df0, G, e1, A, fl = th["popt_scaled"]
    df = (f - th["pivot"]) / 1e3
    yy = y * 1e15
    m = np.abs(df - df0) < 40 * G
    if m.sum() < 100:
        m = np.ones_like(df, bool)
    best = None
    for s2 in (-1.0, -0.3, -0.1, 0.1, 0.3, 1.0):
        try:
            p, _ = curve_fit(_kerr2_scaled, df[m], yy[m],
                             p0=[df0, G, e1, s2 * abs(e1), A, fl],
                             bounds=([df0 - 5 * G, G * 0.3, -50, -50, 0.1 * A, -abs(fl) * 5 - 1],
                                     [df0 + 5 * G, G * 3.0, 50, 50, 10 * A, abs(fl) * 5 + 1]),
                             maxfev=40000)
        except Exception:
            continue
        r = float(np.sum((yy[m] - _kerr2_scaled(df[m], *p)) ** 2))
        if best is None or r < best[1]:
            best = (p, r)
    p = best[0]
    rss1 = float(np.sum((yy[m] - _kerr_scaled(df[m], *th["popt_scaled"])) ** 2))
    n = int(m.sum())
    dAIC = (n * np.log(rss1 / n) + 2 * 5) - (n * np.log(best[1] / n) + 2 * 6)
    return p, dAIC, m


def main():
    qc.config["core"]["db_location"] = DB
    td = thermal_runs()
    temps = sorted(td)

    fits = {}
    print("%9s %4s %13s %12s %11s %8s %9s %8s %11s" %
          ("T (mK)", "n", "f0 (MHz)", "Gamma (kHz)", "beta (Hz)", "beta/G", "nbar+1/2",
           "R", "K_th (Hz)"))
    for T in temps:
        f, y = average(td[T])
        th = fit_thermal_kerr_cached("CD11 %.4f" % T, f / 1e6, y)
        nh = nbar_half(th["f0"], T)
        K = th["beta"] * h * th["f0"] / (kB * T * 1e-3)
        fits[T] = dict(th=th, f=f, y=y, K=K, nh=nh)
        print("%9.2f %4d %13.6f %12.3f %11.1f %8.2f %9.2f %8.2f %11.1f"
              % (T, len(td[T]), th["f0"] / 1e6, th["Gamma"] / 1e3, th["beta"],
                 th["beta"] / th["Gamma"], nh, abs(th["beta"]) / (2 * th["Gamma"]), K))

    Ks = np.array([fits[T]["K"] for T in temps])
    bs = np.array([fits[T]["th"]["beta"] for T in temps])
    nh = np.array([fits[T]["nh"] for T in temps])
    print("\nK_th %.0f -> %.0f Hz over %.0f-%.0f mK (falls as 1/T); beta only %.0f -> %.0f Hz, "
          "while a Kerr lineshape needs beta proportional to T (nbar+1/2 grows %.2fx)"
          % (Ks[0], Ks[-1], temps[0], temps[-1], bs[0], bs[-1], nh[-1] / nh[0]))

    # ---- foldover, calibrated against its own session's undriven spectrum ----
    fr, yr = psd(REF)
    th = fit_thermal_kerr_cached("CD11ref %d" % REF, fr / 1e6, yr)
    nh_d = nbar_half(th["f0"], T_DRIVE)
    v2 = 50.0 * th["area_W"]                      # thermal mean square in detector units
    s = v2 / nh_d
    K_ref = th["beta"] * h * th["f0"] / (kB * T_DRIVE * 1e-3)
    print("\nladder reference run %d: f0=%.6f MHz  Gamma=%.3f kHz  K_th=%.1f Hz  (nbar+1/2=%.2f)"
          % (REF, th["f0"] / 1e6, th["Gamma"] / 1e3, K_ref, nh_d))

    rows = []
    print("\n%5s %9s %11s %7s %12s %10s %11s" %
          ("run", "drive_mV", "V_pk (uV)", "SNR", "f_pk (MHz)", "n_d", "V_pk/V_drv"))
    for rid, amp in DRIVE:
        f, c = driven(rid)
        fp, vp, fa, ra, snr = peak(f, c, th["f0"])
        rows.append(dict(rid=rid, amp=amp, fpk=fp, vpk=vp, nd=vp ** 2 / s, f=fa, r=ra))
        print("%5d %9.1f %11.2f %7.1f %12.6f %10.4g %11.2f"
              % (rid, amp, vp * 1e6, snr, fp / 1e6, vp ** 2 / s, vp * 1e6 / amp))

    fpk = np.array([r["fpk"] for r in rows])
    vpk = np.array([r["vpk"] for r in rows])
    u = (vpk * 1e6) ** 2
    a, b, be, r2 = _lin(u, fpk)
    Kf, Kfe = b * 1e12 * s, be * 1e12 * s
    print("\nbackbone: f0 = %.6f MHz vs thermal %.6f (%.1f kHz = %.1f linewidths), R2 = %.4f"
          % (a / 1e6, th["f0"] / 1e6, (a - th["f0"]) / 1e3, abs(a - th["f0"]) / th["Gamma"], r2))
    print("K_foldover = %.1f +/- %.1f Hz   vs K_th = %.1f Hz (same session) and %.1f Hz (75 mK series)"
          % (Kf, Kfe, K_ref, fits[T_DRIVE]["K"]))

    # ---- the two coldest spectra also get a second-order fit ----------------
    hi = {}
    print("\nhigher-order fit (the 1p form misses the two coldest lineshapes):")
    for T in temps[:2]:
        d = fits[T]
        p2, dAIC, m2 = fit2(d["th"], d["f"], d["y"])
        K2 = (p2[2] * p2[1] * 1e3) * h * (d["th"]["pivot"] + p2[0] * 1e3) / (kB * T * 1e-3)
        hi[T] = dict(p2=p2, dAIC=dAIC, K2=K2)
        print("   %5.1f mK: eta1=%6.3f eta2=%6.3f  Gamma=%.3f kHz  K_th(2p)=%7.1f Hz "
              "(1p %7.1f)  dAIC=%.4g" % (T, p2[2], p2[3], p2[1], K2, d["K"], dAIC))

    # ---- model-independent: raw skew, raw area (mode energy), raw line position ----
    print("\nraw lineshape, no fit:")
    print("%9s %11s %11s %10s %12s %13s %12s" %
          ("T (mK)", "asymmetry", "FWHM kHz", "area (W)", "area/area(36)", "peak (MHz)",
           "centroid MHz"))
    areas, peaks, cents = [], [], []
    for T in temps:
        d = fits[T]
        x = (d["f"] - d["th"]["f0"]) / 1e3
        yv = d["y"] * 1e15
        base = np.median(np.r_[yv[:20], yv[-20:]])
        yv = yv - base
        i = int(np.argmax(np.convolve(yv, np.ones(5) / 5, mode="same")))
        half = yv[i] / 2
        il = np.where(yv[:i] < half)[0]
        ih = np.where(yv[i:] < half)[0]
        wl = x[i] - x[il[-1]] if len(il) else np.nan
        wh = x[i + ih[0]] - x[i] if len(ih) else np.nan
        w = np.clip(yv, 0, None)
        ar = np.trapz(yv, d["f"]) * 1e-15
        cen = float(np.sum(d["f"] * w) / np.sum(w))
        areas.append(ar); peaks.append(float(d["f"][i])); cents.append(cen)
        print("%9.1f %11.3f %11.3f %10.4g %13.3f %13.6f %12.6f"
              % (T, (wl - wh) / (wl + wh), wl + wh, ar, ar / areas[0],
                 peaks[-1] / 1e6, cen / 1e6))
    areas, peaks, cents = map(np.array, (areas, peaks, cents))
    Tarr = np.array(temps)
    slope = np.polyfit(np.log(Tarr), np.log(areas), 1)[0]
    dbin = float(np.median(np.diff(fits[temps[0]]["f"])))
    # the mode cannot be colder than its bath: that bounds the area->temperature scale
    cmin = float((Tarr / areas).max())
    Tmode = cmin * areas
    print("\narea ~ T^%.2f  (a thermalised mode requires T^1.00); frequency bin %.0f Hz" %
          (slope, dbin))
    print("T_mode >= T_bath forces the floor >= %.0f mK; then T_mode = %s mK"
          % (cmin * areas[:3].mean(), " ".join("%.0f" % v for v in Tmode)))
    nhm = 1.0 / np.expm1(h * fits[temps[0]]["th"]["f0"] / (kB * Tmode * 1e-3)) + 0.5
    Kc = bs[0] / nhm[0]
    print("peak moves %+.0f Hz and the centroid %+.0f Hz over the range, while a constant K "
          "(=%.0f Hz here) would walk the line by %+.0f Hz (centroid) / %+.0f Hz (peak)"
          % (peaks[-1] - peaks[0], cents[-1] - cents[0], Kc,
             2 * Kc * (nhm[-1] - nhm[0]), Kc * (nhm[-1] - nhm[0])))
    print("=> |K| < %.0f Hz from the peak staying put within %.0f Hz"
          % (2 * dbin / (nhm[-1] - nhm[0]), 2 * dbin))

    # ---- one figure page ----------------------------------------------------
    fig, ax = plt.subplots(2, 4, figsize=(20, 8))
    warm = temps[2:]
    cm = plt.cm.viridis(np.linspace(0, 0.88, len(warm)))
    for T, col in zip(warm, cm):
        d = fits[T]
        xf = (d["f"] - d["th"]["f0"]) / 1e3
        ax[0, 0].plot(xf, d["y"] * 1e15, ".", ms=2, color=col, alpha=0.45)
        ff = np.linspace(xf.min(), xf.max(), 1500)
        ax[0, 0].plot(ff, _kerr_scaled(ff + (d["th"]["f0"] - d["th"]["pivot"]) / 1e3,
                                       *d["th"]["popt_scaled"]), "-", lw=1.2, color=col,
                      label="%.0f mK" % T)
    ax[0, 0].set_xlabel("f - f0 (kHz)"); ax[0, 0].set_ylabel("PSD (fW/Hz)")
    ax[0, 0].legend(fontsize=7); ax[0, 0].set_title("undriven spectra + Kerr fits")

    for axh, T in zip((ax[0, 1], ax[0, 2]), temps[:2][::-1]):
        d, hh = fits[T], hi[T]
        df = (d["f"] - d["th"]["pivot"]) / 1e3
        df0 = d["th"]["popt_scaled"][0]
        axh.plot(df - df0, d["y"] * 1e15, ".", ms=2, color="0.6", label="data")
        ff = np.linspace(df.min(), df.max(), 2000)
        axh.plot(ff - df0, _kerr_scaled(ff, *d["th"]["popt_scaled"]), "-", lw=1.3,
               label=r"1st order: $K_{th}$=%.0f Hz" % d["K"])
        axh.plot(ff - df0, _kerr2_scaled(ff, *hh["p2"]), "-", lw=1.3, color="C3",
               label=r"2nd order: $K_{th}$=%.0f Hz" % hh["K2"])
        axh.set_xlim(-12, 8)
        axh.set_xlabel("f - f0 (kHz)"); axh.set_ylabel("PSD (fW/Hz)")
        axh.legend(fontsize=7)
        axh.set_title(r"%.0f mK: $\eta_1$=%.2f, $\eta_2$=%.2f" % (T, hh["p2"][2], hh["p2"][3]))

    j = len(temps) // 2
    ax[1, 0].plot(temps, Ks, "o-")
    ax[1, 0].plot(temps, Ks[j] * temps[j] / np.array(temps), "--", color="0.5", label="1/T")
    ax[1, 0].set_xlabel("T (mK)"); ax[1, 0].set_ylabel("K_th (Hz)")
    ax[1, 0].legend(fontsize=8); ax[1, 0].set_title("K_th vs bath temperature")

    ax[1, 1].plot(u, fpk / 1e6, "o")
    uu = np.linspace(0, u.max() * 1.05, 50)
    ax[1, 1].plot(uu, (a + b * uu) / 1e6, "-", color="C3")
    ax[1, 1].axhline(th["f0"] / 1e6, ls=":", color="k", label="thermal f0")
    ax[1, 1].set_xlabel(r"$V_{pk}^2$ ($\mu$V$^2$)"); ax[1, 1].set_ylabel("f_pk (MHz)")
    ax[1, 1].legend(fontsize=8)
    ax[1, 1].set_title("driven backbone at 75 mK: K = %.0f Hz" % Kf)

    ax[0, 3].plot(Tarr, areas / areas[0], "o-", label=r"measured, $\propto T^{%.2f}$" % slope)
    ax[0, 3].plot(Tarr, Tarr / Tarr[0], "--", color="C3", label=r"thermalised, $\propto T$")
    ax[0, 3].set_xlabel("bath T (mK)"); ax[0, 3].set_ylabel("peak area / area(36 mK)")
    ax[0, 3].legend(fontsize=8)
    ax[0, 3].set_title("mode energy saturates below %.0f mK" % Tarr[2])

    ax[1, 2].errorbar(Tarr, (peaks - peaks[0]) / 1e3, yerr=dbin / 1e3, fmt="o", capsize=3,
                      label="measured peak")
    ax[1, 2].plot(Tarr, Kc * (nhm - nhm[0]) / 1e3, "--", color="C3",
                  label=r"constant $K$ = %.0f Hz" % Kc)
    ax[1, 2].axhline(0, color="0.7", lw=0.8)
    ax[1, 2].set_xlabel("bath T (mK)"); ax[1, 2].set_ylabel("line position shift (kHz)")
    ax[1, 2].legend(fontsize=8)
    ax[1, 2].set_title(r"the line does not move: $|K|<%.0f$ Hz" % (2 * dbin / (nhm[-1] - nhm[0])))
    ax[1, 3].set_visible(False)

    fig.suptitle("CD11_D7_C1 (previous device), sensor at gcs = -1.3005: temperature series at "
                 "%.4f MHz (top), drive ladder at %.4f MHz (bottom, one day earlier)"
                 % (fits[temps[0]]["th"]["f0"] / 1e6, th["f0"] / 1e6), fontsize=11)
    fig.tight_layout()
    p = os.path.join(FIGS, "prev_device.png")
    fig.savefig(p, dpi=130)
    print("\nwrote", p)

    with open(os.path.join(HERE, "prev_device.csv"), "w") as fh:
        fh.write("T_mK,f0_MHz,Gamma_kHz,beta_Hz,eta,nbar_half,R,K_th_Hz\n")
        for T in temps:
            d, F = fits[T]["th"], fits[T]
            fh.write("%.4f,%.6f,%.4f,%.2f,%.4f,%.3f,%.3f,%.2f\n"
                     % (T, d["f0"] / 1e6, d["Gamma"] / 1e3, d["beta"], d["beta"] / d["Gamma"],
                        F["nh"], abs(d["beta"]) / (2 * d["Gamma"]), F["K"]))


if __name__ == "__main__":
    main()
