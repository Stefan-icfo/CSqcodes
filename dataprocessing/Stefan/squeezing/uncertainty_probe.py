"""Uncertainty in Area_th (thermal fit) and P_tone, and what they do to K.
K = u/n_d with n_d = (P_tone/Area_th)(nbar+1/2), so dK/K = dArea/Area (+) dP_tone/P_tone.
Statistical errors come from the fit covariance; systematics from varying the discretionary
choices in each estimator.  Run: python uncertainty_probe.py [dataset-number ...]
"""
import sys, os, csv, numpy as np
import kerr_fit as K

SEEDS_FAST = (-2.5, 0.0, 2.5)


def area_variants(lab, x_th, y_th, base):
    """Refit the thermal spectrum under different discretionary choices; report Area spread.
    Seeded from the full fit's own eta so each variant is a local refinement, not a fresh search."""
    e0 = base["eta"]
    sd = tuple(sorted({round(e0, 3), round(0.5 * e0, 3), round(2 * e0, 3), 0.0}))
    out = []
    for nf, pw in ((20, 3.0), (40, 3.0), (80, 3.0), (40, 1.0)):
        th = K.fit_thermal_kerr_cached("%s_nf%d_pw%g" % (lab, nf, pw), x_th, y_th,
                                       n_fwhm=nf, peak_weight=pw, seeds=sd)
        out.append(dict(n_fwhm=nf, peak_weight=pw, area=th["area_W"], Gamma=th["Gamma"],
                        beta=th["beta"], f0=th["f0"]))
    return out


def ptone_variants(x, spec, drives, fF_MHz, gtone_kHz, y_th_fW, rowcsv):
    """Recompute P_tone for each tracked row with the summation window scaled up and down."""
    df_kHz = (x - fF_MHz) * 1e3
    dbin = abs(df_kHz[1] - df_kHz[0])
    lines = [l for l in open(rowcsv) if not l.startswith("#")]   # first line is a header comment
    rows = [r for r in csv.DictReader(lines, skipinitialspace=True) if r.get("drive_uV")]
    res = []
    for r in rows:
        drv, wsat = float(r["drive_uV"]), float(r["wsat_kHz"])
        k = int(np.argmin(np.abs(drives - drv)))
        row_fw = spec[k] * 1e15
        vals = {}
        for scale in (0.5, 1.0, 2.0):
            tw = max(10 * gtone_kHz, 10 * dbin)
            tw = max(min(tw, 0.4 * wsat), 3 * dbin) * scale
            m = np.abs(df_kHz) <= tw
            vals[scale] = np.sum(row_fw[m] - y_th_fW[m]) * dbin * 1e3
        far = np.abs(df_kHz) > 5 * wsat
        noise = np.std(row_fw[far] - y_th_fW[far])
        nbin = int(np.sum(np.abs(df_kHz) <= max(min(max(10 * gtone_kHz, 10 * dbin), 0.4 * wsat),
                                                3 * dbin)))
        res.append(dict(drive=drv, p=vals[1.0], p_lo=vals[0.5], p_hi=vals[2.0],
                        stat=noise * np.sqrt(nbin) * dbin * 1e3,
                        in_mean=int(r.get("in_K_mean", 0))))
    return res


nums = sys.argv[1:] or ["7", "3"]
for lab, db, bg, ids, th_id, grp, opts in K.DATASETS:
    if lab.split()[0] not in nums:
        continue
    print("\n" + "=" * 78)
    print("=== %s ===" % lab)
    x, spec, drives, x_th, y_th, ts = K.cached(os.path.basename(db)[:-3], db, bg, list(ids), th_id)
    th = K.fit_thermal_kerr_cached(lab, x_th, y_th)
    A, perr = th["area_W"], th["perr"]
    # popt_scaled = [df0, Gamma, eta, A_fWkHz, floor]; area = A_fWkHz*1e3 fW
    A_stat = perr[3] / th["popt_scaled"][3] if np.isfinite(perr[3]) else np.nan
    G_stat = perr[1] / th["popt_scaled"][1] if np.isfinite(perr[1]) else np.nan
    eta_stat = perr[2] / abs(th["popt_scaled"][2]) if np.isfinite(perr[2]) else np.nan
    print("  Area_th = %.6g W;  statistical  dA/A = %.3g %%   (dGamma/Gamma = %.3g %%, "
          "d(eta)/eta = %.3g %%)" % (A, 100 * A_stat, 100 * G_stat, 100 * eta_stat))

    v = area_variants(lab, x_th, y_th, th)
    a = np.array([q["area"] for q in v])
    b = np.array([q["beta"] for q in v])
    g = np.array([q["Gamma"] for q in v])
    print("  fit-window / weighting scan (n_fwhm 20/40/80 x peak_weight 1/3):")
    for q in v:
        print("     n_fwhm=%-3d pw=%-3g Area=%.5g W  Gamma=%7.1f Hz  beta=%9.1f Hz"
              % (q["n_fwhm"], q["peak_weight"], q["area"], q["Gamma"], q["beta"]))
    print("  --> Area spread (max-min)/2/median = %.3g %%   ;  beta sign flips: %s"
          % (100 * 0.5 * (a.max() - a.min()) / np.median(a),
             "YES" if (b.min() < 0 < b.max()) else "no"))
    print("      Gamma spread = %.3g %%   beta spread = %.3g %% of |median|"
          % (100 * 0.5 * (g.max() - g.min()) / np.median(g),
             100 * 0.5 * (b.max() - b.min()) / abs(np.median(b))))

    rowcsv = os.path.join(K.ROWS, "rows_%s.csv" % lab.replace(" ", "_"))
    alt = rowcsv.replace(".csv", "_satgamma.csv")
    rowcsv = alt if os.path.exists(alt) else rowcsv
    if not os.path.exists(rowcsv):
        print("  (no row file; skipping P_tone scan -- run kerr_fit.py %s first)" % lab.split()[0])
        continue
    fF_MHz, gtone_kHz = K.find_tone(x, spec)
    y_th_fW = (y_th[:len(x)] if len(y_th) >= len(x)
               else np.pad(y_th, (0, len(x) - len(y_th)), mode="edge")) * 1e15
    pv = ptone_variants(x, spec, drives, fF_MHz, gtone_kHz, y_th_fW, rowcsv)
    use = [q for q in pv if q["in_mean"]] or pv
    rel_win = np.array([0.5 * (q["p_hi"] - q["p_lo"]) / q["p"] for q in use])
    rel_stat = np.array([q["stat"] / q["p"] for q in use])
    print("  P_tone over the %d rows entering K:" % len(use))
    print("     statistical  dP/P = %.3g %% (median)" % (100 * np.median(rel_stat)))
    print("     window x0.5..x2  dP/P = %.3g %% (median), %.3g %% (max)"
          % (100 * np.median(rel_win), 100 * rel_win.max()))
    tot = np.sqrt((0.5 * (a.max() - a.min()) / np.median(a)) ** 2 + np.median(rel_win) ** 2)
    print("  ==> calibration systematic on K: Area %.3g %% (+) P_tone %.3g %% = %.3g %%"
          % (100 * 0.5 * (a.max() - a.min()) / np.median(a), 100 * np.median(rel_win), 100 * tot))
