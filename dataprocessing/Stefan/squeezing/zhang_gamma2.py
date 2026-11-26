"""Model-free version: integrate the driving-induced change directly rather than fitting shapes.

  S_delta : within the instrument-limited tone core at fF
  S_res   : everything else within +-5*Gamma of f0 (this is S_nb + S_bb together)
  noise   : the same integral evaluated off-resonance, as an upper limit / error bar

Zhang Eq. 6 needs S_bb; if S_res is consistent with zero then S_bb is too, and Gamma_tilde/Gamma -> 1.
Also reports the Kerr shift K*n_d at each drive, to show whether the row is in the perturbative
(weak-driving) regime that Eq. 2 assumes.
"""
import os, sys, numpy as np
import kerr_fit as K

for lab in (sys.argv[1:] or ["1", "7", "10"]):
    d = [x for x in K.DATASETS if x[0].startswith(lab + " ")][0]
    _, db, bg, ids, th_id, grp, opts = d
    x, spec, drives, x_th, y_th, ts = K.cached(os.path.basename(db)[:-3], db, bg, list(ids), th_id)
    th = K.fit_thermal_kerr_cached(d[0], x_th, y_th)
    fF, gt = K.find_tone(x, spec)
    f0, G = th["f0"] / 1e6, th["Gamma"] / 1e3
    df = (x - fF) * 1e3
    d0 = (x - f0) * 1e3
    dbin = abs(df[1] - df[0])
    yth = (y_th[:len(x)] if len(y_th) >= len(x)
           else np.pad(y_th, (0, len(x) - len(y_th)), mode="edge")) * 1e15
    Area_th = th["area_W"] * 1e15
    T_lo, T_hi = K.temp_range_K(ts)
    nbar = 1.0 / np.expm1(K.h * th["f0"] / (K.kB * 0.5 * (T_lo + T_hi)))
    Ksat = {"1": 2796.0, "3": 239.0, "4": 469.0, "5": 585.0, "6": 1703.0,
            "7": 14.1, "9": 153.0, "10": 91.0}[lab]

    core = np.abs(df) <= max(3 * dbin, gt)
    band = (np.abs(d0) < 5 * G) & (~core)
    far = np.abs(d0) > 20 * G
    print("\n=== %s ===  Gamma_th=%.3f kHz  Area_th=%.4g fW  nbar=%.2f" % (d[0], G, Area_th, nbar))
    print("%9s %11s %11s %11s %9s %9s %9s" %
          ("drive_uV", "S_delta", "S_res", "noise", "S_res/Sd", "K*n_d/G", "Gt/G"))
    for k in np.argsort(drives)[:18]:
        D = spec[k] * 1e15 - yth
        S_d = np.sum(D[core]) * dbin * 1e3
        S_res = np.sum(D[band]) * dbin * 1e3
        # noise: same number of bins, off resonance, scaled to the band width
        nz = np.std(D[far]) * np.sqrt(band.sum()) * dbin * 1e3
        P_tone = S_d                                  # fW
        nd = P_tone / Area_th * (nbar + 0.5)
        shift = Ksat * nd / 1e3                       # kHz
        ratio = 1 + max(S_res, 0) / S_d if S_d > 0 else np.nan
        print("%9d %11.4g %11.4g %11.4g %9.3f %9.3f %9.2f"
              % (drives[k], S_d, S_res, nz, S_res / S_d if S_d else np.nan, shift / G, ratio))
