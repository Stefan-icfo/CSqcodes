"""Why does sign(K_th) track sign(dw)?  K_th comes from the undriven spectrum and cannot depend on the
drive, so the correlation must run through the thermal fit's f0.  Tests whether the fitted f0 sits on
the opposite side of the raw spectral peak from beta, i.e. an f0-beta trade-off in the lineshape."""
import numpy as np, os
import kerr_fit as K

print("%-13s %8s %9s %9s %10s %10s %9s %9s %8s"
      % ("dataset", "dw_kHz", "f0_fit", "f_peak", "f0-fpk_Hz", "beta_Hz", "K_th_Hz", "eta", "sign"))
for lab, db, bg, ids, th_id, grp, opts in K.DATASETS:
    if lab.startswith(("2 ", "8 ")):
        continue
    x, spec, drives, x_th, y_th, ts = K.cached(os.path.basename(db)[:-3], db, bg, list(ids), th_id)
    th = K.fit_thermal_kerr_cached(lab, x_th, y_th)
    fF, gt = K.find_tone(x, spec)
    f0 = th["f0"]
    dw = (fF - f0 / 1e6) * 1e3 if fF < 1e3 else (fF * 1e6 - f0) / 1e3
    # raw peak of the (background-subtracted) undriven spectrum, smoothed to beat the noise
    n = 51
    ker = np.ones(n) / n
    ys = np.convolve(y_th, ker, mode="same")
    m = np.abs(x_th * 1e6 - f0) < 20e3
    f_peak = x_th[m][np.argmax(ys[m])] * 1e6
    beta = th["beta"]
    eta = th["eta"]
    T_lo, T_hi = K.temp_range_K(ts)
    kth = beta * K.h * f0 / (K.kB * 0.5 * (T_lo + T_hi))
    print("%-13s %8.3f %9.6f %9.6f %10.1f %10.1f %9.1f %9.3f %8s"
          % (lab, dw, f0 / 1e6, f_peak / 1e6, f0 - f_peak, beta, kth, eta,
             "same" if (np.sign(dw) == np.sign(kth)) else "INV"))
