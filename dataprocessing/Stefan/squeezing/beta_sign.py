"""Is the sign of K_th (i.e. of beta) a robust output of the thermal fit?
Refits every dataset's undriven spectrum under the default weighting and under uniform weighting,
and reports whether beta keeps its sign.  Also prints dw, whose sign tracks the K/K_th split."""
import os, numpy as np
import kerr_fit as K

SIGN = {"1": "same", "5": "same", "6": "same", "7": "same",
        "3": "INV", "4": "INV", "9": "INV", "10": "INV"}

print("%-13s %5s %9s %10s %10s %10s %10s %8s"
      % ("dataset", "split", "dw_kHz", "beta_pw3", "beta_pw1", "G_pw3", "G_pw1", "flips"))
for lab, db, bg, ids, th_id, grp, opts in K.DATASETS:
    n = lab.split()[0]
    if n not in SIGN:
        continue
    x, spec, drives, x_th, y_th, ts = K.cached(os.path.basename(db)[:-3], db, bg, list(ids), th_id)
    a = K.fit_thermal_kerr_cached(lab, x_th, y_th)
    e0 = a["eta"]
    sd = tuple(sorted({round(e0, 3), round(0.5 * e0, 3), round(2 * e0, 3), 0.0}))
    b = K.fit_thermal_kerr_cached("%s_nf40_pw1" % lab, x_th, y_th, n_fwhm=40, peak_weight=1.0, seeds=sd)
    fF, gt = K.find_tone(x, spec)
    dw = (fF * 1e6 - a["f0"]) / 1e3
    flip = "YES" if a["beta"] * b["beta"] < 0 else "no"
    print("%-13s %5s %9.3f %10.1f %10.1f %10.1f %10.1f %8s"
          % (lab, SIGN[n], dw, a["beta"], b["beta"], a["Gamma"], b["Gamma"], flip))
