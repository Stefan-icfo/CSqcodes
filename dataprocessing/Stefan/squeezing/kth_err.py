# -*- coding: utf-8 -*-
"""An error bar for K_th from how much area the fitted lineshape misses.

err = |area(data) - area(fit)| / area(fit), both taken above the fitted floor over the fit's own
window, and K_th is quoted as +- that fraction of itself.  It is a goodness-of-shape measure, not a
statistical uncertainty: it says how much of the mode's power the model fails to account for."""
import os, csv, json, numpy as np
from scipy.optimize import curve_fit
import kerr_fit as K

SUM = {r["label"]: r for r in csv.DictReader(open(os.path.join(K.HERE, "kerr_summary.csv")))}
out = {}
print("%-13s %10s %10s %8s %12s %12s" %
      ("dataset", "A_data", "A_fit", "err %", "K_th (Hz)", "+- (Hz)"))
for d in K.DATASETS:
    lab = d[0]
    if lab not in SUM:
        continue
    x, spec, drives, x_th, y_th, ts = K.cached(os.path.basename(d[1])[:-3], d[1], d[2],
                                               list(d[3]), d[4])
    x_th, y_th = K.thermal_override(lab, x_th, y_th)   # same spectrum the quoted K_th came from
    th = K.fit_thermal_kerr_cached(lab, x_th, y_th,
                                   G_fix_kHz=round(float(SUM[lab]["Gamma_kHz"]), 3))
    pivot = th["pivot"]
    df = (x_th * 1e6 - pivot) / 1e3
    psd = y_th * 1e15
    # the fit's own window: |df - df0| < 40*G of the Lorentzian pre-fit, as in fit_thermal_kerr
    g = K._guesses(df, psd)
    m1 = np.abs(df - g[0]) < 40 * g[1]
    if m1.sum() < 20:
        m1 = np.ones_like(df, bool)
    lp, _ = curve_fit(K._lorentz_scaled, df[m1], psd[m1], p0=list(g), maxfev=20000)
    m = np.abs(df - lp[0]) < 40 * lp[1]
    if m.sum() < 20:
        m = np.ones_like(df, bool)

    fl = th["popt_scaled"][4]
    fit = K._kerr_scaled(df[m], *th["popt_scaled"])
    a_dat = float(np.trapz(psd[m] - fl, df[m]))
    a_fit = float(np.trapz(fit - fl, df[m]))
    err = abs(a_dat - a_fit) / a_fit
    kth = float(SUM[lab]["K_th_hz"])
    out[lab] = dict(err_frac=err, K_th_hz=kth, K_th_err_hz=abs(kth) * err,
                    area_data_fWkHz=a_dat, area_fit_fWkHz=a_fit)
    print("%-13s %10.4g %10.4g %8.1f %12.4g %12.4g"
          % (lab, a_dat, a_fit, 100 * err, kth, abs(kth) * err))

p = os.path.join(K.HERE, "kth_err.json")
json.dump(out, open(p, "w"), indent=1)
print("\nwrote", p)
