"""Numbers for the tables of memo v33 from the kerr_v33/ workspace (run with KERR_V33=1): results row, branch spreads,
delta_omega-free fit and worst case, origins row.  Definitions as in memo v32; printed for every dataset so the unchanged
ones can be checked against v32."""
import os, sys, csv, json, numpy as np
from scipy.optimize import curve_fit, brentq
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import kerr_fit as K, nonlin_origin as N

SUM = {r["label"]: r for r in csv.DictReader(open(os.path.join(K.HERE, "kerr_summary.csv")))}
J = lambda f: json.load(open(os.path.join(K.HERE, f))) if os.path.exists(os.path.join(K.HERE, f)) else {}
KTH, HP = J("kth_err.json"), J("higher_params.json")
u = lambda dw, w: (2 * dw + np.sqrt(dw ** 2 + 3 * w ** 2)) / 3

for lab, s in SUM.items():
    R = [r for r in csv.DictReader(open(os.path.join(K.HERE, "rowdata", "rows_%s.csv" % lab.replace(" ", "_"))).readlines()[1:])
         if r["in_K_mean"] == "1"]
    w, nd, Kr = (np.array([float(r[k]) for r in R]) for k in ("wsat_kHz", "n_d", "K_row_Hz"))
    dw, G, f0, T = float(s["delta_omega_kHz"]), float(s["Gamma_kHz"]), float(s["f0_MHz"]), float(s["T_mid_mK"]) * 1e-3
    nb = 1 / np.expm1(K.h * f0 * 1e6 / (K.kB * T)) + 0.5
    Km = 4 * dw * 1e3 / (3 * nd) - Kr
    pm = lambda a: max(a.max() - a.mean(), a.mean() - a.min())
    p, c = curve_fit(lambda n, k, d: (k * n / 1e3 - d) * (3 * k * n / 1e3 - d), nd, w ** 2, p0=[Kr.mean(), dw])   # as memo v32, tab. kmin
    e = np.sqrt(np.diag(c)); kw = np.mean(u(p[1] - 2 * e[1], w) * 1e3 / nd)
    z = -w.mean()
    Gth = K.fit_thermal_kerr_cached(lab, *K.thermal_override(lab, *K.cached(*[(os.path.basename(d[1])[:-3], d[1], d[2], list(d[3]), d[4])
                                                                              for d in K.DATASETS if d[0] == lab][0])[3:5]))["Gamma"] / 1e3
    Kg = N.clamped(N.dev(1.5e-9, f0 * 1e6))[0]; Ks = N.dev(1.5e-9, f0 * 1e6)["K"]; r = 1 - Kr.mean() / Kg
    print("== %-12s T %.1f mK f0 %.3f G %.0f Hz nbar+1/2 %.2f R %.2f | K+ %.4g +- %.3g (rows %d, spread %.0f%%) worst %.4g | K- %.4g +- %.3g (spread %.0f%%)"
          " | Kth %.4g +- %.3g" % (lab, T * 1e3, f0, G * 1e3, nb, Kr.mean() * nb / (2e3 * G), Kr.mean(), pm(Kr), len(R), 100 * np.ptp(Kr) / abs(Kr.mean()), kw,
                                   Km.mean(), pm(Km), 100 * np.ptp(Km) / abs(Km.mean()), float(s["K_th_hz"]), KTH.get(lab, {}).get("K_th_err_hz", np.nan)))
    print("   dw %+.2f | dw free: K %.0f +- %.0f (dw %+.2f +- %.2f) worst %.4g (%.2f) | K=0 needs f0 %+.1f kHz (%.1f G_th, G_th %.3f kHz)" % (
        dw, p[0], e[0], p[1], e[1], kw, kw / Kr.mean(), dw - z, (dw - z) / Gth, Gth))
    print("   origins: K/G %.2f  Kgeom %.0f  K/Kgeom %.2f  %s  Kmech %.0f-%.0f  K/Kmech %.2g-%.2g  df/f0 %.2g%%" % (
        Kr.mean() / (G * 1e3), Kg, Kr.mean() / Kg, "f0/f00 %.3f f00 %.0f" % (1 / np.sqrt(1 - .3 * r), f0 * np.sqrt(1 - .3 * r)) if 0 <= r < 1 else "> Kgeom",
        Ks / 29, Ks / 12.5, Kr.mean() / (Ks / 12.5), Kr.mean() / (Ks / 29), 100 * Kr.mean() / (np.pi * G * 1e3)))
    if lab in HP:
        rT = 0.5 * sum(K.temp_range_K(K.cached(*[(os.path.basename(d[1])[:-3], d[1], d[2], list(d[3]), d[4]) for d in K.DATASETS if d[0] == lab][0])[5])) / T
        print("   higher: K1 %.4g  K2 %.3g  eta1 %.2f eta2 %.2f dAIC %.4g" % (HP[lab]["kth2"] * rT, HP[lab]["K2"] * rT ** 2, HP[lab]["popt2"][2], HP[lab]["popt2"][3],
                                                                               HP[lab]["dAIC"]))
