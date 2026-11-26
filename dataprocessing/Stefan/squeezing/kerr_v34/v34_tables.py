"""Numbers for the tables of memo v34 (200 mK, one calibration per gate group) from the kerr_v34/ workspace, as
kerr_v33/v33_tables.py; plus the factor against v33 (kerr_v33/kerr_summary.csv) used to rescale the tables that are not
recomputed here (delta-omega errors).  K_th error = area-mismatch fraction of SQ/kth_err.json x |K_th|."""
import os, sys, csv, json, numpy as np
from scipy.optimize import curve_fit
os.environ["KERR_T200"] = "1"
W = os.path.dirname(os.path.abspath(__file__)); SQ = os.path.dirname(W); sys.path.insert(0, SQ)
import kerr_fit as K, nonlin_origin as N
assert K.HERE == W

SUM = {r["label"]: r for r in csv.DictReader(open(os.path.join(W, "kerr_summary.csv")))}
S33 = {r["label"]: r for r in csv.DictReader(open(os.path.join(SQ, "kerr_v33", "kerr_summary.csv")))}
EF = {k: v["err_frac"] for k, v in json.load(open(os.path.join(SQ, "kth_err.json"))).items()}
HP = json.load(open(os.path.join(W, "higher_params.json")))
u = lambda dw, w: (2 * dw + np.sqrt(dw ** 2 + 3 * w ** 2)) / 3
D = {d[0]: d for d in K.DATASETS}
cached = lambda lab: K.cached(os.path.basename(D[lab][1])[:-3], D[lab][1], D[lab][2], list(D[lab][3]), D[lab][4])

for lab, s in SUM.items():
    R = [r for r in csv.DictReader(open(os.path.join(W, "rowdata", "rows_%s.csv" % lab.replace(" ", "_"))).readlines()[1:])
         if r["in_K_mean"] == "1"]
    w, nd, Kr = (np.array([float(r[k]) for r in R]) for k in ("wsat_kHz", "n_d", "K_row_Hz"))
    dw, G, f0, T, sc = float(s["delta_omega_kHz"]), float(s["Gamma_kHz"]), float(s["f0_MHz"]), float(s["T_mid_mK"]) * 1e-3, float(s["cal_s"])
    nb = 1 / np.expm1(K.h * f0 * 1e6 / (K.kB * T)) + 0.5
    Km = 4 * dw * 1e3 / (3 * nd) - Kr
    pm = lambda a: max(a.max() - a.mean(), a.mean() - a.min())
    p, c = curve_fit(lambda n, k, d: (k * n / 1e3 - d) * (3 * k * n / 1e3 - d), nd, w ** 2, p0=[Kr.mean(), dw])
    e = np.sqrt(np.diag(c)); kw = np.mean(u(p[1] - 2 * e[1], w) * 1e3 / nd)
    Gth = K.fit_thermal_kerr_cached(lab, *K.thermal_override(lab, *cached(lab)[3:5]))["Gamma"] / 1e3
    Kg = N.clamped(N.dev(1.5e-9, f0 * 1e6))[0]; Ks = N.dev(1.5e-9, f0 * 1e6)["K"]; r = 1 - Kr.mean() / Kg
    kth = float(s["K_th_hz"]); k33 = float(S33[lab]["K_hz"]); th33 = float(S33[lab]["K_th_hz"])
    print("== %-12s s %.4g | T %.0f mK f0 %.3f G %.0f Hz nbar+1/2 %.2f R %.3g (own ref %.3g) | K+ %.4g +- %.3g (rows %d) worst %.4g | K- %.4g +- %.3g"
          " | Kth %.4g +- %.3g | vs v33: K x%.4f (%.4g -> %.4g), Kth x%.4f" % (
              lab, sc, T * 1e3, f0, G * 1e3, nb, Kr.mean() * nb / (2e3 * G), Kr.mean() * nb / (2e3 * G) / sc, Kr.mean(), pm(Kr), len(R), kw,
              Km.mean(), pm(Km), kth, EF.get(lab, np.nan) * abs(kth), Kr.mean() / k33, k33, Kr.mean(), kth / th33))
    print("   dw %+.2f | dw free: K %.4g +- %.3g (dw %+.2f +- %.2f) worst %.4g (%.2f) | K=0 needs f0 %+.1f kHz (%.1f G_th) | dw=0: K %.4g" % (
        dw, p[0], e[0], p[1], e[1], kw, kw / Kr.mean(), dw + w.mean(), (dw + w.mean()) / Gth, np.mean(u(0, w) * 1e3 / nd)))
    print("   origins: K/G %.3g  Kgeom %.0f  K/Kgeom %.3g  %s  Kmech %.0f-%.0f  K/Kmech %.2g-%.2g  df/f0 %.2g%%" % (
        Kr.mean() / (G * 1e3), Kg, Kr.mean() / Kg, "f0/f00 %.3f f00 %.0f" % (1 / np.sqrt(1 - .3 * r), f0 * np.sqrt(1 - .3 * r)) if 0 <= r < 1 else "> Kgeom",
        Ks / 29, Ks / 12.5, Kr.mean() / (Ks / 12.5), Kr.mean() / (Ks / 29), 100 * Kr.mean() / (np.pi * G * 1e3)))
    if lab in HP:
        rT = 0.5 * sum(K.temp_range_K(cached(lab)[5])) / T * sc
        print("   higher: K1 %.4g  K2 %.3g  eta1 %.2f eta2 %.2f dAIC %.4g" % (HP[lab]["kth2"] * rT, HP[lab]["K2"] * rT ** 2,
                                                                           HP[lab]["popt2"][2], HP[lab]["popt2"][3], HP[lab]["dAIC"]))
