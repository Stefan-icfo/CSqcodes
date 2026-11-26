# -*- coding: utf-8 -*-
"""Constrained (Gamma pinned to the satellite HWHM) against unconstrained (Gamma and beta free) thermal
lineshape fit, on each dataset's dedicated thermal run.  Same model, window and weighting as kerr_fit.py.
Quality on a common window |f - f0| < NW * Gamma_free: unweighted RSS, AIC = n ln(RSS/n) + 2k
(k = 4 constrained, 5 free); dAIC = AIC_constrained - AIC_free (> 0 favours the free fit).
Area_th enters K_sat through n_d, so K_sat scales with Area_free/Area_constrained if the free fit were used."""
import os, csv, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.constants import h, k as kB
import kerr_fit as K

LABS = ["1 v2 951", "4 v4 152", "6 v5 66", "7 v8 1074", "10 v11 2948"]
NW = 10.0
SUM = {r["label"]: r for r in csv.DictReader(open(os.path.join(K.HERE, "kerr_summary.csv")))}
out, fig = {}, plt.figure(figsize=(14, 2.9 * len(LABS)))
for i, lab in enumerate(LABS):
    d = [x for x in K.DATASETS if x[0] == lab][0]
    _, _, _, x_th, y_th, _ = K.cached(os.path.basename(d[1])[:-3], d[1], d[2], list(d[3]), d[4])
    T = float(SUM[lab]["T_mid_mK"]) * 1e-3
    gpin = round(float(SUM[lab]["Gamma_kHz"]), 3)
    fits = {"constrained": K.fit_thermal_kerr_cached(lab, x_th, y_th, G_fix_kHz=gpin),
            "free": K.fit_thermal_kerr_cached(lab, x_th, y_th)}
    df = (x_th * 1e6 - fits["free"]["pivot"]) / 1e3
    y = y_th * 1e15
    f0f = fits["free"]["popt_scaled"][0]
    m = np.abs(df - f0f) < NW * fits["free"]["popt_scaled"][1]
    o = {}
    for name, th in fits.items():
        res = y[m] - K._kerr_scaled(df[m], *th["popt_scaled"])
        rss, n, k = float(np.sum(res ** 2)), int(m.sum()), (4 if name == "constrained" else 5)
        o[name] = dict(f0_MHz=th["f0"] / 1e6, Gamma_Hz=th["Gamma"], eta=th["eta"], beta_Hz=th["beta"],
                       K_th_Hz=th["beta"] * h * th["f0"] / (kB * T), area_fW=th["area_W"] * 1e15,
                       rss=rss, aic=n * np.log(rss / n) + 2 * k, n=n)
    o["dAIC"] = o["constrained"]["aic"] - o["free"]["aic"]
    o["area_ratio"] = o["free"]["area_fW"] / o["constrained"]["area_fW"]
    o["T_mK"] = T * 1e3
    out[lab] = o
    print("%-12s Gamma %5.0f / %5.0f Hz  eta %+6.2f / %+6.2f  K_th %8.1f / %8.1f Hz  area ratio %.3f  dAIC %.0f"
          % (lab, o["constrained"]["Gamma_Hz"], o["free"]["Gamma_Hz"], o["constrained"]["eta"], o["free"]["eta"],
             o["constrained"]["K_th_Hz"], o["free"]["K_th_Hz"], o["area_ratio"], o["dAIC"]))
    xs = np.linspace(df[m].min(), df[m].max(), 3000)
    a = fig.add_subplot(len(LABS), 2, 2 * i + 1)
    a.plot(df[m] - f0f, y[m], ".", ms=1.5, color="0.6", label="undriven thermal spectrum")
    for (name, th), c in zip(fits.items(), ("C0", "C3")):
        oo = o[name]
        a.plot(xs - f0f, K._kerr_scaled(xs, *th["popt_scaled"]), "-", color=c, lw=1.4,
               label="thermal fit, %s: $\\Gamma$=%.0f Hz, $K_{\\rm th}$=%.1f Hz"
                     % ("$\\Gamma$ pinned to satellites" if name == "constrained" else "$\\Gamma$ and $K$ free",
                        oo["Gamma_Hz"], oo["K_th_Hz"]))
    a.set_title("%s  T=%.0f mK: constrained vs unconstrained thermal fit, $\\Delta$AIC=%.0f" % (lab, T * 1e3, o["dAIC"]),
                fontsize=9)
    a.set_xlabel("f - f0 (kHz)", fontsize=8); a.set_ylabel("fW/Hz", fontsize=8); a.legend(fontsize=7); a.grid(alpha=0.3)
    a = fig.add_subplot(len(LABS), 2, 2 * i + 2)
    for (name, th), c in zip(fits.items(), ("C0", "C3")):
        r = y[m] - K._kerr_scaled(df[m], *th["popt_scaled"])
        sm = np.convolve(r, np.ones(15) / 15, "same")
        a.plot(df[m] - f0f, sm, "-", color=c, lw=1, label="residual, %s" % name)
    a.axhline(0, color="0.5", lw=0.8)
    a.set_title("%s  residuals (15-bin running mean)" % lab, fontsize=9)
    a.set_xlabel("f - f0 (kHz)", fontsize=8); a.set_ylabel("fW/Hz", fontsize=8); a.legend(fontsize=7); a.grid(alpha=0.3)
fig.tight_layout()
p = os.path.join(K.FIGS, "thermal_constrained_vs_free.png")
fig.savefig(p, dpi=120)
json.dump(out, open(os.path.join(K.HERE, "thermal_constrained_vs_free.json"), "w"), indent=1)
print("wrote", p)
