# -*- coding: utf-8 -*-
"""Energy autocorrelation, v2: the demod filter is read from the snapshot and fitted out.

The filter acts on the field, so with C_E = |C_z|^2 (Siegert) the model energy ACF is the square
of the filtered-Lorentzian field ACF.  Gamma is fitted from that, and compared with the plain
exponential of v1 (for which tau_E = tau_quad/2, i.e. Gamma = 1/(4 pi tau_E)).
"""
import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import acf_core as A
import acf_filter as F

RUNS = [("CD12_B5_F4v3.db", 380), ("CD12_B5_F4v3.db", 383), ("CD12_B5_F4v3.db", 391),
        ("CD12_B5_F4v7.db", 45), ("CD12_B5_F4v7.db", 48)]
FIT_TMAX_MS = 12.0
NLAG, NC = 4000, 3


def fit_gamma_sq(lag, c, tmax, dt, tc, order):
    """Same golden search as acf_filter.fit_gamma, but the model is the squared field ACF."""
    m = lag <= tmax
    y = c[m][1:]
    n = int(m.sum())

    def resid(g):
        mod = F.model_acf(n, dt, g, tc, order)[1:] ** 2
        M = np.vstack([mod, np.ones_like(mod)]).T
        p, _, _, _ = np.linalg.lstsq(M, y, rcond=None)
        return float(np.sqrt(np.mean((y - M.dot(p)) ** 2))), p

    lo, hi, phi = np.log(1.0), np.log(1e5), (np.sqrt(5) - 1) / 2
    a, b = hi - phi * (hi - lo), lo + phi * (hi - lo)
    fa, fb = resid(np.exp(a))[0], resid(np.exp(b))[0]
    for _ in range(60):
        if fa < fb:
            hi, b, fb = b, a, fa
            a = hi - phi * (hi - lo); fa = resid(np.exp(a))[0]
        else:
            lo, a, fa = a, b, fb
            b = lo + phi * (hi - lo); fb = resid(np.exp(b))[0]
    g = float(np.exp(0.5 * (lo + hi)))
    r, p = resid(g)
    return dict(gamma=g, amp=float(p[0]), off=float(p[1]), rms=float(r / c[0]), n=n)


out = {}
nr = int(np.ceil((len(RUNS) + 1) / float(NC)))
fig, axs = plt.subplots(nr, NC, figsize=(4.9 * NC, 3.7 * nr))
axs = np.atleast_1d(axs).ravel()
print("%-11s %-22s %6s %9s %11s %11s %11s %8s"
      % ("run", "experiment", "T(mK)", "BW(kHz)", "G_exp(Hz)", "G_filt(Hz)", "G_quad(Hz)", "rms"))
for i, (db, run) in enumerate(RUNS):
    d = A.load(db, run)
    s = F.demod_settings(A.DB_DIR, db, run)
    z = d["x"] + 1j * d["y"]
    E = d["x"] ** 2 + d["y"] ** 2
    CE = A.acf_stack(E, d["bursts"], NLAG).mean(0).real
    Cz = np.abs(A.acf_stack(z, d["bursts"], NLAG).mean(0))
    lag = np.arange(NLAG) * d["dt"]
    fe = A.fit_exp(lag, CE, FIT_TMAX_MS * 1e-3)
    G_exp = 1 / (4 * np.pi * fe["tau"])
    ff = fit_gamma_sq(lag, CE, FIT_TMAX_MS * 1e-3, d["dt"], s["tc"], s["order"])
    fq = F.fit_gamma(lag, Cz, FIT_TMAX_MS * 1e-3, d["dt"], s["tc"], s["order"])
    bw = F.bw_3db(s["tc"], s["order"])
    tag = "%s/%d" % (db.split("_F4")[1][:4].strip("."), run)
    print("%-11s %-22s %6.1f %9.1f %11.1f %11.1f %11.1f %8.4f"
          % (tag, d["name"][:22], d["T_mK"], bw * 1e-3, G_exp, ff["gamma"], fq["gamma"],
             ff["rms"]))
    out["%s:%d" % (db, run)] = dict(name=d["name"], T_mK=d["T_mK"], tc_s=s["tc"],
                                    order=s["order"], filter_BW_Hz=float(bw),
                                    Gamma_exp_Hz=float(G_exp), Gamma_filtered_Hz=ff["gamma"],
                                    Gamma_from_quadrature_Hz=fq["gamma"], tau_E_s=fe["tau"],
                                    rms_filtered=ff["rms"], rms_exp=fe["rms"],
                                    fit_tmax_ms=FIT_TMAX_MS)
    a = axs[i]
    w = lag <= 3e-3
    nn = int((lag <= FIT_TMAX_MS * 1e-3).sum())
    mod = ff["amp"] * F.model_acf(nn, d["dt"], ff["gamma"], s["tc"], s["order"]) ** 2 + ff["off"]
    k = int(w.sum())
    a.plot(lag[w] * 1e3, CE[w] / Cz[0] ** 2, ".", ms=3, color="C0", label=r"Data $C_E$")
    a.plot(lag[w][1:] * 1e3, A._exp(lag[w][1:], *fe["p"]) / Cz[0] ** 2, "--", color="C2", lw=2.6, zorder=5,
           label=r"Exp: $\Gamma=$" + "%.0f Hz\nrms = %.4f" % (G_exp, fe["rms"]))
    a.plot(lag[w] * 1e3, mod[:k] / Cz[0] ** 2, "-", color="C3", lw=4.0, alpha=0.45, zorder=4,
           label=r"$|$Lorentz $\otimes$ filter$|^2$" + "\n" + r"$\Gamma=$"
                 + "%.0f Hz (HWHM)\nrms = %.4f" % (ff["gamma"], ff["rms"]))
    a.set_title("%s  %s\n%.0f mK   filter %.0f kHz" % (tag, d["name"][:24], d["T_mK"], bw * 1e-3),
                fontsize=8.5)
    a.set_xlabel("Time (ms)", fontsize=11)
    a.set_ylabel(r"$C_E(\tau)/C_z(0)^2$", fontsize=11)
    a.legend(fontsize=7); a.grid(True, alpha=0.3)
    axs[-1].plot(lag[w] * 1e3, (CE[w] - Cz[w] ** 2) / Cz[0] ** 2, "-", lw=1.0, label=tag)

axs[-1].set_xlim(0, 3.0)
axs[-1].set_xlabel("Time (ms)", fontsize=11)
axs[-1].set_ylabel(r"$[C_E-|C_z|^2]/C_z(0)^2$", fontsize=11)
axs[-1].set_title("residual", fontsize=9)
axs[-1].legend(fontsize=7); axs[-1].grid(True, alpha=0.3)
for a in axs[len(RUNS):-1]:
    a.axis("off")
fig.tight_layout(); fig.savefig("acf_energy_v2.png", dpi=150)
json.dump(out, open("acf_energy_v2.json", "w"), indent=1)
print("\nG_quad is the same fit applied to the quadrature ACF, for comparison.")
print("wrote acf_energy_v2.png, acf_energy_v2.json")
