"""Group C, side by side at the satellites' gate position: #8 and #9 satellites (omega_j against n_d with the Kerr curve of
the quoted K+), the nearest driven trace (drift-corrected -0.31 mV) and the nearest thermal slice, each with its fit."""
import os, re, csv, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from kerr_fit import _kerr_scaled
import duffing_fit as DF
import groupC_fits as G

HERE = os.path.dirname(os.path.abspath(__file__))


def sat(a, lab, title):
    L = open(os.path.join(HERE, "rowdata", "rows_%s_f0.csv" % lab)).read().splitlines()
    dw = float(re.search(r"dw=([-\d.]+) kHz", L[0]).group(1))
    R = list(csv.DictReader(L[1:]))
    n = np.array([float(r["n_d"]) for r in R]); w = np.array([float(r["wsat_kHz"]) for r in R])
    v = np.array([r["in_K_mean"] in ("1", "1.0", "True") for r in R])
    K = np.mean([float(r["K_row_Hz"]) for r, ok in zip(R, v) if ok])
    a.plot(n[~v], w[~v], "o", mfc="none", color="0.6", ms=5, label="tracked rows")
    a.plot(n[v], w[v], "o", color="C0", ms=6, label="rows setting K")
    ng = np.linspace(0, n.max() * 1.05, 400); u = K * ng / 1e3
    q = (u - dw) * (3 * u - dw); wj = np.where(q >= 0, np.sqrt(np.abs(q)), np.nan)          # no real omega_j: unstable
    a.plot(ng, wj, "-", color="C3", lw=1.5, label=r"Kerr: $\omega_j^2=(u-\delta\omega)(3u-\delta\omega)$, $u=Kn_d$")
    a.set(xlabel="drive phonons $n_d$", ylabel=r"$\omega_j$ (kHz)", title="%s\nK$^+$ = %.0f Hz ($\\delta\\omega$ = %+.1f kHz)" % (title, K, dw))
    a.legend(fontsize=7, loc="upper left")


if __name__ == "__main__":
    fig, ax = plt.subplots(1, 4, figsize=(19, 4.6))
    sat(ax[0], "8_v8_1381", "#8 satellites (871.64 mV, -0.15 mV)")
    sat(ax[1], "9_v8_1708", "#9 satellites (871.60 mV, -0.19 mV)")
    dr = G.driven()[0]
    s = min(dr, key=lambda q: abs(q["V"] + 0.224))                 # -0.224 own top = -0.31 mV drift-corrected
    a = ax[2]; w = (s["f"] >= s["win"][0]) & (s["f"] <= s["win"][1]); f0 = s["pars"][0]
    a.plot((s["f"][w] - f0) / 1e3, s["r"][w], ".", color="0.6", ms=3)
    fg = np.linspace(s["f"][w][0], s["f"][w][-1], 1500)
    # refit with the high points weighted up (weight 1 + 20 (r/r_max)^4), so the fitted peak reaches the top of the trace
    from scipy.optimize import least_squares
    ff, rr = s["f"][w], s["r"][w]; c2 = s["K"] / (s["pars"][2] * s["pars"][1] / s["pars"][3])
    wt = 1 + 20 * (rr / rr.max()) ** 4
    q = least_squares(lambda p: (DF.model(p, ff) - rr) * wt, s["pars"], x_scale="jac",
                      bounds=([ff[0], 1, -np.inf, 1e-9, 0], [ff[-1], np.inf, np.inf, np.inf, np.inf])).x
    J = least_squares(lambda p: (DF.model(p, ff) - rr) * wt, q, x_scale="jac").jac
    cov = np.linalg.pinv(J.T @ J) * np.sum(((DF.model(q, ff) - rr) * wt) ** 2) / (len(rr) - 5)
    g = np.array([0, q[2] / q[3], q[1] / q[3], -q[2] * q[1] / q[3] ** 2, 0])
    Kw, dKw = q[2] * q[1] / q[3] * c2, np.sqrt(max(g @ cov @ g, 0)) * abs(c2)
    a.plot((fg - f0) / 1e3, DF.model(q, fg), "-", color="C3", lw=1.5)
    a.set(xlabel="drive f - f$_0$ (kHz)", ylabel="|V_r| (uV)",
          title="driven trace (v8 1263-1292), -0.31 mV drift-corrected\nK = %.0f $\\pm$ %.0f Hz (Duffing fit)" % (Kw, dKw))
    print("driven weighted fit: K %.1f +- %.1f (unweighted %.1f +- %.1f)" % (Kw, dKw, s["K"], s["dK"]))
    th = G.thermal()[0]
    t = min(th, key=lambda q: abs(q["V"] + 0.185))
    # refit with uniform weights (the pipeline weights the peak 3x), K >= 0 and floor >= 0: closer to the data overall
    from scipy.optimize import curve_fit
    from scipy.constants import h, k as kB
    df0, Gm, eta, A, fl = t["p"]; x, y = t["x"], t["y"]
    p, pc = curve_fit(_kerr_scaled, x, y, p0=[df0, Gm, max(eta, 0.3), A, fl], maxfev=40000,
                      bounds=([df0 - 5 * Gm, Gm / 4, 0, A / 10, 0], [df0 + 5 * Gm, Gm * 4, 15, A * 10, 1e3]))
    cf = h * 141.8e6 / (kB * 0.1365) * 1e3
    Kt, dKt = p[2] * p[1] * cf, np.sqrt(pc[2, 2]) * p[1] * cf
    a = ax[3]; df0, Gm = p[:2]; w = np.abs(x - df0) < 10 * Gm
    a.plot(x[w] - df0, np.convolve(y, np.ones(5) / 5, "same")[w], ".", color="0.6", ms=2)
    xg = np.linspace(x[w][0], x[w][-1], 600)
    a.plot(xg - df0, _kerr_scaled(xg, *p), "-", color="C3", lw=1.5)
    a.set(xlabel="f - f$_0$ (kHz)", ylabel="thermal PSD (fW/Hz)",
          title="thermal slice (v8 1489-1640), %+.3f mV\nK = %.0f $\\pm$ %.0f Hz (thermal Kerr fit, K $\\geq$ 0)" % (t["V"], Kt, dKt))
    print("thermal uniform-weight fit: K %.1f +- %.1f (pipeline %.1f)" % (Kt, dKt, t["K"]))
    fig.suptitle("Group C at the satellites' gate position: K from each method, with its fit", fontsize=12)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "figs", "gC_four.png"), dpi=130)
    print("driven %.3f K %.1f; thermal %.3f K %.1f" % (s["V"], s["K"], t["V"], t["K"]))
