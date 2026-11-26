"""Why the driven K errors of group A are large, against group B: example traces with their Kerr (Duffing) fits, and per
trace the drive phonons the fit implies (fitted peak |V|^2 / calibration), the highest measured point over the fitted peak
(power) and the K error.  The error on K is the uncertainty of the fitted shift divided by the drive phonons."""
import os, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.constants import h, k as kB
import driven_map as D, duffing_fit as DF, backbone_soft as B
from compare_soft import CONF, calib

HERE = os.path.dirname(os.path.abspath(__file__))
COLS = {"A": "C3", "B": "C0"}


def ladder(key):
    c = CONF[key]; th = B.thermal(*c["th"])
    ver, L = D.load(c["drv"][0]); (r0, r1), d = L[c["drv"][1]]
    Vr = d["V"] - D.top(d["V"], np.where(d["snr"] > 8, d["Rpk"], 0))
    du = DF.fit_ladder(ver, (r0, r1), d); c2 = calib(c, th, Vr, d)
    nth = 1 / np.expm1(h * np.nanmedian(d["fpk"]) / (kB * c["th"][1])) + 0.5
    return dict(d=d, du=du, Vr=Vr, ok=np.isfinite(du["kap"]) & np.isfinite(c2), nth=nth, c2=c2, nd=du["s"] / c2,
                ratio=d["Rpk"] ** 2 * 1e12 / du["s"], K=du["kap"] * c2, dK=du["dkap"] * c2, amp=np.median(d["amp"]))


def trace(a, z, v, key, col=None, pre=""):
    d, du = z["d"], z["du"]; k = int(np.argmin(abs(z["Vr"] - v)))
    g = np.isfinite(d["f"][k]); f, r = d["f"][k][g], d["r"][k][g] * 1e6
    f0, G, b = du["f0"][k], du["G"][k], du["b"][k]
    w = abs(f - f0) < 6 * G + 3e3
    a.plot((f[w] - f0) / 1e3, r[w], ".-", color="0.55", ms=3, lw=0.5, label="data (points 66 ms apart)" if key == "A" else "data")
    fg = np.linspace(f[w][0], f[w][-1], 1500)
    a.plot((fg - f0) / 1e3, DF.model([f0, G, b, du["s"][k], du["fl"][k] if "fl" in du else 0], fg), "-", color=col or COLS[key], lw=1.6, label="Kerr fit")
    fk = "%.1f" if abs(z["K"][k]) < 100 else "%.0f"
    a.set_title((pre + "group %s, %+.2f mV: $\\Gamma$ = %.1f kHz, shift %.1f$\\Gamma$\n$n_d$ = %.1f, K = " + fk + r" $\pm$ " + fk + " Hz")
                % (key, z["Vr"][k], G / 1e3, b, z["nd"][k], z["K"][k], z["dK"][k]), fontsize=9)
    a.set(xlabel="drive f - fitted f$_0$ (kHz)")
    a.legend(fontsize=7, loc="upper left")


if __name__ == "__main__":
    Z = {k: ladder(k) for k in ("A", "B")}
    fig = plt.figure(figsize=(16, 9.5))
    gs = fig.add_gridspec(2, 12, height_ratios=[1, 1.15])
    for i, (key, v) in enumerate((("A", -1.08), ("A", -0.98), ("A", -0.29), ("B", -0.36))):
        a = fig.add_subplot(gs[0, 3 * i:3 * i + 3]); trace(a, Z[key], v, key)
        if i == 0:
            a.set_ylabel("|V_r| (uV)")
    panels = [("nd", "drive phonons from the fit, $n_d$ = fitted peak $|V|^2$ / calibration", True),
              ("ratio", "highest point / fitted peak (power)", True),
              ("dK", "error on K (Hz)", True)]
    for j, (q, lab, lg) in enumerate(panels):
        a = fig.add_subplot(gs[1, 4 * j:4 * j + 4])
        for key, z in Z.items():
            m = z["ok"]
            a.plot(z[q][m], z["Vr"][m], "s" if key == "A" else "o", color=COLS[key], ms=5,
                   label="group %s (%.3g mV, %.0f mK)" % (key, z["amp"], CONF[key]["th"][1] * 1e3))
            if q == "nd":
                a.axvline(z["nth"], color=COLS[key], ls="--", lw=1, label=r"thermal $\bar n+\frac{1}{2}$, group %s" % key)
        if q == "ratio":
            a.axvline(1, color="0.5", lw=0.8)
        a.set_xscale("log" if lg else "linear")
        a.set(xlabel=lab, ylabel=r"position on the sensor peak, $V_{ch06}-V_{top}$ (mV)" if j == 0 else None)
        a.axhline(0, color="0.4", ls="--", lw=0.8)
        a.legend(fontsize=7, loc="lower right" if q != "dK" else "lower left")
    for key, z in Z.items():
        m = z["ok"]
        print("%s: n_d median %.2f, highest/fit median %.1f, dK median %.1f Hz, n_th+1/2 %.1f"
              % (key, np.median(z["nd"][m]), np.median(z["ratio"][m]), np.nanmedian(z["dK"][m]), z["nth"]))
    fig.suptitle("Why the driven K errors of group A are large: the 0.1 mV traces jump from point to point near resonance, the fit "
                 "sees a weakly folded average and reads the drive as ~1 phonon", fontsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "figs", "errors_A.png"), dpi=130); plt.close(fig)
    print("wrote figs/errors_A.png")
