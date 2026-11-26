"""K forced >= 0 (hardening) per thermal slice and per driven trace, against the free fits: what it does to K and how much
chi^2 it costs.  Thermal: the thermal Kerr fit with the skew parameter held >= 0 (example_fits.sign_fit); driven: the
Kerr (Duffing) fit with the backbone slope held >= 0 (duffing_fit.fit_positive)."""
import os, sys, pickle, multiprocessing, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.constants import h, k as kB
import driven_map as D, backbone_soft as B, duffing_fit as DF
from kerr_fit import fit_thermal_kerr_cached
from compare_soft import CONF, calib

HERE = os.path.dirname(os.path.abspath(__file__))
SEEDS = (-5, -2.5, -1.2, -0.5, 0.0, 0.5, 1.2, 2.5, 5)


def _thermal(job):
    from example_fits import sign_fit, rss_of
    (tg, x, y), T = job
    r = fit_thermal_kerr_cached(tg, x, y, seeds=SEEDS)
    cf = h * r["f0"] / (kB * T)
    K = r["beta"] * cf
    if r["eta"] >= 0:
        return K, K, 1.0
    q = sign_fit(r, x, y, +1)
    return (K, q[0][2] * q[0][1] * 1e3 * cf, q[1] / rss_of(r, x, y)) if q else (K, np.nan, np.nan)


def compute(key):
    f = os.path.join(HERE, "rowdata", "positive_%s.npz" % key)
    if os.path.exists(f):
        z = np.load(f)
        return {k: z[k] for k in z.files}
    c = CONF[key]; tag, T = c["th"]
    th = B.thermal(tag, T)
    z = np.loadtxt(os.path.join(HERE, "rowdata", tag + ".csv"), delimiter=",")
    ok = np.isfinite(z[:, 3]) & (z[:, 4] < 3 * abs(z[:, 3]) + 50) & (z[:, 5] < 1e4)
    jobs = pickle.load(open(os.path.join(HERE, "cache", "softjobs_%s.pkl" % tag.split("_", 1)[1]), "rb"))
    ks = [k for k in np.where(ok)[0] if k in jobs]
    with multiprocessing.Pool(6) as pool:
        res = np.array(pool.map(_thermal, [(jobs[k], T) for k in ks]))
    out = dict(tV=z[ks, 0] - th["top"], tK=res[:, 0], tKp=res[:, 1], tR=res[:, 2])
    ver, L = D.load(c["drv"][0]); (r0, r1), d = L[c["drv"][1]]
    Vr = d["V"] - D.top(d["V"], np.where(d["snr"] > 8, d["Rpk"], 0))
    c2 = calib(c, th, Vr, d)
    rows = []
    for k in np.where((d["snr"] > 8) & np.isfinite(c2))[0]:
        g = np.isfinite(d["f"][k]); ff, rr = d["f"][k][g], d["r"][k][g] * 1e6
        p = DF.fit_profiled(ff, rr)
        q = DF.fit_positive(ff, rr, p)
        rows.append((Vr[k], p["kap"] * c2[k], p["dkap"] * c2[k], q["kap"] * c2[k], q["dkap"] * c2[k], q["ratio"], q["at_zero"]))
    rows = np.array(rows, float)
    out.update(dV=rows[:, 0], dK=rows[:, 1], ddK=rows[:, 2], dKp=rows[:, 3], ddKp=rows[:, 4], dR=rows[:, 5], dZ=rows[:, 6])
    np.savez_compressed(f, **out)
    return out


MEMO = {"B": ["7 v8 1074"], "C": ["8 v8 1381", "9 v8 1708"]}


def figure(key):
    from overview_soft import memo_points
    c = CONF[key]; z = compute(key)
    fig, ax = plt.subplots(2, 2, figsize=(13, 10), sharey=True)
    a = ax[0, 0]
    a.plot(z["tK"], z["tV"], "o", mfc="none", color="0.6", ms=4, label="free")
    a.plot(z["tKp"], z["tV"], "o", color="C2", ms=3, label=r"forced $K\geq0$")
    a.set(xlabel=r"$K_{th}$ (Hz)", ylabel=r"$V_{ch06}-V_{top}$ (mV)", title="(a) thermal Kerr fit per slice: free and forced")
    a = ax[0, 1]
    a.errorbar(z["dK"], z["dV"], xerr=z["ddK"], fmt="o", mfc="none", color="0.6", ecolor="0.8", ms=5, label="free")
    a.errorbar(z["dKp"], z["dV"], xerr=z["ddKp"], fmt="o", color="C3", ecolor="C3", ms=4, elinewidth=0.6, label=r"forced $K\geq0$")
    a.set(xlabel="K (Hz)", title="(b) driven Kerr (Duffing) fit per trace: free and forced")
    a = ax[1, 0]
    a.plot(z["tKp"], z["tV"], "o", color="C2", ms=3, label=r"thermal, forced $K\geq0$")
    a.errorbar(z["dKp"], z["dV"], xerr=z["ddKp"], fmt="s", color="C3", ecolor="C3", ms=5, elinewidth=0.8, label=r"driven, forced $K\geq0$")
    for lab, vr, K, dK, Kth in memo_points(MEMO[key]):
        a.errorbar(K, vr, xerr=dK, fmt="D", color="k", ms=6, capsize=2)
        a.annotate(lab + " (satellites)", (K, vr), textcoords="offset points", xytext=(5, 4), fontsize=8)
    for sg, y in ((-1, 0.04), (1, 0.96)):          # medians per side of the peak
        mt, md_ = z["tKp"][np.sign(z["tV"]) == sg], z["dKp"][np.sign(z["dV"]) == sg]
        a.text(0.98, y, "%s side: thermal %.0f Hz, driven %.0f Hz (medians)" % ("lower" if sg < 0 else "upper", np.median(mt), np.median(md_)),
               transform=a.transAxes, ha="right", va="bottom" if sg < 0 else "top", fontsize=8.5)
    a.set(xlabel="K (Hz)", ylabel=r"$V_{ch06}-V_{top}$ (mV)", title=r"(c) both with $K\geq0$, and the memo datasets")
    allK = np.r_[z["tK"], z["dK"], z["tKp"], z["dKp"]]; md = np.median(allK); sg = 1.4826 * np.median(abs(allK - md))
    for a, loc in ((ax[0, 0], "center right"), (ax[0, 1], "center right"), (ax[1, 0], "center left")):
        a.set_xlim(min(md - 4 * sg, 0) - 5, max(md + 4 * sg, 0) + 5); a.axvline(0, color="0.7", lw=0.6)
        a.legend(fontsize=8, loc=loc)
    a = ax[1, 1]
    for V, K, R, col, lab in ((z["tV"], z["tK"], z["tR"], "C2", "thermal"), (z["dV"], z["dK"], z["dR"], "C3", "driven")):
        neg = K < 0
        a.plot(np.maximum(100 * (R[neg] - 1), 0), V[neg], "o" if lab == "thermal" else "s", color=col, ms=4 if lab == "thermal" else 6,
               label="%s: %d of %d free fits negative" % (lab, neg.sum(), len(K)))
    a.set_xscale("symlog", linthresh=10); a.set_xlim(0, 400)
    a.set(xlabel=r"$\chi^2$ increase from forcing $K\geq0$ (%)", title=r"(d) cost of forcing, for the fits with free $K<0$")
    a.legend(fontsize=8, loc="center right")
    for a in ax.ravel():
        a.axhline(0, color="0.4", ls="--", lw=0.8)
    fig.suptitle("%s: K forced to be positive (hardening), thermal and driven" % c["title"], fontsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "figs", "positive_%s.png" % key), dpi=130); plt.close(fig)
    for lab, R, K in (("thermal", z["tR"], z["tK"]), ("driven", z["dR"], z["dK"])):
        neg = K < 0
        print("%s %s: %d of %d negative; chi2 increase when forced positive: median %.0f%%, range %.0f-%.0f%%"
              % (key, lab, neg.sum(), len(K), 100 * np.median(R[neg] - 1) if neg.any() else 0,
                 100 * np.min(R[neg] - 1) if neg.any() else 0, 100 * np.max(R[neg] - 1) if neg.any() else 0))


if __name__ == "__main__":
    for key in (sys.argv[1:] or ["B", "C"]):
        figure(key)
