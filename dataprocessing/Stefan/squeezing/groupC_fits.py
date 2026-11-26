"""Group C summary: the fit with K held >= 0 for every thermal slice (v8 1489-1640, 871.2-872.4 mV; one page below the
top of the sensor peak, one above) and every calibrated driven trace (v8 1263-1292), nothing else drawn.
Thermal: thermal_forced.py cache (forced fit where the free one is negative, else the free fit = the forced one)."""
import os, pickle, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.constants import h, k as kB
from kerr_fit import fit_thermal_kerr_cached, _kerr_scaled
import backbone_soft as B, driven_map as D, duffing_fit as DF
from compare_soft import CONF, calib

HERE = os.path.dirname(os.path.abspath(__file__))
SEEDS = (-5, -2.5, -1.2, -0.5, 0.0, 0.5, 1.2, 2.5, 5)
TAG, VR = "softening_v8_1490", (871.2, 872.4)


FMIN = 0.0                                          # fitted floor held >= 0 (power-subtracted spectra)


def thermal():
    import thermal_forced as TF
    TF.run(TAG, CONF["C"]["th"][1], VR, fmin=FMIN)          # free and K >= 0 fits with the floor bound, cached
    mp = np.load(os.path.join(HERE, "cache", TAG + "_map.npz")); T = float(mp["T"])
    top = B.thermal(TAG, CONF["C"]["th"][1])["top"]
    z = np.loadtxt(os.path.join(HERE, "rowdata", TAG + ".csv"), delimiter=",")
    J = pickle.load(open(os.path.join(HERE, "cache", "softjobs_v8_1490.pkl"), "rb"))
    C = pickle.load(open(os.path.join(HERE, "cache", "thermal_forced_%s_f%g.pkl" % (TAG, FMIN)), "rb"))
    ks = sorted(k for k in C if VR[0] <= z[k, 0] <= VR[1])
    out = []
    for k in ks:
        tg, x, y = J[k]
        r = fit_thermal_kerr_cached(tg, x, y, seeds=SEEDS, floor_min=FMIN)
        c = C[k]
        held = c["pf"] is not None and (c["K"] < 0 or c["Rp"] < 1)
        p = c["pf"] if held else r["popt_scaled"]
        out.append(dict(V=z[k, 0] - top, x=(x * 1e6 - r["pivot"]) / 1e3, y=y * 1e15, p=p, K=c["Kp"], dK=c["dKp"],
                        cost=100 * (c["Rp"] - 1) if held else None, Kfree=c["K"], R=c["Rp"]))
    print("lowest fitted floor: %.3g fW/Hz" % min(s["p"][4] for s in out))
    return out, T, top


def tpage(rows, T, fn, title):
    fig, ax = plt.subplots(7, 4, figsize=(13, 17.5))
    for a in ax.ravel()[len(rows):]:
        a.set_axis_off()
    for a, s in zip(ax.ravel(), rows):
        df0, G = s["p"][:2]
        w = np.abs(s["x"] - df0) < 10 * G
        a.plot(s["x"][w] - df0, np.convolve(s["y"], np.ones(5) / 5, "same")[w], ".", color="0.6", ms=1.5)
        fg = np.linspace(s["x"][w][0], s["x"][w][-1], 500)
        a.plot(fg - df0, _kerr_scaled(fg, *s["p"]), "-", color="C3", lw=1.4)
        a.set_title("%+.3f mV: K = %.0f$\\pm$%.0f Hz%s" % (s["V"], s["K"], s["dK"], "" if s["cost"] is None else
                    "\n(held $\\geq$0, $\\chi^2$ %+.0f%%)" % s["cost"]), fontsize=8.5, color="k" if s["cost"] is None else "C0")
        a.tick_params(labelsize=7)
    for a in ax[-1]:
        a.set_xlabel("f - f$_0$ (kHz)", fontsize=8)
    fig.suptitle(title % (T * 1e3), fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.975))
    fig.savefig(os.path.join(HERE, "figs", fn), dpi=120); plt.close(fig)


def driven():
    c = CONF["C"]; th = B.thermal(*c["th"])
    ver, L = D.load(c["drv"][0]); (r0, r1), d = L[c["drv"][1]]
    Vr = d["V"] - D.top(d["V"], np.where(d["snr"] > 8, d["Rpk"], 0))
    c2 = calib(c, th, Vr, d)
    out = []
    for k in sorted(np.where((d["snr"] > 8) & np.isfinite(c2))[0], key=lambda j: Vr[j]):
        g = np.isfinite(d["f"][k]); ff, rr = d["f"][k][g], d["r"][k][g] * 1e6
        p = DF.fit_profiled(ff, rr)
        q = DF.fit_positive(ff, rr, p)
        held = p["kap"] < 0
        pars = [q["f0"], q["G"], q["kap"] * q["s"] / q["G"], q["s"], q["fl"]] if held else [p[n] for n in ("f0", "G", "b", "s", "fl")]
        out.append(dict(V=Vr[k], f=ff, r=rr, win=p["win"], pars=pars, K=(q if held else p)["kap"] * c2[k],
                        dK=(q if held else p)["dkap"] * c2[k], cost=100 * (q["ratio"] - 1) if held else None,
                        zero=held and q["at_zero"]))
    return out, (r0, r1), np.median(d["amp"])


def dpage(rows, runs, amp, fn):
    fig, ax = plt.subplots(4, 3, figsize=(13, 14))
    for a in ax.ravel()[len(rows):]:
        a.set_axis_off()
    for a, s in zip(ax.ravel(), rows):
        w = (s["f"] >= s["win"][0]) & (s["f"] <= s["win"][1])
        f0 = s["pars"][0]
        a.plot((s["f"][w] - f0) / 1e3, s["r"][w], ".", color="0.6", ms=3)
        fg = np.linspace(s["f"][w][0], s["f"][w][-1], 1500)
        a.plot((fg - f0) / 1e3, DF.model(s["pars"], fg), "-", color="C3", lw=1.4)
        kt = "K = 0 (at bound)" if s["zero"] else "K = %.1f$\\pm$%.1f Hz" % (s["K"], s["dK"])
        a.set_title("%+.3f mV: %s%s" % (s["V"], kt, "" if s["cost"] is None else "\n(held $\\geq$0, $\\chi^2$ %+.0f%%)" % s["cost"]),
                    fontsize=9, color="k" if s["cost"] is None else "C0")
        a.set_xlabel("drive f - f$_0$ (kHz)", fontsize=8); a.tick_params(labelsize=7)
    for a in ax[:, 0]:
        a.set_ylabel("|V_r| (uV)", fontsize=8)
    fig.suptitle("Group C driven traces, v8 %d-%d (%.3g mV drive): Kerr (Duffing) fit with K held >= 0, every calibrated "
                 "trace, by position on the sensor peak" % (runs[0], runs[1], amp), fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.975))
    fig.savefig(os.path.join(HERE, "figs", fn), dpi=120); plt.close(fig)


if __name__ == "__main__":
    rows, T, top = thermal()
    lo = [s for s in rows if s["V"] < 0]; up = [s for s in rows if s["V"] > 0]
    tpage(lo, T, "gC_thermal_below.png", "Group C thermal slices below the top of the sensor peak (v8 1489-1640, %.0f mK): "
          "thermal Kerr fit with K held >= 0")
    tpage(up, T, "gC_thermal_above.png", "Group C thermal slices above the top of the sensor peak (v8 1489-1640, %.0f mK): "
          "thermal Kerr fit with K held >= 0")
    print("thermal: %d below, %d above, held %d/%d" % (len(lo), len(up), sum(s["cost"] is not None for s in lo),
                                                          sum(s["cost"] is not None for s in up)))
    for lab, m in (("below", lo), ("above", up)):
        print("%s: median K (held >= 0) %.0f Hz, held %d of %d, cost %s" % (lab, np.median([s["K"] for s in m]),
              sum(s["cost"] is not None for s in m), len(m), sorted(round(s["cost"]) for s in m if s["cost"] is not None)))
    dr, runs, amp = driven()
    dpage(dr, runs, amp, "gC_driven.png")
    print("driven: %d traces, held %d" % (len(dr), sum(s["cost"] is not None for s in dr)))
    # comparison page from the same thermal fits (floor >= 0); driven values unchanged; satellites from the floor0 run
    import sys, csv
    import compare_soft as CS, overview_soft as OS
    P = dict(np.load(os.path.join(HERE, "rowdata", "positive_C.npz")))
    P.update(tV=np.array([s["V"] for s in rows]), tK=np.array([s["Kfree"] for s in rows]),
             tKp=np.array([s["K"] for s in rows]), tR=np.array([s["R"] for s in rows]))
    np.savez_compressed(os.path.join(HERE, "rowdata", "positive_C_f0.npz"), **P)
    for lab, K, dK in [a.split(",") for a in sys.argv[1:]]:        # e.g. "8 v8 1381,73.0,0.6": satellite K from the floor0 run
        OS.SUM[lab].update(K_hz=K, K_unc_hz=dK)
    CS.figure_forced("C", hide=True, src="_f0")
