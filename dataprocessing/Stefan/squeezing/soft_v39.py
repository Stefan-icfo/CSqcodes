"""v39 (29-30 Nov 2025, ~200 mK): five softening series at different g2, thermal Kerr fit per slice (spectral shape),
free and with K >= 0 forced (thermal_forced.py caches).  One column per series: mode position and K_th against position
on the sensor peak; table of the numbers."""
import os, pickle, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import backbone_soft as B

HERE = os.path.dirname(os.path.abspath(__file__))
SER = [("v39_646", -0.427), ("v39_16", -0.644), ("v39_174", -1.615), ("v39_332", -2.055), ("v39_490", -2.49)]


def load(tag):
    z = np.loadtxt(os.path.join(HERE, "rowdata", "softening_%s.csv" % tag), delimiter=",")
    mp = np.load(os.path.join(HERE, "cache", "softening_%s_map.npz" % tag))
    top = B.thermal("softening_" + tag, float(mp["T"]))["top"]
    C = pickle.load(open(os.path.join(HERE, "cache", "thermal_forced_softening_%s.pkl" % tag), "rb"))
    ks = sorted(C)
    K = np.array([C[k]["Kp"] if C[k]["Rp"] < 1 else C[k]["K"] for k in ks])
    r = dict(V=z[:, 0] - top, f0=z[:, 1], Vk=z[ks, 0] - top, K=K, dK=np.array([C[k]["dK"] for k in ks]),
             Kp=np.array([C[k]["Kp"] for k in ks]), Rp=np.array([C[k]["Rp"] for k in ks]), R0=np.array([C[k]["R0"] for k in ks]),
             G=z[ks, 5], T=float(mp["T"]), top=top, fref=float(mp["fref"]))
    return r


if __name__ == "__main__":
    D = {t: load(t) for t, _ in SER}
    fig, ax = plt.subplots(2, len(SER), figsize=(4.2 * len(SER), 8.2), sharey="row")
    out = {}
    for j, (t, g2) in enumerate(SER):
        d = D[t]; neg = d["K"] < 0
        a = ax[0, j]
        a.plot((d["f0"] - d["fref"]) * 1e3, d["V"], "o-", ms=3, color="0.3")
        a.set(xlabel="f$_0$ - %.4f MHz (kHz)" % d["fref"], title="g2 = %.3f V (runs %s-)\n%.0f mK, top at %.3f mV" % (g2, t.split("_")[1], d["T"] * 1e3, d["top"]))
        a = ax[1, j]
        a.errorbar(d["K"][~neg], d["Vk"][~neg], xerr=d["dK"][~neg], fmt="o", color="C3", ecolor="0.6", ms=4, elinewidth=0.8, label="free fit")
        a.errorbar(d["K"][neg], d["Vk"][neg], xerr=d["dK"][neg], fmt="o", color="C3", ecolor="0.6", ms=4, elinewidth=0.8)
        a.plot(d["Kp"][neg], d["Vk"][neg], "s", mfc="none", color="k", ms=5, label=r"free < 0: forced $K\geq0$")
        a.axvline(0, color="0.6", lw=0.6)
        q1, q9 = np.percentile(np.r_[d["K"], d["Kp"][neg]], [4, 96]); pad = 0.25 * (q9 - q1) + 3
        a.set(xlabel=r"$K_{th}$ (Hz)", xlim=(min(q1, 0) - pad, q9 + pad))
        a.legend(fontsize=7, loc="lower right")
        for b in ax[:, j]:
            b.axhline(0, color="0.4", ls="--", lw=0.8)
        lo, up = d["Vk"] < 0, d["Vk"] > 0
        out[t] = dict(g2=g2, T_mK=d["T"] * 1e3, n=int(len(d["K"])), pull_kHz=float(np.nanmin(d["f0"]) - np.nanmax(d["f0"])) * 1e3,
                      G_med=float(np.median(d["G"])),
                      **{"%s_%s" % (s, q): v for s, m in (("lo", lo), ("up", up)) for q, v in
                         (("n", int(m.sum())), ("neg", int((neg & m).sum())), ("Kmed", float(np.median(d["K"][m])) if m.any() else np.nan),
                          ("Kpmed", float(np.median(d["Kp"][m])) if m.any() else np.nan),
                          ("cost", float(100 * np.median(d["Rp"][neg & m] - 1)) if (neg & m).any() else np.nan))})
        print("%-8s g2 %+.3f: n %2d, Gamma %4.0f Hz | below top: %2d slices, %2d neg, K med %+6.1f, forced %5.1f, cost %4.0f%% | "
              "above: %2d, %2d neg, K med %+6.1f, forced %5.1f, cost %4.0f%%"
              % (t, g2, len(d["K"]), out[t]["G_med"], out[t]["lo_n"], out[t]["lo_neg"], out[t]["lo_Kmed"], out[t]["lo_Kpmed"], out[t]["lo_cost"],
                 out[t]["up_n"], out[t]["up_neg"], out[t]["up_Kmed"], out[t]["up_Kpmed"], out[t]["up_cost"]))
    ax[0, 0].set_ylabel(r"position on the sensor peak, $V_{ch06}-V_{top}$ (mV)")
    ax[1, 0].set_ylabel(r"position on the sensor peak, $V_{ch06}-V_{top}$ (mV)")
    fig.suptitle("v39 (29-30 Nov 2025): mode position (top) and thermal Kerr fit per slice (bottom), five g2 values; "
                 "ch01 = ch03-05 = 0.3 V", fontsize=11.5)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "figs", "soft_v39_summary.png"), dpi=130); plt.close(fig)
    json.dump(out, open(os.path.join(HERE, "rowdata", "soft_v39_summary.json"), "w"), indent=1)
    print("wrote figs/soft_v39_summary.png")
