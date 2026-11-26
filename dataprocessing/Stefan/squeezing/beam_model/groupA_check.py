"""Group A: is the spread of K in the nonlinearity or in the phonon calibration?
(a) satellite splitting against drive voltage for every ladder (no thermal calibration involved),
(b) the undriven line in each ladder's own lowest-drive rows against its thermal reference run, same estimator."""
import os, re, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__)); SQ = os.path.dirname(HERE)
# label, psd cache, row file folder, probe during ladder / reference (side of the mode, mV at instrument), K of memo v32 (Hz), T (mK)
DS = [("1 v2 951", "CD12_B5_F4v2_951-1025_bg1187", "kerr_50mK/rowdata", "lower 20 / lower 20", 1897, 50),
      ("3 v4 29", "CD12_B5_F4v4_compacted_29-115_bg119", "kerr_50mK/rowdata", "upper 20 / upper 20", 164, 50),
      ("4 v4 152", "CD12_B5_F4v4_compacted_152-224_bg119", "kerr_50mK/rowdata", "lower 20 / upper 20", 321, 50),
      ("5 v5 4", "CD12_B5_F4v5_4-64_bg156", "kerr_50mK/rowdata", "lower 20 / lower 10", 401, 50),
      ("6 v5 66", "CD12_B5_F4v5_66-152_bg156", "kerr_50mK/rowdata", "lower 10 / lower 10", 1063, 50),
      ("7 v8 1074", "CD12_B5_F4v8_1074-1154_bg1158", "rowdata", "lower 20 / lower 20", 14.2, 133),
      ("8 v8 1381", "CD12_B5_F4v8_1381-1461_bg1465", "rowdata", "lower 20 / lower 20", 73.4, 137),
      ("9 v8 1708", "CD12_B5_F4v8_1708-1788_bg1792", "rowdata", "lower 20 / lower 20", 79.1, 137),
      ("10 v11 2948", "CD12_B5_F4v11_2948-3028_bg3032", "rowdata", "lower 20 / lower 20", 98.0, 157)]


def line(x, y, fF=None, half=45.0):
    """undriven line: area above the wings (fW), peak (MHz), width holding the central half of the weight (kHz)"""
    df = np.median(np.diff(x)) * 1e6; y = y.copy()
    if fF is not None:
        m = abs(x - fF) * 1e6 < max(200, 3 * df); y[m] = np.interp(x[m], x[~m], y[~m])
    k = max(int(1500 / df), 3); s = np.convolve(y, np.ones(k) / k, "same")
    i = np.argmax(s[k:-k]) + k; d = (x - x[i]) * 1e3
    wing = y[(abs(d) > half) & (abs(d) < half + 7)]
    fl = np.median(wing) if wing.size > 10 else np.median(np.r_[y[:len(y) // 20], y[-len(y) // 20:]])
    w = abs(d) < half; c = np.cumsum(np.clip(y[w] - fl, 0, None)); q = np.interp([.25, .5, .75], c / c[-1], d[w])
    return dict(area=np.sum(y[w] - fl) * df, peak=x[i], width=q[2] - q[0], d=d, s=s - fl)


def rows(lab, sub):
    p = os.path.join(SQ, sub, "rows_%s.csv" % lab.replace(" ", "_"))
    G, dw, f0, Ath, nb = [float(v) for v in re.findall(r"=([-0-9.e+]+)", open(p).readline())]
    d = pd.read_csv(p, skiprows=1); d["D"] = d.u_kHz * ((d.u_kHz - dw) ** 2 + G ** 2)
    return d, G, dw, f0, Ath


if __name__ == "__main__":
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.6)); out = []
    for j, (lab, cache, sub, probe, K, T) in enumerate(DS):
        z = np.load(os.path.join(SQ, ".cache", cache + "_psd.npz")); d, G, dw, f0, Ath = rows(lab, sub); fF = f0 + dw * 1e-3
        ref = line(z["x_th"], z["y_th"] * 1e15)
        low = [line(z["x"], z["spec"][i] * 1e15, fF) for i in range(6)]
        A = np.array([r["area"] for r in low]); v = d[d.in_K_mean == 1]
        v3 = v
        if os.path.exists(os.path.join(SQ, "kerr_v33", "rowdata", "rows_%s.csv" % lab.replace(" ", "_"))):
            d3 = rows(lab, "kerr_v33/rowdata")[0]; v3 = d3[d3.in_K_mean == 1]
        out.append(dict(label=lab, probe=probe, DV2=np.median(v.D / (v.drive_uV / 1e3) ** 2), c33=np.median(v3.D / (v3.drive_uV / 1e3) ** 2), A_ref=ref["area"], A_fit=Ath, A_rows=np.median(A), A_lo=A.min(),
                        A_hi=A.max(), ratio=np.median(A) / ref["area"], w_ref=ref["width"], w_rows=np.median([r["width"] for r in low]),
                        pk_ref=(ref["peak"] - fF) * 1e3, pk_rows=np.median([(r["peak"] - fF) * 1e3 for r in low]), K=K, K_rows=K * np.median(A) / ref["area"],
                        beta=K * (1 / np.expm1(6.62607e-34 * f0 * 1e6 / (1.380649e-23 * T * 1e-3)) + .5) / 1e3))
        if j < 5:
            vv = d[d.valid == 1]; ax[0].loglog(vv.drive_uV / 1e3, vv.wsat_kHz, "o-", ms=4, lw=0.8, label="#%s (%s)" % (lab.split()[0], probe.split(" /")[0] + " mV"))
        if lab[0] in "34":
            c = "C1" if lab[0] == "3" else "C2"
            r = low[2]; ax[1].plot((z["x"] - fF) * 1e3, np.convolve(np.mean(z["spec"][:6], 0) * 1e15, np.ones(301) / 301, "same"), color=c,
                                   label="#%s, six lowest drive rows (probe %s)" % (lab[0], probe.split()[0]))
            if lab[0] == "3":
                ax[1].plot((z["x_th"] - fF) * 1e3, np.convolve(z["y_th"] * 1e15, np.ones(301) / 301, "same"), "k--", lw=1, label="thermal run 117 (probe upper), reference of #3 and #4")
    t = pd.DataFrame(out); pd.set_option("display.width", 250)
    print(t.round(3).to_string(index=False))
    V = np.geomspace(0.5, 7, 20); c = t.c33[:5].median()
    ax[0].loglog(V, (3 * np.sqrt(3) * c * V ** 2) ** (1 / 3), "k:", label=r"$\omega_j=(3\sqrt{3}\,c\,V^2)^{1/3}$, c = %.1f kHz$^3$/mV$^2$" % c)
    ax[0].set(xlabel="drive at instrument (mV)", ylabel=r"satellite splitting $\omega_j$ (kHz)", title="(a) group A, 34 mK: splitting against drive, five ladders")
    ax[0].legend(fontsize=7.5)
    ax[1].set(xlim=(-25, 45), xlabel=r"f - $f_F$ as recorded (kHz)", ylabel="PSD (fW/Hz, 1 kHz mean)", title="(b) undriven line, same gates, probe below / above the mode")
    ax[1].legend(fontsize=7.5)
    a = ax[2]; x = np.arange(5)
    a.semilogy(x - 0.08, t.K[:5], "o", color="0.5", ms=8, label="memo v32 (reference run)")
    p = os.path.join(SQ, "kerr_v33", "kerr_summary.csv")
    if os.path.exists(p):                         # full rerun with the fixes (kerr_fit.py v33)
        t["K_v33"] = t.label.map(pd.read_csv(p).set_index("label").K_hz)
        a.semilogy(x + 0.08, t.K_v33[:5], "s", color="C3", ms=8, label="v33: mirrored axis (#3), own low-drive rows as reference (#4, #5)")
    else:
        a.semilogy(x + 0.08, t.K_rows[:5], "s", color="C3", ms=8, label="thermal area from the ladder's own low-drive rows")
    a.set_xticks(x); a.set_xticklabels(["#%s\n%s" % (l.split()[0], p.replace(" / ", "\nref ")) for l, p in zip(t.label[:5], t.probe[:5])], fontsize=7.5)
    a.set(ylabel="K (Hz per phonon, 50 mK)", title="(c) group A satellite K", ylim=(100, 4000)); a.legend(fontsize=7.5)
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "groupA_check.png"), dpi=130)
    t.to_csv(os.path.join(HERE, "groupA_check.csv"), index=False)
