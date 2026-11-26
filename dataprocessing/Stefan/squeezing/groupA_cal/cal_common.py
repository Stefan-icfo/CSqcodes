"""Group A on one thermal calibration.  Same gates => same drive coupling alpha = n_d[(u-dw)^2+G^2]/V^2 (phonons kHz^2/mV^2);
taking #1's (its thermal run 1185) for every ladder gives K_i = K_own,i * alpha_i/alpha_1.  Also: the calibration-free ratio
K_th/K+, the occupation each ladder's own thermal reference would then hold, and the drive-tone power against the window."""
import os, re, sys, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__)); SQ = os.path.dirname(HERE); sys.path.insert(0, SQ)
import kerr_fit as K

LAB = ["1 v2 951", "3 v4 29", "4 v4 152", "5 v5 4", "6 v5 66"]
PROBE = ["below, 20 mV", "above, 20 mV", "below, 20 mV", "below, 20 mV", "below, 10 mV"]
COL, MK = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"], "os^Dv"
HF = K.h * 137.98e6 / K.kB
KFREE = [1440, 239, 707, 1004, 750]                    # K+ at 50 mK with dw from the satellites alone (kerr_v33/v33_tables.py)
S = pd.read_csv(os.path.join(SQ, "kerr_summary.csv")).set_index("label")


def rows(lab):
    p = os.path.join(SQ, "rowdata", "rows_%s.csv" % lab.replace(" ", "_"))
    G, dw, f0, A, nb = [float(v) for v in re.findall(r"=([-0-9.e+]+)", open(p).readline())]
    d = pd.read_csv(p, skiprows=1); V = d.drive_uV / 1e3; R = (d.u_kHz - dw) ** 2 + G ** 2
    d["c"], d["alpha"], d["g"], d["R"] = d.u_kHz * R / V ** 2, d.n_d * R / V ** 2, d.area_tone_fW * R / V ** 2, R
    return d, A, nb


def window(lab, W):
    d = [x for x in K.DATASETS if x[0] == lab][0]
    x, spec, drives, x_th, y_th, ts = K.cached(os.path.basename(d[1])[:-3], d[1], d[2], list(d[3]), d[4])
    r = rows(lab)[0]; r = r[r.in_K_mean == 1]
    fF, _ = K.find_tone(x, spec); f = (x - fF) * 1e6; df = np.median(np.diff(f))
    yth = y_th[:len(x)] if len(y_th) >= len(x) else np.pad(y_th, (0, len(x) - len(y_th)), mode="edge")
    P = [[np.sum((spec[int(np.argmin(abs(drives - q.drive_uV)))] - yth)[abs(f) <= max(w, df / 2)]) * 1e15 * df / q.area_tone_fW
          for w in W] for _, q in r.iterrows()]
    return np.median(P, 0), df


out, R = [], {}
for lab, pr in zip(LAB, PROBE):
    d, A, nb = rows(lab); u = d[d.in_K_mean == 1]; v = d[d.valid == 1]
    R[lab] = d
    out.append(dict(label=lab, probe=pr, A_th_fW=A, c=u.c.median(), alpha=u.alpha.median(), alpha_cv=u.alpha.std() / u.alpha.mean(),
                    K_own=S.K_hz[lab], K_unc=S.K_unc_hz[lab], K_th=S.K_th_hz[lab], ratio_th=S.K_th_hz[lab] / S.K_hz[lab],
                    g_slope=np.polyfit(np.log(v.R), np.log(v.g), 1)[0], n_rows=len(u), nbar=nb))
t = pd.DataFrame(out).set_index("label")
t["K_free"] = np.array(KFREE) * (1 / np.expm1(HF / 0.05) + 0.5) / (t.nbar + 0.5)
TM = S.T_mid_mK[LAB[0]]
a1 = t.alpha[LAB[0]]
t["s"] = t.alpha / a1                                     # K_common = K_own * s ; reference holds (nbar+1/2)/s phonons
t["K_common"], t["K_common_unc"], t["K_th_common"] = t.K_own * t.s, t.K_unc * t.s, t.K_th * t.s
t["n_ref"] = (t.nbar + 0.5) / t.s
t["T_ref_mK"] = [1e3 * HF / np.log(1 + 1 / (n - 0.5)) if n > 0.5 else np.nan for n in t.n_ref]
W = np.array([17, 35, 70, 105, 140, 210, 350, 500])
for lab in LAB:
    p, df = window(lab, W); t.loc[lab, "bin_Hz"] = df; t.loc[lab, "P17"] = p[0]; t.loc[lab, "P70"] = p[2]; t.loc[lab, "P500"] = p[-1]
    R[lab + "_win"] = p
pd.set_option("display.width", 250)
print(t.drop(columns=["nbar"]).round(3).to_string())
t.to_csv(os.path.join(HERE, "cal_common.csv"))

fig, ax = plt.subplots(1, 3, figsize=(16, 4.8), gridspec_kw=dict(width_ratios=[1, 1, 0.8]))
for j, (lab, pr) in enumerate(zip(LAB, PROBE)):
    u = R[lab][R[lab].in_K_mean == 1]; kw = dict(color=COL[j], marker=MK[j], ls="none", ms=8, mec="white", mew=0.8)
    for a, k in ((ax[0], 1.0), (ax[1], t.s[lab])):
        a.loglog(u.drive_uV / 1e3, u.K_row_Hz * k, label="#%s (probe %s)" % (lab.split()[0], pr), **kw)
        a.plot([u.drive_uV.min() / 1e3, u.drive_uV.max() / 1e3], [t.K_own[lab] * k] * 2, color=COL[j], lw=2)
    ax[2].semilogy(j, t.ratio_th[lab], **kw)
    ax[2].semilogy(j + 0.18, t.K_th[lab] / t.K_free[lab], color=COL[j], marker=MK[j], ls="none", ms=8, mfc="white", mew=1.5)
nf = matplotlib.ticker.NullFormatter()
for a, tt in ((ax[0], "(a) each ladder on its own thermal reference"), (ax[1], "(b) all on #1's calibration (drive coupling)")):
    a.set(xlabel="drive at instrument (mV)", ylabel=r"$K^+$ per row (Hz per phonon)", ylim=(80, 5000), title=tt)
    a.set_xticks([1, 2, 3, 4, 6]); a.set_xticklabels(["1", "2", "3", "4", "6"]); a.xaxis.set_minor_formatter(nf)
    a.set_yticks([100, 300, 1000, 3000]); a.set_yticklabels(["100", "300", "1000", "3000"]); a.yaxis.set_minor_formatter(nf)
    a.grid(True, which="major", color="0.9", lw=0.6)
ax[0].legend(fontsize=8, loc="center right", bbox_to_anchor=(1, 0.43))
ax[2].axhline(1, color="0.4", lw=1, ls="--")
ax[2].set(xticks=range(5), xticklabels=["#%s\n%s" % (l.split()[0], p.split(",")[0]) for l, p in zip(LAB, PROBE)], ylim=(0.25, 2.5),
          ylabel=r"$K_{\rm th}/K^+$", title=r"(c) $K_{\rm th}/K^+$: independent of any calibration")
ax[2].plot([], [], "o", color="0.3", label=r"$\delta\omega$ from the thermal fit"); ax[2].plot([], [], "o", color="0.3", mfc="white",
                                                                                          label=r"$\delta\omega$ from the satellites")
ax[2].legend(fontsize=8, loc="upper right")
ax[2].set_yticks([0.3, 0.5, 1, 2]); ax[2].set_yticklabels(["0.3", "0.5", "1", "2"]); ax[2].yaxis.set_minor_formatter(nf)
ax[2].grid(True, axis="y", color="0.9", lw=0.6)
fig.suptitle("Group A, same gates, cryostat 34 mK, mode %.0f mK assumed for the references: rows that enter $K^+$" % TM, fontsize=11)
fig.tight_layout(); fig.savefig(os.path.join(HERE, "cal_common.png"), dpi=130)

fig, a = plt.subplots(figsize=(7.2, 4.6))
for j, (lab, pr) in enumerate(zip(LAB, PROBE)):
    a.semilogx(W, R[lab + "_win"], color=COL[j], marker=MK[j], ms=7, mec="white", mew=0.8, lw=1.5,
               label="#%s (probe %s, %.1f Hz bins)" % (lab.split()[0], pr, t.bin_Hz[lab]))
a.axhline(1, color="0.4", lw=1, ls="--")
a.set(xlabel="half-width of the window around the drive (Hz)", ylabel="tone power / tone power used for $n_d$", ylim=(0, 1.15),
      title="Drive-tone power inside $\\pm w$, rows that enter $K^+$ (cryostat 34 mK)")
a.set_xticks([20, 50, 100, 200, 500]); a.set_xticklabels(["20", "50", "100", "200", "500"]); a.xaxis.set_minor_formatter(nf)
a.grid(True, color="0.9", lw=0.6); a.legend(fontsize=8, loc="lower right")
fig.tight_layout(); fig.savefig(os.path.join(HERE, "tone_window.png"), dpi=130)
