# -*- coding: utf-8 -*-
"""Summary of sb_dk_fit.py (all fitted rows; median [range]).  K_sb: Eq. (2.1) + step, Gamma free.  K_R: u, dw from R and w (Eqs. 2.6,
2.7) over the main-text n_d.  theta = (A+ + A-)(fF/f0)^2 / (c^2 Area_th): Eq. (2.5) over Eq. (1.8), = T_drive/T_ref at equal gain.
K_Rsb = K_R theta/s: the same with the sideband areas as the thermal reference (n_d from the row itself); like K_sb it scales as
T_drive/T_assumed, so K_sb = K_Rsb at any T if Eq. (2.1) holds.  Writes sb_dk_summary.json and sb_dk_table.tex."""
import os, json, numpy as np
import sb_dk_fit as SB                                       # FE_FILTER: #1's json and filtered rowdata, outputs in SB.HERE; other labels as before
HERE, H0 = SB.HERE, os.path.dirname(os.path.abspath(__file__))
LABELS = ["1 v2 951", "3 v4 29", "4 v4 152", "5 v5 4", "6 v5 66", "10 v11 2948"]
MAIN = {"1 v2 951": 475, "3 v4 29": 490, "4 v4 152": 381, "5 v5 4": 369, "6 v5 66": 428, "10 v11 2948": 76.7}
if SB.FILT:                                                  # filtered #1: route-A K of its refitted calibration (kerr_v37/out_filter)
    MAIN[SB.KF.FLAB] = float(np.mean([float(q["K_row_Hz"]) for q in SB.rows_csv(SB.KF.FLAB)[1] if q["in_K_mean"] == "1"]))


def med(v, ok=None):
    v = np.asarray(v, float); v = v[np.isfinite(v) & (True if ok is None else np.asarray(ok))]
    return [float(np.median(v)), float(np.percentile(v, 25)), float(np.percentile(v, 75))] if len(v) else [np.nan] * 3


out, tex = {}, []
for lab in LABELS:
    D = json.load(open(os.path.join(HERE if lab == SB.KF.FLAB else H0, "sb_dk_%s.json" % lab.replace(" ", "_"))))
    A_th = SB.rows_csv(lab)[0]["Area_th"]
    r, s = D["rows"], D["cal"]
    F = lambda nm, i: np.array([q["fits"][nm]["p"][i] for q in r])
    fr = [q["fits"]["free"] for q in r]
    th = np.array([f["p"][3] * (1 + f["p"][4]) / (f["c"] ** 2 * A_th) * (D["fF"] / D["f0"]) ** 2 for f in fr])
    KR = np.array([q["K_R"] for q in r])
    pk = np.array([f["p"][3] / (np.pi * f["p"][1] * 1e3) for f in fr])
    okK = np.array([abs(f["B"]) >= 0.05 and f["p"][2] < 1.9e4 for f in fr])          # rows whose shape constrains K
    okR = np.array([f["r_snr"] >= 3 and f["R"] > 2 for f in fr])                     # weak sideband significant, R physical
    ped = np.array([f["p"][6] * max(2 * f["p"][0] + 3 * f["p"][1] - f["p"][0] - f["p"][7], 0) * 1e3 / (f["c"] ** 2 * A_th) * (D["fF"] / D["f0"]) ** 2
                    for f in fr])
    wK = np.array([1 / max(f["e"][2], 1e-3) ** 2 for f in fr]) * okK
    Kw = float(np.sum(wK * F("free", 2)) / np.sum(wK))
    o = dict(n=len(r), nK=int(okK.sum()), K_w=Kw, dK_w=float(np.sqrt(np.sum(wK * (F("free", 2) - Kw) ** 2) / np.sum(wK))),
             K_sb=med(F("free", 2), okK), dK_sb=med([f["e"][2] for f in fr]), K_fix=med(F("fix", 2)),
             G_sb=med(F("free", 1) * 1e3), G_lor=med(F("lor", 1) * 1e3), R=med([f["R"] for f in fr]), r_snr=med([f["r_snr"] for f in fr]),
             R_flat=med([q["fits"]["flat"]["R"] for q in r]), B=med([f["B"] for f in fr]), a=med([f["a"] for f in fr]),
             step=med(F("free", 6) / pk), chi_free=med([q["fits"]["free"]["chi2"] / q["fits"]["lor"]["chi2"] for q in r]),
             chi_flat=med([q["fits"]["flat"]["chi2"] / q["fits"]["lor"]["chi2"] for q in r]),
             chi_fix=med([q["fits"]["fix"]["chi2"] / q["fits"]["lor"]["chi2"] for q in r]),
             K_A=med([q["K_A"] for q in r]), K_R=med(KR, okR), dw_R=med([q["dw_R"] for q in r], okR), theta=med(th, okR), theta_ped=med(th + ped, okR),
             K_Rsb=med(KR * th / s, okR), c=med([f["c"] for f in fr], okR), ne=med(np.array([f["c"] for f in fr]) * th, okR),
             R_pred=med([q["R_pred"] for q in r], okR), nR=int(okR.sum()), a_ok=med([f["a"] for f in fr], okK),
             cal=s, Kth_dk=D["Kth_dk"], Gamma=D["Gamma"] * 1e3, dw=D["dw"], K_main=MAIN[lab])
    out[lab] = o
    print("%-12s K_w %6.1f +- %5.1f |" % (lab, Kw, o["dK_w"]))
    print("%-12s n %2d/%2d | K_sb %6.1f [%5.1f..%6.1f] (+-%.1f) K_fix %5.1f | G_sb %4.0f G_lor %4.0f (main %4.0f) | R %5.3g [%.3g..%.3g] (%.0f sig; flat %.3g)"
          " B %+.2f a %+.2f step %.2f | chi2 free %.3f flat %.2f fix %.3f | K_A %4.0f K_R %4.0f K_Rsb %5.1f | dw_R %+5.2f (main %+5.2f)"
          " | theta %.3g [%.3g..%.3g] (+ped %.2f) s %.2f | K_th DK %.0f" % (
              lab, o["nK"], o["n"], *o["K_sb"], o["dK_sb"][0], o["K_fix"][0], o["G_sb"][0], o["G_lor"][0], o["Gamma"], *o["R"], o["r_snr"][0],
              o["R_flat"][0], o["B"][0], o["a"][0], o["step"][0], o["chi_free"][0], o["chi_flat"][0], o["chi_fix"][0], o["K_A"][0],
              o["K_R"][0], o["K_Rsb"][0], o["dw_R"][0], o["dw"], *o["theta"], o["theta_ped"][0], s, o["Kth_dk"]))
    f = lambda t, fmt="%.0f": (fmt % t[0]) + "\,{\scriptsize[" + (fmt % t[1]) + ", " + (fmt % t[2]) + "]}"
    tex.append("\#%s & %d/%d & %.0f/%.0f & %s & %.3g & $%+.2f$ & $%+.1f$ ($%+.1f$) & %.2f & %s & %s & %.2f \\\\" % (
        lab, o["nR"], o["n"], o["G_sb"][0], o["Gamma"], f(o["R"], "%.3g"), o["R_pred"][0], o["a"][0], o["dw_R"][0], o["dw"],
        o["c"][0], f(o["ne"], "%.2f"), f(o["theta"], "%.2f"), o["theta_ped"][0]))
    print("   c %.3f  ne/n %.2f  R_pred %.3g  a(okK) %+.2f [%+.2f..%+.2f]  nR %d" % (o["c"][0], o["ne"][0], o["R_pred"][0], *o["a_ok"], o["nR"]))
json.dump(out, open(os.path.join(HERE, "sb_dk_summary.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "sb_dk_table.tex"), "w").write("\n".join(tex) + "\n")
