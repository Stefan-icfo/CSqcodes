"""sb_dk_fit results (sideband_dk/sb_dk_<label>.json: v37, fitted thermal area, 200 mK) recalibrated to kerr_v38 (summed thermal area, mode
at max(cryostat, 60 mK), group A without 3.418 mV; memo memos/kerr_calibration_v38). The sideband line-shape fits are not redone: only K*T
enters their shape and their shape-K values are never quoted. Per row, matched on drive: n_d and K_A from kerr_v38/rowdata,
K_R = u_R*1e3/n_d; Kth_dk = beta_DK h f0/(kB T) on the own reference as in sb_dk_fit, i.e. the v37 value x T_v37/T_v38.
usage: python sb_dk_recal_v38.py -> sideband_dk/v38/sb_dk_<label>.json, sb_dk_v38_table.csv and printout"""
import os, csv, json, glob, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); SQ = os.path.dirname(HERE); OUT = os.path.join(HERE, "v38"); os.makedirs(OUT, exist_ok=True)
summ = lambda v: {r["label"]: r for r in csv.DictReader(open(os.path.join(SQ, v, "kerr_summary.csv")))}
S38, S37 = summ("kerr_v38"), summ("kerr_v37"); med = lambda v: float(np.median(v)) if len(v) else np.nan
tab = []
for f in sorted(glob.glob(os.path.join(HERE, "sb_dk_[0-9]*.json")), key=lambda f: int(os.path.basename(f).split("_")[2])):
    D = json.load(open(f)); lab = D["label"]; p = os.path.join(SQ, "kerr_v38", "rowdata", "rows_%s.csv" % lab.replace(" ", "_"))
    hd = open(p).readline(); H = {k: float(hd.split(k + "=")[1].split()[0]) for k in ("Gamma", "dw", "f0", "nbar", "Area_th")}
    RD = {int(float(r["drive_uV"])): r for r in csv.DictReader(open(p).readlines()[1:])}
    T38, T37 = float(S38[lab]["T_mid_mK"]) / 1e3, float(S37[lab]["T_mid_mK"]) / 1e3; rows = []
    for o in D["rows"]:
        r = RD.get(int(o["drive"]))
        if r is None:                              # the group-A 3418 uV row, dropped in v38
            continue
        nd = float(r["n_d"]); kr = o["u_R"] * 1e3 / nd if o.get("u_R") is not None else None
        rows.append(dict(o, n_d=nd, K_A=float(r["K_row_Hz"]), in_K=r["in_K_mean"] == "1", K_R=kr))
    cal = float(S38[lab].get("cal_s") or 1.0)
    json.dump(dict(D, rows=rows, cal=cal, Kth_dk=D["Kth_dk"] * T37 / T38, Gamma=H["Gamma"], dw=H["dw"], f0=H["f0"], T_mid_K=T38,
                   note="v38 recalibration of %s: n_d, K_A, K_R, Kth_dk, cal; the line-shape fits are those of v37" % os.path.basename(f)),
              open(os.path.join(OUT, os.path.basename(f)), "w"), default=float)
    KR = [q["K_R"] for q in rows if q["K_R"] is not None and np.isfinite(q["K_R"])]
    KR37 = [q["K_R"] for q in D["rows"] if q.get("K_R") is not None and np.isfinite(q["K_R"])]
    tab.append(dict(label=lab, group=S38[lab]["group"], T37_mK=T37 * 1e3, T38_mK=T38 * 1e3, Area_fit_fW=float(S38[lab]["Area_fit_fW"]),
                    Area_sum_fW=float(S38[lab]["Area_sum_fW"]), s37=D.get("cal", 1.0), s38=cal, K37_Hz=float(S37[lab]["K_hz"]), K38_Hz=float(S38[lab]["K_hz"]),
                    K38_own_Hz=float(S38[lab]["K_own_hz"]), KR37_med=med(KR37), KR38_med=med(KR), Kth_dk37=D["Kth_dk"], Kth_dk38=D["Kth_dk"] * T37 / T38,
                    K_th37=float(S37[lab]["K_th_hz"]), K_th38=float(S38[lab]["K_th_hz"]), n_rows=len(rows)))
with open(os.path.join(OUT, "sb_dk_v38_table.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(tab[0])); w.writeheader(); w.writerows(tab)
print("%-12s %2s %6s %6s %6s | %8s %8s %8s | %8s %8s | %7s %7s | %6s %6s" % ("dataset", "gr", "T38", "A/Afit", "s38", "K37", "K38", "K38own",
                                                                       "K_R37", "K_R38", "Kthdk37", "Kthdk38", "s37", "rows"))
for t in tab:
    print("%-12s %2s %6.1f %6.3f %6.3f | %8.1f %8.1f %8.1f | %8.1f %8.1f | %7.1f %7.1f | %6.3f %4d" % (t["label"], t["group"], t["T38_mK"],
          t["Area_sum_fW"] / t["Area_fit_fW"], t["s38"], t["K37_Hz"], t["K38_Hz"], t["K38_own_Hz"], t["KR37_med"], t["KR38_med"], t["Kth_dk37"],
          t["Kth_dk38"], t["s37"], t["n_rows"]))
