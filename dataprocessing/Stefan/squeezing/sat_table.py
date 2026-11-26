"""Per-dataset numbers for the strong-vs-weak note: rows, thermal/driven range, strong side, measured height ratio
against [H] Eq. 12 (coth^2 phi_j from each row's u and dw), outward steps with robust spreads, background side ratio."""
import os, csv, json, numpy as np
import sat_strong_weak as S
from sat_strong_weak_figs import linD

HERE = S.HERE
out = {}
for lab in S.LABS:
    D = S.load(lab)
    L = open(os.path.join(HERE, "rowdata", "rows_%s.csv" % lab.replace(" ", "_"))).read().splitlines()
    dw = float(L[0].split("dw=")[1].split()[0]); nb = float(L[0].split("nbar=")[1]) + 0.5
    st = S.steps(D)
    sl = S.steps(linD(D))
    ok = [i for i, q in enumerate(st) if np.isfinite(q["strong"]) and abs(q["strong"]) < 0.6]
    s = np.array([st[i]["strong"] for i in ok]); w = np.array([st[i]["weak"] for i in ok])
    ls, lw = np.array([sl[i]["strong"] for i in ok]), np.array([sl[i]["weak"] for i in ok])
    w, lw = w[np.isfinite(w) & (np.abs(w) < 0.6)], lw[np.isfinite(w) & (np.abs(w) < 0.6)]
    R = S.analyse(lab, "raw", D)
    r = nb / np.array([q["strong"]["nd"] for q in R["rows"]])
    hr = np.array([q["strong"]["A"] / q["weak"]["A"] for q in R["rows"] if q["weak"]["A"] > 0 and q["weak"]["snr"] >= 5])
    phis = []
    for q in R["rows"]:
        k = int(np.argmin(np.abs(D["drive"] - q["strong"]["drive"])))
        u = float(D["rows"][k]["u_kHz"])
        if (u - dw) > 0 and (3 * u - dw) > 0:
            phis.append(0.25 * np.log((3 * u - dw) / (u - dw)))
    phi = float(np.median(phis)) if phis else np.nan
    iqr = lambda v: (float(np.percentile(v, 75) - np.percentile(v, 25)) / 2) if len(v) > 2 else np.nan
    out[lab] = dict(group=S.GROUP[lab], rows=len(R["rows"]), nstep=len(s), ratio=(float(r.min()), float(r.max())) if len(r) else (np.nan, np.nan),
                    strong="upper" if D["strong"] > 0 else "lower", hr=float(np.median(hr)) if len(hr) else np.nan,
                    phi=phi, coth2=float(1 / np.tanh(phi) ** 2) if np.isfinite(phi) else np.nan,
                    step_s=float(np.median(s)) if len(s) else np.nan, step_s_e=iqr(s),
                    step_w=float(np.median(w)) if len(w) else np.nan, step_w_e=iqr(w), lin_s=float(np.nanmedian(ls)), lin_w=float(np.nanmedian(lw)))
    o = out[lab]
    print("%-12s %s rows %2d steps %2d ratio %.2f-%.2f  strong %s  A_s/A_w %5.1f  coth2phi %5.1f (phi %.2f) | step s %+.3f +-%.3f  w %+.3f +-%.3f | lin s %+.3f w %+.3f" % (
        lab, o["group"], o["rows"], o["nstep"], *o["ratio"], o["strong"], o["hr"], o["coth2"], o["phi"], o["step_s"], o["step_s_e"], o["step_w"], o["step_w_e"], o["lin_s"], o["lin_w"]))
json.dump(out, open(os.path.join(HERE, "rowdata", "sat_table.json"), "w"), indent=1)
