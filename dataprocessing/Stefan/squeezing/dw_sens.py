# -*- coding: utf-8 -*-
"""How much does K move if the mode frequency f0 -- and so delta_omega = fF - f0 -- is wrong?

fF is read off the spectrum and is exact; f0 comes from the thermal fit, on a line that is broad,
skewed and can drift between the thermal run and the drive ladder.  Route A inverts
u = [2*dw + sqrt(dw^2 + 3*wj^2)]/3, so du/d(dw) = [2 + dw/sqrt(dw^2+3wj^2)]/3, which is between 1/3
and 1 always.  A shift of the mode frequency therefore moves u by about the same amount, and
dK/K ~ d(dw)/u ~ sqrt(3)*d(dw)/wj when |dw| << wj."""
import os, csv, json, numpy as np
import kerr_fit as K

ROW = os.path.join(K.HERE, "rowdata")
SUM = {r["label"]: r for r in csv.DictReader(open(os.path.join(K.HERE, "kerr_summary.csv")))}


def kmean(w, nd, dw):
    u = (2 * dw + np.sqrt(dw ** 2 + 3 * w ** 2)) / 3
    k = np.where(u > 0, u * 1e3 / nd, np.nan)
    return np.nanmean(k)


out = {}
print("%-13s %8s %8s %7s %8s %9s   %s" %
      ("dataset", "dw kHz", "G kHz", "dw/G", "wj kHz", "du/d(dw)", "dK/K for f0 off by 0.5G / 1G"))
for d in K.DATASETS:
    lab = d[0]
    f = os.path.join(ROW, "rows_%s.csv" % lab.replace(" ", "_"))
    if lab not in SUM or not os.path.exists(f):
        continue
    rows = [r for r in csv.DictReader(open(f).readlines()[1:]) if r["in_K_mean"] == "1"]
    if len(rows) < 2:
        continue
    w = np.array([float(r["wsat_kHz"]) for r in rows])
    nd = np.array([float(r["n_d"]) for r in rows])
    dw = float(SUM[lab]["delta_omega_kHz"])
    G = float(SUM[lab]["Gamma_kHz"])
    k0 = kmean(w, nd, dw)
    sens = (2 + dw / np.sqrt(dw ** 2 + 3 * np.median(w) ** 2)) / 3
    rel = []
    for fr in (0.5, 1.0):
        hi = kmean(w, nd, dw + fr * G)
        lo = kmean(w, nd, dw - fr * G)
        rel.append(max(abs(hi - k0), abs(lo - k0)) / abs(k0))
    out[lab] = dict(dw_kHz=dw, G_kHz=G, K0=k0, rel_half=rel[0], rel_one=rel[1],
                    sens=float(sens), wj_med=float(np.median(w)))
    print("%-13s %8.3f %8.3f %7.2f %8.2f %9.2f   %5.1f %% / %5.1f %%"
          % (lab, dw, G, dw / G, np.median(w), sens, 100 * rel[0], 100 * rel[1]))

p = os.path.join(K.HERE, "dw_sens.json")
json.dump(out, open(p, "w"), indent=1)
print("\nwrote", p)
