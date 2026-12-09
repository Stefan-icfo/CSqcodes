"""Main-text heatmap (kerr_fit.plot_ridge, tracked rows of kerr_v37/rowdata) with the irregular-sideband rows shaded as in the
B-D memo test figures. Usage: python bd_ridge.py 10 -> bdl_ridge_10.png"""
import os, sys, numpy as np
import sb_dk_fit as SB
KF, n = SB.KF, sys.argv[1]; LAB = [l for l in SB.LABELS if l.split()[0] == n][0]; IRR = {"10": 29.6}      # mV, as bd_local.py
_, db, bg, ids, tid, _, _ = [d for d in KF.DATASETS if d[0] == LAB][0]
x, spec, drives = KF.cached(os.path.basename(db)[:-3], db, bg, ids, tid)[:3]
rows = {int(np.where(drives == int(q["drive_uV"]))[0][0]): [float(q[k]) for k in ("wsat_kHz", "Gsat_kHz", "I_minus_fW", "I_plus_fW")]
        + [0, 0, 0, int(q["n_sidebands"])] for q in SB.rows_csv(LAB)[1]}
d = np.sort(drives); b = np.sqrt(d[d <= IRR[n] * 1e3][-1] * d[d > IRR[n] * 1e3][0])          # between the last regular and first irregular row
KF.FIGS = SB.HERE
KF.plot_ridge(LAB, x, spec, drives, KF.find_tone(x, spec)[0], rows, shade=(b, "irregular sidebands (> %.0f mV)" % IRR[n]))
os.replace(os.path.join(SB.HERE, "ridge_%s.png" % LAB.replace(" ", "_")), os.path.join(SB.HERE, "bdl_ridge_%s.png" % n))
