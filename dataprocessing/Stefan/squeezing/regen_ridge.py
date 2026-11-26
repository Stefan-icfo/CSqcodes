# -*- coding: utf-8 -*-
"""Redraw ridge_<label>.png (heatmap + tracked satellites, now with a colour scale) from the stored
row fits, so the figure can be restyled without re-running the ridge tracker."""
import os, csv, json, numpy as np
import kerr_fit as K

ROW = os.path.join(K.HERE, "rowdata")
SJ = os.path.join(K.HERE, "satfit_rows.json")
STACK = json.load(open(SJ)) if os.path.exists(SJ) else {}
if not STACK:
    print("no satfit_rows.json -- run sat_asym.py first if you want the composite rows marked")
for d in K.DATASETS:
    lab = d[0]
    f = os.path.join(ROW, "rows_%s.csv" % lab.replace(" ", "_"))
    if not os.path.exists(f):
        print("no rowdata for", lab); continue
    x, spec, drives, x_th, y_th, ts = K.cached(os.path.basename(d[1])[:-3], d[1], d[2],
                                               list(d[3]), d[4])
    fF, _ = K.find_tone(x, spec)
    rows = {}
    for r in csv.DictReader(open(f).readlines()[1:]):
        j = int(np.argmin(np.abs(drives - float(r["drive_uV"]))))
        rows[j] = (float(r["wsat_kHz"]), float(r["Gsat_kHz"]), float(r["I_minus_fW"]),
                   float(r["I_plus_fW"]), 0, 0, 0, int(float(r["n_sidebands"])))
    s = STACK.get(lab) or {}
    K.plot_ridge(lab, x, spec, drives, fF, rows,
                 stack_drives=s.get("band"), mark_row=s.get("row"))
    print("wrote ridge_%s.png  (%d of %d rows fitted, band %d, row %s)"
          % (lab.replace(" ", "_"), len(rows), len(drives), len(s.get("band") or []),
             "%.0f uV" % s["row"] if s.get("row") else "none"))
