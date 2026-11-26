"""Gate voltages (QDAC ch01..ch07, 5 s.f.) and the thermal/background run ids for each dataset.
Also checks the thermal reference was taken at the same gates as the driven sweep, since the
calibration assumes it was.  Read-only on the databases."""
import sqlite3, json, csv, os
import kerr_fit as K

NCH = 7


def gates(db, run_id):
    con = sqlite3.connect("file:%s?mode=ro" % db.replace("\\", "/"), uri=True)
    try:
        for rid in (run_id, run_id - 1):
            r = con.execute("SELECT snapshot FROM runs WHERE run_id=?", (rid,)).fetchone()
            if not r or not r[0]:
                continue
            ins = json.loads(r[0])["station"]["instruments"]
            q = next((k for k in ins if "dac" in k.lower()), None)
            sm = ins[q].get("submodules", {}) if q else {}
            g = [sm.get("ch%02d" % i, {}).get("parameters", {}).get("dc_constant_V", {}).get("value")
                 for i in range(1, NCH + 1)]
            if any(v is not None for v in g):
                return [None if v is None else float(v) for v in g], rid
    finally:
        con.close()
    return [None] * NCH, None


def fmt(v):
    return "--" if v is None else "%.5g" % v


rows = []
for lab, db, bg, ids, th_id, grp, opts in K.DATASETS:
    ids = list(ids)
    gd, src_d = gates(db, ids[0])
    gt, src_t = gates(db, th_id)
    gb, src_b = gates(db, bg)
    same = all(a is not None and b is not None and abs(a - b) < 1e-6 for a, b in zip(gd, gt))
    rows.append(dict(label=lab, group=grp, db=os.path.basename(db)[:-3],
                     drive_first=ids[0], drive_last=ids[-1], n_drive=len(ids),
                     thermal_run=th_id, bg_run=bg,
                     snap_drive=src_d, snap_thermal=src_t, snap_bg=src_b,
                     gates_drive=gd, gates_thermal=gt, gates_bg=gb, gates_match=same))
    print("%-14s %-18s drive %4d-%4d  thermal %4d  bg %4d   gates match: %s"
          % (lab, os.path.basename(db)[:-3], ids[0], ids[-1], th_id, bg, same))
    print("    driven  ch01-07: %s" % "  ".join(fmt(v) for v in gd))
    print("    thermal ch01-07: %s" % "  ".join(fmt(v) for v in gt))
    if not same:
        d = ["ch%02d %s->%s" % (i + 1, fmt(a), fmt(b)) for i, (a, b) in enumerate(zip(gd, gt))
             if not (a is not None and b is not None and abs(a - b) < 1e-6)]
        print("    DIFFER: %s" % "; ".join(d))

with open(os.path.join(K.HERE, "gate_table.csv"), "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["dataset", "group", "db", "drive_first", "drive_last", "n_drive", "thermal_run",
                "bg_run", "gates_match"] + ["drive_ch%02d" % i for i in range(1, NCH + 1)]
               + ["thermal_ch%02d" % i for i in range(1, NCH + 1)])
    for r in rows:
        w.writerow([r["label"], r["group"], r["db"], r["drive_first"], r["drive_last"], r["n_drive"],
                    r["thermal_run"], r["bg_run"], int(r["gates_match"])]
                   + [fmt(v) for v in r["gates_drive"]] + [fmt(v) for v in r["gates_thermal"]])
print("\nwrote gate_table.csv")

# LaTeX fragment: one row per dataset, only the channels that are ever non-zero
live = [i for i in range(NCH) if any(r["gates_drive"][i] not in (None, 0.0) for r in rows)]
with open(os.path.join(K.HERE, "gate_table.tex"), "w") as fh:
    fh.write("\\begin{tabular}{@{}ll" + "r" * (len(live) + 2) + "@{}}\n\\toprule\n")
    fh.write(" & grp & " + " & ".join("ch%02d" % (i + 1) for i in live)
             + " & thermal & bg\\\\\n\\midrule\n")
    for r in rows:
        n = r["label"].split()[0]
        fh.write("\\#%s & %s & %s & %d & %d\\\\\n"
                 % (n, r["group"], " & ".join("$%s$" % fmt(r["gates_drive"][i]) for i in live),
                    r["thermal_run"], r["bg_run"]))
    fh.write("\\bottomrule\n\\end{tabular}\n")
print("wrote gate_table.tex  (live channels: %s)" % [i + 1 for i in live])
