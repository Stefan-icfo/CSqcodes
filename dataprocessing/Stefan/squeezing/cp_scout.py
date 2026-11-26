"""Find the conductance ('sit position') runs bracketing each dataset's drive ladder."""
import sqlite3, json, os, datetime, sys
import kerr_fit as K

NCH = 7


def rows(db):
    con = sqlite3.connect("file:%s?mode=ro" % db.replace("\\", "/"), uri=True)
    try:
        return con.execute("SELECT run_id, name, exp_id, run_timestamp FROM runs ORDER BY run_id").fetchall()
    finally:
        con.close()


def expname(db, rid):
    con = sqlite3.connect("file:%s?mode=ro" % db.replace("\\", "/"), uri=True)
    try:
        r = con.execute("SELECT e.name FROM runs r JOIN experiments e ON r.exp_id=e.exp_id "
                        "WHERE r.run_id=?", (rid,)).fetchone()
        return r[0] if r else None
    finally:
        con.close()


nums = sys.argv[1:] or None
for lab, db, bg, ids, th_id, grp, opts in K.DATASETS:
    if nums and lab.split()[0] not in nums:
        continue
    ids = list(ids)
    lo, hi = ids[0], max(ids[-1], th_id, bg)
    allr = rows(db)
    cond = []
    for rid, name, exp_id, ts in allr:
        en = expname(db, rid) or ""
        if "conduct" in en.lower() or "conduct" in (name or "").lower():
            cond.append((rid, en, ts))
    before = [c for c in cond if c[0] < lo]
    after = [c for c in cond if c[0] > hi]
    f = lambda t: datetime.datetime.fromtimestamp(t).strftime("%Y-%m-%d %H:%M") if t else "?"
    print("\n=== %s  (drives %d-%d, thermal %d, bg %d) ===" % (lab, ids[0], ids[-1], th_id, bg))
    print("  %d conductance runs in %s" % (len(cond), os.path.basename(db)))
    for c in before[-2:]:
        print("   before: %5d  %-45s %s" % (c[0], c[1][:45], f(c[2])))
    for c in after[:2]:
        print("   after : %5d  %-45s %s" % (c[0], c[1][:45], f(c[2])))
