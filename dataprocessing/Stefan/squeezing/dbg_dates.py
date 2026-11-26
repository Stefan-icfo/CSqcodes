import sqlite3, datetime, os
import kerr_fit as K
for lab, db, bg, ids, th_id, grp, opts in K.DATASETS:
    ids = list(ids)
    con = sqlite3.connect("file:%s?mode=ro" % db.replace("\\", "/"), uri=True)
    q = "SELECT run_id, run_timestamp, exp_id FROM runs WHERE run_id IN (?,?,?)"
    r = dict((a, (b, c)) for a, b, c in con.execute(q, (ids[0], th_id, bg)))
    con.close()
    f = lambda t: datetime.datetime.fromtimestamp(t).strftime("%Y-%m-%d %H:%M") if t else "?"
    print("%-14s %-22s drive %s   thermal %s" % (lab, os.path.basename(db)[:-3],
          f(r.get(ids[0], (None,))[0]), f(r.get(th_id, (None,))[0])))
