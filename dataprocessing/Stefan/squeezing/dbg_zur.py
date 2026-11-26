import sqlite3, json
import kerr_fit as K
db = [d[1] for d in K.DATASETS if d[0].startswith("1 ")][0]
con = sqlite3.connect("file:%s?mode=ro" % db.replace("\\","/"), uri=True)
snap = con.execute("SELECT snapshot FROM runs WHERE run_id=951").fetchone()[0]
sm = json.loads(snap)["station"]["instruments"]["zurich"]["submodules"]
for grp in ("demods", "oscs", "sigouts", "sigins"):
    ch = sm[grp]["channels"]
    print("\n===", grp, "-> %d channels, type %s" % (len(ch), type(ch).__name__))
    items = ch.items() if isinstance(ch, dict) else enumerate(ch)
    for i, (name, d) in enumerate(items):
        if not isinstance(d, dict):
            print("  ", name, d); continue
        p = d.get("parameters", {})
        vals = {k: p[k].get("value") for k in p if p[k].get("value") is not None}
        print("  [%s] %s" % (name, {k: vals[k] for k in list(vals)[:14]}))
        if i >= 3:
            print("   ... (%d more)" % (len(ch) - 4)); break
con.close()
