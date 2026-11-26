import qcodes as qc, sqlite3, json, datetime
import kerr_fit as K

V2 = [d[1] for d in K.DATASETS if d[0].startswith("1 ")][0]
qc.initialise_or_create_database_at(V2)


def info(rid):
    con = sqlite3.connect("file:%s?mode=ro" % V2.replace("\\", "/"), uri=True)
    r = con.execute("SELECT r.name, e.name, r.run_timestamp, r.snapshot, r.run_description "
                    "FROM runs r JOIN experiments e ON r.exp_id=e.exp_id WHERE r.run_id=?",
                    (rid,)).fetchone()
    con.close()
    if not r:
        return None
    name, exp, ts, snap, desc = r
    out = dict(rid=rid, name=name, exp=exp,
               t=datetime.datetime.fromtimestamp(ts).strftime("%Y-%m-%d %H:%M") if ts else "?")
    try:
        out["params"] = [(p["name"], p.get("unit", "")) for p in
                         json.loads(desc)["interdependencies"]["paramspecs"]]
    except Exception:
        out["params"] = None
    if snap:
        ins = json.loads(snap)["station"]["instruments"]
        q = next((k for k in ins if "dac" in k.lower()), None)
        sm = ins[q].get("submodules", {}) if q else {}
        out["g"] = [sm.get("ch%02d" % i, {}).get("parameters", {}).get("dc_constant_V", {}).get("value")
                    for i in range(1, 8)]
    return out


print("### conductance runs bracketing dataset 1")
for rid in (894, 1370):
    d = info(rid)
    print("\n%5d  %s  %s" % (rid, d["t"], d["exp"]))
    print("   params: %s" % d["params"])
    print("   gates : %s" % ["%.5g" % v if v is not None else None for v in d["g"]])
    ds = qc.load_by_id(rid)
    p = ds.get_parameter_data()
    for k in p:
        for c in p[k]:
            import numpy as np
            a = np.asarray(p[k][c]).ravel()
            print("      %-28s %-22s n=%d  [%.6g .. %.6g]" % (k, c, a.size, a.min(), a.max()))

print("\n\n### foldover candidates in v2")
for rid in (871, 921, 925):
    d = info(rid)
    if not d:
        print("%5d  MISSING" % rid); continue
    print("\n%5d  %s  %s" % (rid, d["t"], d["exp"]))
    print("   params: %s" % d["params"])
    print("   gates : %s" % ["%.5g" % v if v is not None else None for v in d["g"]])
