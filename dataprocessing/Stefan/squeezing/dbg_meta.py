import qcodes as qc, kerr_fit as K
lab, db, bg, ids, th_id, grp, opts = [d for d in K.DATASETS if d[0].startswith("7 ")][0]
qc.initialise_or_create_database_at(db)
ds = qc.load_by_id(list(ids)[0])
q = ds.snapshot["station"]["instruments"]["QDAC"]
print("QDAC keys:", list(q.keys()))
for k in q:
    if k in ("parameters", "submodules", "channels"):
        sub = q[k]
        print("\n== %s == (%d)" % (k, len(sub)))
        for name, d in list(sub.items())[:60]:
            if isinstance(d, dict) and "value" in d:
                print("   %-24s %-20s %s" % (name, d.get("value"), d.get("unit", "")))
            elif isinstance(d, dict):
                inner = d.get("parameters", {})
                v = {p: inner[p].get("value") for p in inner if p in ("v", "voltage", "dc_constant_V")}
                print("   %-24s %s" % (name, v))
