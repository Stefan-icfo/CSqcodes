import json
IDX = json.load(open("db_index.json"))
d = {r["rid"]: r for r in IDX if r["db"]=="CD12_B5_F4v9"}
for rid in (376, 380, 400, 412, 416):
    r = d.get(rid)
    print("%5d  drive=%-7s gcs=%-9s %s" % (rid, r["mV"] if r else "-", r["gcs"] if r else "-",
                                           (r["name"][:88] if r else "not indexed")))
