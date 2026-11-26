import json
IDX = json.load(open("db_index.json"))
d = {r["rid"]: r for r in IDX if r["db"]=="CD12_B5_F4v11"}
for rid in (3028, 3030, 3031, 3032, 3033, 2710, 2711, 2712, 2713, 2714, 2715, 2716):
    r = d.get(rid)
    print("%5d  %s" % (rid, (r["name"][:95] if r else "-- not indexed --")))
