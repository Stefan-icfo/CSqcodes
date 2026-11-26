import json, os, datetime
IDX = json.load(open("db_index.json"))
f = lambda t: datetime.datetime.fromtimestamp(t).strftime("%m-%d %H:%M") if t else "?"
# spectra in v11 around the ladder, with their gcs
s = [r for r in IDX if r["db"]=="CD12_B5_F4v11" and r["kind"]=="spec" and 2900 < r["rid"] < 3200]
print("v11 spec runs 2900-3200: %d" % len(s))
seen = {}
for r in sorted(s, key=lambda r: r["rid"]):
    g = r["gcs"]
    seen.setdefault(g, []).append(r["rid"])
for g, rr in sorted(seen.items(), key=lambda kv: (kv[0] is None, kv[0])):
    print("  gcs=%-10s n=%3d  runs %d..%d" % (g, len(rr), min(rr), max(rr)))
print()
for r in sorted(s, key=lambda r: r["rid"])[:6]:
    print("  %5d gcs=%s  %s" % (r["rid"], r["gcs"], r["name"][:95]))
