import json, datetime
IDX = json.load(open("db_index.json"))
f = lambda t: datetime.datetime.fromtimestamp(t).strftime("%m-%d %H:%M") if t else "?"
v = [r for r in IDX if r["db"]=="CD12_B5_F4v11" and "background" in (r["name"] or "").lower()]
print("v11 background runs: %d" % len(v))
near = sorted(v, key=lambda r: abs(r["rid"]-2712))[:8]
for r in near:
    print("  run %5d (d=%+5d)  %s  %s" % (r["rid"], r["rid"]-2712, f(r["ts"]), r["name"][:80]))
