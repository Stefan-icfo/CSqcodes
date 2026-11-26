import json, datetime
IDX = json.load(open("db_index.json"))
f = lambda t: datetime.datetime.fromtimestamp(t).strftime("%m-%d %H:%M") if t else "?"
th = [r for r in IDX if r["db"]=="CD12_B5_F4v11" and "thermal" in (r["name"] or "").lower()]
print("v11 'thermal' runs: %d" % len(th))
cand = [r for r in th if r["gcs"] and 950 < r["gcs"] < 965]
cand.sort(key=lambda r: abs(r["gcs"]-957.48))
print("nearest to gcs=957.48 mV:")
for r in cand[:12]:
    print("  run %5d  gcs=%8.3f mV  %s  %s" % (r["rid"], r["gcs"], f(r["ts"]), r["name"][:70]))
