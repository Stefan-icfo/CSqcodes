import json, datetime, re
IDX = json.load(open("db_index.json"))
f = lambda t: datetime.datetime.fromtimestamp(t).strftime("%Y-%m-%d %H:%M") if t else "?"
hits = [r for r in IDX if re.search(r"powersweep|g4dot", r["name"] or "", re.I)]
print("index hits for 'powersweep' or 'g4dot': %d" % len(hits))
seen = {}
for r in hits:
    seen.setdefault((r["db"], r["gcs"]), []).append(r)
for (db, gcs), rr in sorted(seen.items()):
    rr.sort(key=lambda r: r["rid"])
    amps = sorted({r["mV"] for r in rr if r["mV"] is not None})
    print("  %-24s gcs=%-9s n=%3d runs %d..%d  %s  drives %s" %
          (db, gcs, len(rr), rr[0]["rid"], rr[-1]["rid"], f(rr[0]["ts"]),
           ("%.3g..%.3g mV (%d)" % (min(amps), max(amps), len(amps))) if amps else "-"))
    print("     e.g. %s" % rr[0]["name"][:95])
