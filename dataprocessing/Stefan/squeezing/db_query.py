"""Two queries against db_index.json:
  (a) nearest conductance sweep in TIME at matching gates for each dataset, across all databases
  (b) mechanical drive ladders: >=4 distinct drive amplitudes at one gate configuration, close in time
"""
import json, os, datetime, itertools, sys, sqlite3
import gate_table
import kerr_fit as K

IDX = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "db_index.json")))
f = lambda t: datetime.datetime.fromtimestamp(t).strftime("%Y-%m-%d %H:%M") if t else "?"


def gmatch(a, b, tol=2e-3):
    """Names carry g1-g5 at 3-5 s.f., so compare loosely; 2 mV is far tighter than the peak spacing."""
    return a and b and all(abs(x - y) < tol for x, y in zip(a, b))


# ---- (a) conductance sweeps at each dataset's gate configuration, across databases -------------
print("=" * 92)
print("(a) nearest conductance sweep at matching gates, searched across ALL databases")
print("=" * 92)
cond = [r for r in IDX if r["kind"] == "cond" and r["g"] and r["ts"]]
for lab, db, bg, ids, th_id, grp, opts in K.DATASETS:
    n = lab.split()[0]
    if n in ("2", "8"):
        continue
    ids = list(ids)
    dbn = os.path.basename(db)[:-3]
    gref, _ = gate_table.gates(db, ids[0])          # from the run's own snapshot, full precision
    gref = gref[:5]
    con = sqlite3.connect("file:%s?mode=ro" % db.replace("\\", "/"), uri=True)
    ts0 = con.execute("SELECT run_timestamp FROM runs WHERE run_id=?", (ids[0],)).fetchone()[0]
    con.close()
    if gref[0] is None or ts0 is None:
        print("\n#%-3s  cannot resolve gates/time" % n)
        continue
    same = [r for r in cond if gmatch(gref, r["g"])]
    before = sorted([r for r in same if r["ts"] <= ts0], key=lambda r: r["ts"])
    after = sorted([r for r in same if r["ts"] > ts0], key=lambda r: r["ts"])
    print("\n#%-3s  %s  g=%s" % (n, f(ts0), ["%.5g" % v for v in gref]))
    for lbl, seq in (("before", before[-1:]), ("after", after[:1])):
        if not seq:
            print("   %-6s none" % lbl); continue
        r = seq[0]
        dt = (r["ts"] - ts0) / 3600.0
        print("   %-6s %-22s run %5d  %s  (%+.1f h)%s"
              % (lbl, r["db"], r["rid"], f(r["ts"]), dt,
                 "" if r["db"] == dbn else "   [different database]"))

# ---- (b) mechanical drive ladders ---------------------------------------------------------------
print("\n\n" + "=" * 92)
print("(b) mechanical drive ladders: >=4 distinct drive amplitudes, same gates+gcs, within 6 h")
print("=" * 92)
mech = [r for r in IDX if r["kind"] == "mech" and r["mV"] is not None and r["ts"]]
key = lambda r: (r["db"], r["gcs"], tuple(round(v, 5) for v in r["g"]) if r["g"] else None)
mech.sort(key=lambda r: (key(r), r["ts"]))
ladders = []
for k, grp in itertools.groupby(mech, key=key):
    grp = list(grp)
    cur = [grp[0]]
    for r in grp[1:]:
        if r["ts"] - cur[-1]["ts"] <= 6 * 3600:
            cur.append(r)
        else:
            ladders.append((k, cur)); cur = [r]
    ladders.append((k, cur))
good = []
for k, L in ladders:
    amps = sorted({r["mV"] for r in L})
    if len(amps) >= 4:
        good.append((k, L, amps))
good.sort(key=lambda x: -len(x[2]))
print("%d ladders with >=4 drive levels\n" % len(good))
for k, L, amps in good[:25]:
    db, gcs, g = k
    print("%-22s gcs=%-9s n=%2d drives %.3g..%.3g mV (x%.0f)  runs %d-%d  %s"
          % (db, "%.5f" % gcs if gcs else "?", len(amps), min(amps), max(amps),
             max(amps) / min(amps) if min(amps) else 0,
             min(r["rid"] for r in L), max(r["rid"] for r in L), f(L[0]["ts"])))
    if g:
        print("      g1-g5 = %s" % ["%.5g" % v for v in g])
