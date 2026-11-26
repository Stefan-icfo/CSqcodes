"""Index every CD12_B5_F4 database by experiment name (which carries g1-g5, the sensor gate and the
drive amplitude), so conductance sweeps and mechanical drive ladders can be found across files.
Read-only; reads only the runs/experiments tables, never measurement data."""
import sqlite3, glob, os, re, json, datetime, sys

ROOT = r"D:\databases CD12_B5_F4"
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "db_index.json")

G = re.compile(r"g1=(-?[\d.]+),g2=(-?[\d.]+),g3=(-?[\d.]+),g4=(-?[\d.]+),g5=(-?[\d.]+)")
GCS = re.compile(r"gcs=([\d.]+)")
MV = re.compile(r"_([\d.]+)\s*mV on gate")
UV = re.compile(r"(?:drive\s*|_)(\d+)\s*u(?:V)?\b")


def classify(name):
    n = (name or "").lower()
    if "conduct" in n:
        return "cond"
    if "mech" in n:
        return "mech"
    if "psd" in n or "spectrum" in n or "1dcs" in n:
        return "spec"
    return None


rows = []
for db in sorted(glob.glob(os.path.join(ROOT, "CD12_B5_F4*.db"))):
    try:
        con = sqlite3.connect("file:%s?mode=ro" % db.replace("\\", "/"), uri=True, timeout=10)
        con.execute("PRAGMA query_only=1")
        q = ("SELECT r.run_id, e.name, r.run_timestamp FROM runs r "
             "JOIN experiments e ON r.exp_id=e.exp_id")
        got = con.execute(q).fetchall()
        con.close()
    except Exception as e:
        print("SKIP %-40s %s" % (os.path.basename(db), repr(e)[:70]))
        continue
    n = 0
    for rid, name, ts in got:
        c = classify(name)
        if not c:
            continue
        g = G.search(name or "")
        gc = GCS.search(name or "")
        mv = MV.search(name or "")
        uv = UV.search(name or "")
        rows.append(dict(db=os.path.basename(db)[:-3], rid=rid, kind=c, ts=ts,
                         g=[float(x) for x in g.groups()] if g else None,
                         gcs=float(gc.group(1)) if gc else None,
                         mV=float(mv.group(1)) if mv else None,
                         uV=float(uv.group(1)) if uv else None,
                         name=name))
        n += 1
    print("%-40s %6d runs, %5d indexed" % (os.path.basename(db), len(got), n))

json.dump(rows, open(OUT, "w"), indent=0)
print("\nwrote %s: %d entries (%d cond, %d mech, %d spec)"
      % (OUT, len(rows), sum(r["kind"] == "cond" for r in rows),
         sum(r["kind"] == "mech" for r in rows), sum(r["kind"] == "spec" for r in rows)))
