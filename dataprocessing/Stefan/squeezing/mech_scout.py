"""List the 'simple_mech' drive sweeps in v2 with their drive amplitude and sensor-gate position,
to see whether any set forms a usable foldover ladder at dataset 1's sit position."""
import sqlite3, json, re, datetime
import kerr_fit as K

V2 = [d[1] for d in K.DATASETS if d[0].startswith("1 ")][0]
con = sqlite3.connect("file:%s?mode=ro" % V2.replace("\\", "/"), uri=True)
rows = con.execute("SELECT r.run_id, e.name, r.run_timestamp, r.snapshot FROM runs r "
                   "JOIN experiments e ON r.exp_id=e.exp_id WHERE r.run_id BETWEEN 820 AND 960 "
                   "ORDER BY r.run_id").fetchall()
amp = re.compile(r"_([\d.]+)mV on gate")
gcs = re.compile(r"gcs=([\d.]+)")
print("%5s %10s %10s %-22s %s" % ("run", "drive_mV", "gcs", "time", "experiment"))
for rid, en, ts, snap in rows:
    if "mech" not in (en or "").lower():
        continue
    a = amp.search(en)
    g = gcs.search(en)
    t = datetime.datetime.fromtimestamp(ts).strftime("%m-%d %H:%M") if ts else "?"
    print("%5d %10s %10s %-22s %s" % (rid, a.group(1) if a else "?", g.group(1) if g else "?", t, en[:60]))
con.close()
