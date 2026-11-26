"""Operating point of the time-trace runs used for the energy-frequency (model-free Kerr) test, from the snapshots."""
import sqlite3, json, datetime
import acf_core as A

SETS = [("CD12_B5_F4v3.db", range(380, 392)), ("CD12_B5_F4v7.db", range(45, 95)),
        ("CD12_B5_F4v8.db", range(1808, 1812)), ("CD12_B5_F4v23_23_10_25_repaired.db", range(55, 156))]


def walk(o, path=""):
    if isinstance(o, dict):
        if "value" in o and not isinstance(o["value"], (dict, list)):
            yield path, o["value"]
        for k, v in o.items():
            yield from walk(v, path + "/" + k)


for db, runs in SETS:
    c = sqlite3.connect("file:%s\\%s?mode=ro" % (A.DB_DIR, db), uri=True)
    last = None
    for r in runs:
        row = c.execute("select r.snapshot, r.run_timestamp, e.name, r.parameters from runs r join experiments e on r.exp_id=e.exp_id "
                        "where r.run_id=?", (r,)).fetchone()
        if not row or not row[0] or "time_param" not in (row[3] or ""):
            continue
        s = dict(walk(json.loads(row[0])["station"]["instruments"]))
        g = lambda k: next((v for p, v in s.items() if p.endswith(k)), None)
        cfg = tuple(round(float(g("ch%02d/parameters/dc_constant_V" % i) or 0), 5) for i in range(1, 8))
        dm = [(i, g("zurich_demods%d/parameters/freq" % i), g("zurich_demods%d/parameters/rate" % i)) for i in (3, 4)]
        key = (cfg, round(float(g("zurich_oscs0/parameters/freq") or 0)), round(float(g("zurich_oscs1/parameters/freq") or 0)))
        if key != last:
            print("%s run %d %s  T %.0f mK  %s" % (db.split("_F4")[1][:4], r, datetime.datetime.fromtimestamp(row[1]).strftime("%m-%d %H:%M"),
                  A.temp_mK(row[1]), row[2][:40]))
            print("    ch01-07 %s  osc0 %.6f osc1 %.6f MHz  demod3 f %.4g rate %.6g | demod4 f %.6g rate %.6g"
                  % (cfg, key[1] / 1e6, key[2] / 1e6, float(dm[0][1] or 0), float(dm[0][2] or 0), float(dm[1][1] or 0), float(dm[1][2] or 0)))
            last = key
        else:
            print("    run %d same config (%s)" % (r, row[2][:30]))
    c.close()
