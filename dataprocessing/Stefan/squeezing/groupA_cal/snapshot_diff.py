"""flatten the station snapshot of each run (read-only) and print every parameter that is not the same in all of them
usage: python snapshot_diff.py   (runs in RUNS: one row of each group-A ladder and the reference/background runs)"""
import sqlite3, json, datetime, re, sys
R = r"D:/databases CD12_B5_F4/CD12_B5_F4%s.db"
RUNS = [("#1 drive", "v2", 1013), ("#1 therm", "v2", 1185), ("#1 bg", "v2", 1187),
        ("#3 drive", "v4_compacted", 71), ("#3/4 therm", "v4_compacted", 117), ("#3/4 bg", "v4_compacted", 119),
        ("#4 drive", "v4_compacted", 190), ("#5 drive", "v5", 34), ("#6 drive", "v5", 110),
        ("#5/6 therm", "v5", 154), ("#5/6 bg", "v5", 156)]
SKIP = re.compile(r"(\.ts$|raw_value|__class__|full_name|instrument_name|label$|unit$|vals$|post_delay|inter_delay|"
                  r"docstring|name$|^station\.config|\.functions|\.address|\.terminator|\.timeout|IDN|\.status\.|\.stats\.|"
                  r"time$|time_|clockbase|\.system\.|uptime)")


def flat(o, p, out):
    if isinstance(o, dict):
        if "value" in o and ("unit" in o or "label" in o or "__class__" in o):
            out[p] = o["value"]
            return
        for k, v in o.items():
            flat(v, p + "." + k if p else k, out)
    elif isinstance(o, list) and len(o) < 20 and all(not isinstance(v, (dict, list)) for v in o):
        out[p] = tuple(o)


S, T = {}, {}
for lab, db, rid in RUNS:
    con = sqlite3.connect("file:%s?mode=ro" % (R % db), uri=True)
    s, ts, en = con.execute("SELECT r.snapshot, r.run_timestamp, e.name FROM runs r JOIN experiments e ON r.exp_id=e.exp_id "
                            "WHERE r.run_id=?", (rid,)).fetchone()
    out = {}
    flat(json.loads(s)["station"], "", out)
    S[lab] = {k.replace("instruments.", "").replace(".parameters.", ".").replace(".submodules.", ".").replace(".channels.", "."): v
              for k, v in out.items() if not SKIP.search(k)}
    T[lab] = (datetime.datetime.fromtimestamp(ts).strftime("%Y-%m-%d %H:%M"), en)
for lab in S:
    print("%-11s run at %s  %s" % (lab, *T[lab]))
keys = sorted(set().union(*S.values()))
print("\n%d parameters in total; those that differ:\n" % len(keys))
print("%-46s" % "parameter" + "".join("%-12s" % l for l in S))
for k in keys:
    v = [S[l].get(k) for l in S]
    if len(set(map(str, v))) > 1:
        print("%-46s" % k[-46:] + "".join("%-12s" % (("%.7g" % x) if isinstance(x, float) else str(x))[:11] for x in v))
