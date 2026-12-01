# -*- coding: utf-8 -*-
"""Survey of all autocorr / background-autocorr trace runs in the CD12 databases: name, length, demod 4 settings,
oscillators, gate voltages (snapshot).  Writes acf_bg_survey.csv."""
import os, glob, json, sqlite3, pandas as pd
import acf_core as A

rows = []
for p in sorted(glob.glob(os.path.join(A.DB_DIR, "*.db"))):
    try:
        c = sqlite3.connect("file:%s?mode=ro" % p, uri=True)
        q = c.execute("select r.run_id, e.name, r.result_table_name, r.run_timestamp, r.snapshot from runs r join experiments e "
                      "on r.exp_id=e.exp_id where lower(e.name) like '%autocorr%'").fetchall()
    except Exception as ex:
        print(os.path.basename(p), "skipped:", ex); continue
    for run, nm, T, ts, sn in q:
        o = dict(db=os.path.basename(p), run=run, name=nm, ts=ts)
        try:
            o["n"] = c.execute('select max(id) from "%s"' % T).fetchone()[0]
        except Exception:
            o["n"] = None
        def walk(x, path=""):
            if isinstance(x, dict):
                for k, v in x.items():
                    if k == "value" and not isinstance(v, (dict, list)):
                        for key, lab in (("demods4/parameters/freq", "d4_f"), ("demods4/parameters/rate", "d4_rate"),
                                         ("demods4/parameters/timeconstant", "d4_tc"), ("demods3/parameters/rate", "d3_rate"),
                                         ("demods3/parameters/timeconstant", "d3_tc"), ("oscs0/parameters/freq", "osc0"),
                                         ("oscs1/parameters/freq", "osc1")):
                            if path.endswith(key):
                                o[lab] = v
                        if path.endswith("dc_constant_V"):
                            o[path.split("/")[-3]] = round(float(v), 5)
                    walk(v, path + "/" + k)
        if sn:
            walk(json.loads(sn))
        rows.append(o)
    c.close()
d = pd.DataFrame(rows)
d.to_csv("acf_bg_survey.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30); pd.set_option("display.max_rows", 500)
print(d.drop(columns=["ts"]).to_string())
