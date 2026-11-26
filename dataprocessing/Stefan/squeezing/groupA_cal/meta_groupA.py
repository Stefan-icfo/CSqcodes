"""Settings of the group-A ladders and their thermal/background runs, from the run snapshots (sqlite, read-only), checked at
the first, middle and last run of each ladder; avg_num = spectrum bin spacing / rbw (3.353 Hz).  -> meta_groupA.csv"""
import os, sqlite3, json, datetime, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
R = "D:/databases CD12_B5_F4/CD12_B5_F4%s.db"
RUNS = [("#1", "ladder", "v2", 951, 1025), ("#1", "thermal", "v2", 1185, 1185), ("#1", "background", "v2", 1187, 1187),
        ("#3", "ladder", "v4_compacted", 29, 115), ("#3,#4", "thermal", "v4_compacted", 117, 117),
        ("#3,#4", "background", "v4_compacted", 119, 119), ("#4", "ladder", "v4_compacted", 152, 224),
        ("#5", "ladder", "v5", 4, 64), ("#6", "ladder", "v5", 66, 152), ("#5,#6", "thermal", "v5", 154, 154),
        ("#5,#6", "background", "v5", 156, 156)]
Z, SO = "zurich.submodules.", "zurich.submodules.sigouts.channels.zurich_sigouts%d."
KEYS = dict(probe_MHz=Z + "oscs.channels.zurich_oscs0.parameters.freq", drive_MHz=Z + "oscs.channels.zurich_oscs1.parameters.freq",
            probe_mV=SO % 0 + "submodules.amplitudes.channels.zurich_sigouts0_amplitudes0.parameters.value",
            osc4_on=SO % 0 + "submodules.enables.channels.zurich_sigouts0_enables4.parameters.value",
            osc4_mV=SO % 0 + "submodules.amplitudes.channels.zurich_sigouts0_amplitudes4.parameters.value",
            osc4_MHz=Z + "oscs.channels.zurich_oscs4.parameters.freq", out0_overload=SO % 0 + "parameters.over",
            drive_autorange=SO % 1 + "parameters.autorange", ch06_V="QDAC.submodules.ch06.parameters.dc_constant_V",
            MC_mK="Triton.parameters.MC", demod3_rate=Z + "demods.channels.zurich_demods3.parameters.rate")


def get(s, k):
    o = s["station"]["instruments"]
    for p in k.split("."):
        o = o[p]
    return o["value"]


out = []
for ds, kind, db, a, b in RUNS:
    con = sqlite3.connect("file:%s?mode=ro" % (R % db), uri=True)
    ids = sorted({a, (a + b) // 2 // 2 * 2 + a % 2, b})
    vals = []
    for rid in ids:
        s, ts, t = con.execute("SELECT snapshot, run_timestamp, result_table_name FROM runs WHERE run_id=?", (rid,)).fetchone()
        s = json.loads(s); v = {k: get(s, p) for k, p in KEYS.items()}
        f = np.array([r for r, in con.execute('SELECT freq_param FROM "%s" WHERE avg_avg_psd_nodrive IS NOT NULL LIMIT 3' % t)])
        v.update(bin_Hz=float(np.diff(np.sort(f)).min()) if len(f) > 1 else np.nan,
                 date=datetime.datetime.fromtimestamp(ts).strftime("%Y-%m-%d %H:%M"))
        vals.append(v)
    v = dict(vals[0]); v.update(dataset=ds, run=kind, runs="%d-%d" % (a, b) if b != a else str(a))
    v["changes_within"] = ", ".join(k for k in KEYS if len({str(x[k]) for x in vals}) > 1) or "-"
    v["probe_side"] = "above" if v["probe_MHz"] > v["drive_MHz"] else "below"
    v["avg_num"] = v["bin_Hz"] / 3.353
    for k in ("probe_MHz", "drive_MHz", "osc4_MHz"):
        v[k] /= 1e6
    for k in ("probe_mV", "osc4_mV"):
        v[k] *= 1e3
    v["MC_mK"] *= 1e3
    out.append(v)
t = pd.DataFrame(out)[["dataset", "run", "runs", "date", "probe_side", "probe_MHz", "probe_mV", "drive_MHz", "osc4_on", "osc4_mV",
                       "osc4_MHz", "out0_overload", "drive_autorange", "ch06_V", "MC_mK", "demod3_rate", "bin_Hz", "avg_num", "changes_within"]]
pd.set_option("display.width", 260); pd.set_option("display.max_columns", 30)
print(t.round(4).to_string(index=False))
t.to_csv(os.path.join(HERE, "meta_groupA.csv"), index=False)
