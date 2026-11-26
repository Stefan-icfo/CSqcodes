# -*- coding: utf-8 -*-
"""Group the non-readout _demodtimetrace runs by actual measurement configuration.

The runs table carries almost no metadata for these runs (only filter_bw), so the configuration
is read from the QCoDeS snapshot: the seven QDAC gate voltages, the two mechanical oscillator
frequencies, and the settings of the demodulator that supplies x/y.  Runs sharing all of these
were taken in the same configuration and may be combined.
"""
import os, re, json, sqlite3, time, warnings, numpy as np
warnings.filterwarnings("ignore")
D = r"D:\databases CD12_B5_F4"
GROUPS, OUT = "acf_groups.json", "acf_configs.json"
SKIP = ("fidelity", "decaytime", "signalto", "test")
GATES = ["ch0%d" % i for i in range(1, 8)]


def walk(o, path=""):
    if isinstance(o, dict):
        if "value" in o and not isinstance(o["value"], (dict, list)):
            yield path, o["value"]
        for k, v in o.items():
            if k != "value":
                yield from walk(v, path + "/" + str(k))
    elif isinstance(o, list):
        for i, v in enumerate(o):
            yield from walk(v, path + "/%d" % i)


def config(snap):
    j = json.loads(snap)
    g = {}
    for p, v in walk(j):
        if p.endswith("/parameters/dc_constant_V"):
            ch = p.split("/")[-3]
            if ch in GATES:
                g[ch] = round(float(v), 5)
        elif re.search(r"zurich_oscs[01]/parameters/freq$", p):
            g["osc" + p.split("zurich_oscs")[1][0]] = round(float(v), 0)
        elif re.search(r"zurich_demods3/parameters/(freq|timeconstant|rate|order)$", p):
            g["d3_" + p.split("/")[-1]] = round(float(v), 6)
    return g


groups = json.load(open(GROUPS))
keys = [k for k in groups if "demodtimetrace" in k.lower()
        and not any(s in k.lower() for s in SKIP)]
rows, t0 = [], time.time()
for i, k in enumerate(keys):
    db = k.split("|", 1)[0]
    c = sqlite3.connect("file:%s\%s?mode=ro" % (D, db), uri=True)
    for run in groups[k]:
        try:
            s = c.execute("select snapshot from runs where run_id=?", (run,)).fetchone()[0]
            cfg = config(s)
        except Exception:
            continue
        rows.append(dict(db=db, run=run, **cfg))
    c.close()
    print("  [%d/%d] %-54s %d runs, %.1f min"
          % (i + 1, len(keys), k.split("|", 1)[1][:54], len(groups[k]),
             (time.time() - t0) / 60))
fields = GATES + ["osc0", "osc1", "d3_freq", "d3_timeconstant"]
buckets = {}
for r in rows:
    key = (r["db"],) + tuple(r.get(f) for f in fields)
    buckets.setdefault(key, []).append(r["run"])
print("\n%d runs, %d distinct configurations\n" % (len(rows), len(buckets)))
print("%-24s %5s %9s %9s %12s %12s  %s"
      % ("db", "runs", "ch06(V)", "ch02(V)", "osc0(MHz)", "osc1(MHz)", "run range"))
big = sorted(buckets.items(), key=lambda kv: -len(kv[1]))
for key, runs in big[:15]:
    db = key[0]
    d = dict(zip(fields, key[1:]))
    f = lambda x: ("%.6g" % x) if x is not None else "-"
    print("%-24s %5d %9s %9s %12s %12s  %d..%d"
          % (db[:24], len(runs), f(d["ch06"]), f(d["ch02"]),
             f(d["osc0"] / 1e6 if d["osc0"] else None),
             f(d["osc1"] / 1e6 if d["osc1"] else None), min(runs), max(runs)))
json.dump([{"db": key[0], **dict(zip(fields, key[1:])), "runs": sorted(runs)}
           for key, runs in big], open(OUT, "w"), indent=1)
print("\nwrote", OUT)
