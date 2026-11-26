"""Compare instrument metadata across datasets, grouped by whether sign(K) == sign(K_th).
Prints every field that is not constant across all datasets, so any candidate separator shows up."""
import sqlite3, json, os
import kerr_fit as K

SIGN = {"1": "same", "5": "same", "6": "same", "7": "same",
        "3": "INV", "4": "INV", "9": "INV", "10": "INV"}


def zur(db, rid):
    con = sqlite3.connect("file:%s?mode=ro" % db.replace("\\", "/"), uri=True)
    try:
        r = con.execute("SELECT snapshot FROM runs WHERE run_id=?", (rid,)).fetchone()
        if not r or not r[0]:
            return {}
        sm = json.loads(r[0])["station"]["instruments"]["zurich"]["submodules"]
        out = {}
        for grp, keys in (("demods", ("timeconstant", "order", "rate", "sinc", "oscselect",
                                      "adcselect", "harmonic", "enable", "freq")),
                          ("oscs", ("freq",)),
                          ("sigins", ("range", "ac", "imp50", "scaling", "diff", "autorange")),
                          ("sigouts", ("range", "on", "imp50", "offset", "autorange"))):
            ch = sm[grp]["channels"]
            for name, d in ch.items():
                p = d.get("parameters", {})
                for k in keys:
                    if k in p and p[k].get("value") is not None:
                        out["%s.%s" % (name.replace("zurich_", ""), k)] = p[k]["value"]
        return out
    finally:
        con.close()


rows = {}
for lab, db, bg, ids, th_id, grp, opts in K.DATASETS:
    n = lab.split()[0]
    if n not in SIGN:
        continue
    ids = list(ids)
    rows[n] = dict(drive=zur(db, ids[0]), thermal=zur(db, th_id), bg=zur(db, bg), grp=grp)

order = [n for n in ("1", "5", "6", "7", "3", "4", "9", "10") if n in rows]
keys = sorted(set().union(*[set(rows[n]["drive"]) for n in order]))

print("Fields that differ across datasets (drive run).  Groups: same = %s ; INV = %s\n"
      % ([n for n in order if SIGN[n] == "same"], [n for n in order if SIGN[n] == "INV"]))
print("%-28s %s" % ("field", "  ".join("%-14s" % ("#%s(%s)" % (n, SIGN[n][:3])) for n in order)))
nsep = 0
for k in keys:
    v = [rows[n]["drive"].get(k) for n in order]
    if len(set(map(str, v))) == 1:
        continue
    same_v = set(str(rows[n]["drive"].get(k)) for n in order if SIGN[n] == "same")
    inv_v = set(str(rows[n]["drive"].get(k)) for n in order if SIGN[n] == "INV")
    sep = "  <== SEPARATES" if same_v.isdisjoint(inv_v) else ""
    if sep:
        nsep += 1
    print("%-28s %s%s" % (k, "  ".join("%-14.6g" % x if isinstance(x, (int, float)) else "%-14s" % x
                                       for x in v), sep))
print("\n%d field(s) separate the two groups cleanly." % nsep)

print("\n\nThermal-vs-drive mismatches within each dataset (calibration assumes these agree):")
for n in order:
    d, t = rows[n]["drive"], rows[n]["thermal"]
    diff = [(k, d.get(k), t.get(k)) for k in keys
            if k in d and k in t and str(d[k]) != str(t[k])]
    diff = [x for x in diff if not x[0].startswith("oscs")]      # osc freq legitimately differs
    print("  #%-3s %-4s %s" % (n, SIGN[n], "none" if not diff else
          "; ".join("%s %s->%s" % (k, a, b) for k, a, b in diff[:6])))
