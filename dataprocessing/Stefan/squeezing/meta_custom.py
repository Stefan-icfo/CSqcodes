"""The interleaved (uncondensed) runs carry custom QCoDeS metadata that the condensed runs do not.
Dump it for every dataset and compare across the K/K_th sign split."""
import json, sqlite3, os, sys
import qcodes as qc
import kerr_fit as K

SIGN = {"1": "same", "5": "same", "6": "same", "7": "same",
        "3": "INV", "4": "INV", "9": "INV", "10": "INV"}


def meta(db, rid):
    qc.config["core"]["db_location"] = db
    qc.initialise_or_create_database_at(db)
    try:
        return dict(qc.load_by_id(rid).metadata)
    except Exception as e:
        return {"__error__": repr(e)[:60]}


rows = {}
for lab, db, bg, ids, th_id, grp, opts in K.DATASETS:
    n = lab.split()[0]
    if n not in SIGN:
        continue
    ids = list(ids)
    d0 = ids[0]
    got = {}
    for off, what in ((0, "drive"), (-1, "drive-1"), (1, "drive+1")):
        m = meta(db, d0 + off)
        got[what] = m
    # thermal and its neighbour too
    got["thermal"] = meta(db, th_id)
    got["thermal-1"] = meta(db, th_id - 1)
    rows[n] = got
    print("\n=== #%s (%s)  %s  drive run %d, thermal %d ===" % (n, SIGN[n], lab, d0, th_id))
    for what, m in got.items():
        keys = [k for k in m if k != "__error__"]
        if "__error__" in m:
            print("   %-10s ERROR %s" % (what, m["__error__"]))
        elif not keys:
            print("   %-10s (no metadata)" % what)
        else:
            print("   %-10s %s" % (what, {k: (str(m[k])[:60]) for k in sorted(keys)}))

json.dump({k: {w: {kk: str(vv) for kk, vv in m.items()} for w, m in v.items()}
           for k, v in rows.items()},
          open(os.path.join(K.HERE, "meta_custom.json"), "w"), indent=1)
print("\nwrote meta_custom.json")

# which keys differ between the two sign groups?
same = [n for n in rows if SIGN[n] == "same"]
inv = [n for n in rows if SIGN[n] == "INV"]
allk = set()
for v in rows.values():
    for m in v.values():
        allk |= {k for k in m if k != "__error__"}
print("\nkeys seen: %s" % sorted(allk))
for what in ("drive", "drive-1", "drive+1", "thermal", "thermal-1"):
    for k in sorted(allk):
        sv = {str(rows[n][what].get(k)) for n in same}
        iv = {str(rows[n][what].get(k)) for n in inv}
        if sv and iv and sv.isdisjoint(iv) and not (sv == {"None"} and iv == {"None"}):
            print("  SEPARATES on %-10s key=%-22s same=%s  INV=%s"
                  % (what, k, sorted(sv)[:3], sorted(iv)[:3]))
