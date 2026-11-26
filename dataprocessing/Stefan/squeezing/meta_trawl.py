"""Dump per-run metadata for the drive ladders, including the in-between (even) runs that the
analysis skips, looking for anything that separates the datasets where sign(K)=sign(K_th) from
those where it does not.  Read-only."""
import sqlite3, json, sys, os
import kerr_fit as K

SIGN = {"1": "same", "5": "same", "6": "same", "7": "same",
        "3": "INV", "4": "INV", "9": "INV", "10": "INV"}


def runs_meta(db, rids):
    con = sqlite3.connect("file:%s?mode=ro" % db.replace("\\", "/"), uri=True)
    out = {}
    for rid in rids:
        r = con.execute("SELECT name, exp_id, run_timestamp, snapshot FROM runs WHERE run_id=?",
                        (rid,)).fetchone()
        if not r:
            continue
        name, exp_id, ts, snap = r
        d = dict(name=name, exp_id=exp_id, ts=ts)
        if snap:
            ins = json.loads(snap)["station"]["instruments"]
            z = next((k for k in ins if "zur" in k.lower()), None)
            if z:
                sm = ins[z].get("submodules", {})
                for dm in sorted(k for k in sm if k.startswith("demod")):
                    p = sm[dm].get("parameters", {})
                    g = lambda n: p.get(n, {}).get("value")
                    d[dm] = dict(tc=g("timeconstant"), order=g("order"), rate=g("rate"),
                                 freq=g("frequency"), en=g("streaming") or g("enable"))
                for og in sorted(k for k in sm if k.startswith("oscs") or k.startswith("osc")):
                    p = sm[og].get("parameters", {})
                    d[og] = p.get("freq", {}).get("value")
                for sg in sorted(k for k in sm if k.startswith("sigout")):
                    p = sm[sg].get("parameters", {})
                    d[sg] = dict(amp=p.get("amplitude0", {}).get("value") or
                                 p.get("amplitude1", {}).get("value"),
                                 range=p.get("range", {}).get("value"),
                                 on=p.get("on", {}).get("value"))
        # parameter (column) names of the run
        try:
            desc = con.execute("SELECT run_description FROM runs WHERE run_id=?", (rid,)).fetchone()[0]
            d["params"] = sorted(p["name"] for p in json.loads(desc)["interdependencies"]["paramspecs"])
        except Exception:
            d["params"] = None
        out[rid] = d
    con.close()
    return out


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "structure"
    if which == "structure":
        lab, db, bg, ids, th_id, grp, opts = [d for d in K.DATASETS if d[0].startswith("1 ")][0]
        rids = [951, 952, 953, 954, 957, 958, 959, 960, 1185, 1187]
        m = runs_meta(db, rids)
        for rid in rids:
            d = m.get(rid)
            if not d:
                print("%5d  MISSING" % rid); continue
            print("\n%5d  exp=%-4s  %s" % (rid, d["exp_id"], d["name"]))
            print("       params: %s" % (d["params"],))
            for k in sorted(d):
                if k.startswith(("demod", "osc", "sigout")):
                    print("       %-8s %s" % (k, d[k]))
