# -*- coding: utf-8 -*-
"""Inventory of directly-driven (foldover / power-sweep) mechanical datasets across every CD12 db,
each paired with the nearest undriven thermal PSD at a matching charge-sensor setpoint.
Pure SQL on the runs/experiments tables, read-only.  Writes foldover_inventory.csv.
"""
import sqlite3, glob, os, re, datetime
import numpy as np

ROOT = r"D:\databases CD12_B5_F4"
HERE = os.path.dirname(os.path.abspath(__file__))

RX = re.compile(r"^(?P<pre>.*?)_simple_mech__(?P<amp>[0-9.]+)mV on gate@inst,_(?P<src>[0-9.]+)mV on source@inst,"
                r"\s*(?P<gates>g1=.*?)v1$")
RXS = re.compile(r"cs_at_(?P<gcs>[-0-9.]+)_outputsource")
RXG = re.compile(r"gcs=(?P<gcs>[-0-9.]+)")
RXU = re.compile(r"__?(\d+)u_1D")
ts = lambda t: datetime.datetime.fromtimestamp(t).strftime("%Y-%m-%d %H:%M") if t else "?"


def scan(f):
    con = sqlite3.connect("file:%s?mode=ro" % f.replace("\\", "/"), uri=True, timeout=10)
    rows = con.execute("SELECT r.run_id,e.name,r.run_timestamp FROM runs r "
                       "JOIN experiments e ON r.exp_id=e.exp_id ORDER BY r.run_id").fetchall()
    con.close()
    return rows


def main(min_amps=5, min_span=8.0):
    out = []
    for f in sorted(glob.glob(os.path.join(ROOT, "*.db"))):
        if "CD13" in f:
            continue
        db = os.path.basename(f)
        try:
            rows = scan(f)
        except Exception as e:
            print("ERR", db, e); continue
        spec = []            # undriven 1-D PSD references
        for rid, n, t in rows:
            n = n or ""
            if "_1D" not in n or RXU.search(n):
                continue
            low = n.lower()
            if not (low.startswith("spectrum") or "thermal" in low or "nodrive" in low or "background" in low):
                continue
            m = RXS.search(n)
            spec.append((rid, t, float(m.group("gcs")) if m else None, "background" in low, n))
        groups = {}
        for rid, n, t in rows:
            m = RX.match(n or "")
            if not m:
                continue
            groups.setdefault((m.group("pre"), m.group("gates"), m.group("src")), []).append(
                (rid, float(m.group("amp")), t))
        for (pre, gates, src), v in groups.items():
            amps = sorted({a for _, a, _ in v})
            if len(amps) < min_amps or max(amps) / max(min(amps), 1e-9) < min_span or "sitpos" in pre:
                continue
            mg = RXG.search(gates)
            gcs = float(mg.group("gcs")) if mg else None
            tt = [t for _, _, t in v if t]
            t0, t1 = (min(tt), max(tt)) if tt else (0, 0)
            th = bg = None
            best = 1e9
            for rid, t, g, isbg, n in spec:
                if isbg or g is None or gcs is None or not t or abs(g - gcs) > 0.004:
                    continue
                dt = min(abs(t - t0), abs(t - t1)) / 3600.
                if dt < best:
                    best, th = dt, rid
            if th:                                  # background partner = nearest bg-flagged 1D run
                tth = dict((r, t) for r, t, _, _, _ in spec)[th]
                cand = [(abs((t or 0) - tth), rid) for rid, t, g, isbg, n in spec if isbg and t]
                bg = min(cand)[1] if cand else None
            out.append(dict(db=db, pre=pre[:40], gcs=gcs, r0=min(r for r, _, _ in v), r1=max(r for r, _, _ in v),
                            n=len(v), namps=len(amps), amin=min(amps), amax=max(amps), src=src,
                            t0=ts(t0), th=th, bg=bg, dt_h=round(best, 2) if th else None, gates=gates))
    out.sort(key=lambda d: (d["db"], d["r0"]))
    cols = ["db", "r0", "r1", "n", "namps", "amin", "amax", "src", "gcs", "th", "bg", "dt_h", "t0", "pre", "gates"]
    with open(os.path.join(HERE, "foldover_inventory.csv"), "w") as fh:
        fh.write(",".join(cols) + "\n")
        for d in out:
            fh.write(",".join('"%s"' % d[c] if c in ("pre", "gates") else "%s" % d[c] for c in cols) + "\n")
    print("%d amplitude sweeps; %d with a thermal partner within 1 h, %d within 6 h"
          % (len(out), sum(1 for d in out if d["dt_h"] is not None and d["dt_h"] < 1),
             sum(1 for d in out if d["dt_h"] is not None and d["dt_h"] < 6)))
    for d in out:
        if d["dt_h"] is not None and d["dt_h"] < 6:
            print("%-30s %5d-%-5d n=%3d amps=%2d %7.3f-%6.1f mV gcs=%-8s th=%-5s bg=%-5s dt=%5.2f h  %s"
                  % (d["db"], d["r0"], d["r1"], d["n"], d["namps"], d["amin"], d["amax"],
                     d["gcs"], d["th"], d["bg"], d["dt_h"], d["pre"][:26]))
    return out


if __name__ == "__main__":
    main()
