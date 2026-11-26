"""Per dataset: the sensor Coulomb peak measured immediately before and immediately after the drive
ladder, with the sit position marked.  Checks that the other gates and the temperature match, so the
two conductance traces really bracket the same operating point."""
import os, sys, json, sqlite3, datetime, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import qcodes as qc
import kerr_fit as K

NCH = 7
SWEPT = "QDAC_ch06_dc_constant_V"


def meta(db, rid):
    con = sqlite3.connect("file:%s?mode=ro" % db.replace("\\", "/"), uri=True)
    try:
        r = con.execute("SELECT e.name, r.run_timestamp, r.snapshot FROM runs r "
                        "JOIN experiments e ON r.exp_id=e.exp_id WHERE r.run_id=?", (rid,)).fetchone()
        if not r:
            return None
        en, ts, snap = r
        g = [None] * NCH
        if snap:
            ins = json.loads(snap)["station"]["instruments"]
            q = next((k for k in ins if "dac" in k.lower()), None)
            sm = ins[q].get("submodules", {}) if q else {}
            g = [sm.get("ch%02d" % i, {}).get("parameters", {}).get("dc_constant_V", {}).get("value")
                 for i in range(1, NCH + 1)]
        return dict(exp=en, ts=ts, g=g)
    finally:
        con.close()


def gates_match(a, b):
    """g1-g5 to 0.1 mV; ch07 is a sensing bias that drifts a few percent, so compare loosely."""
    for i in range(5):
        if a[i] is None or b[i] is None or abs(a[i] - b[i]) > 1e-4:
            return False
    if a[6] is not None and b[6] is not None and max(abs(a[6]), abs(b[6])) > 0:
        if abs(a[6] - b[6]) / max(abs(a[6]), abs(b[6])) > 0.25:
            return False
    return True


ROOT = r"D:\databases CD12_B5_F4"
IDX = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "db_index.json")))
COND = [r for r in IDX if r["kind"] == "cond" and r["g"] and r["ts"]]


def cond_runs(ref_g, ts0):
    """Nearest conductance sweep in TIME each side, at matching gates, across ALL databases.
    The sit voltage is a physical gate position, so a sweep from another file still locates the
    Coulomb peak provided the other gates and the cooldown match."""
    same = [r for r in COND if all(abs(a - b) < 2e-3 for a, b in zip(ref_g[:5], r["g"]))]
    before = sorted([r for r in same if r["ts"] <= ts0], key=lambda r: r["ts"])
    after = sorted([r for r in same if r["ts"] > ts0], key=lambda r: r["ts"])
    return (before[-1] if before else None), (after[0] if after else None)


def trace(rid):
    ds = qc.load_by_id(rid)
    p = ds.get_parameter_data()
    if "G" not in p:
        return None
    key = [c for c in p["G"] if c != "G"][0]
    v = np.asarray(p["G"][key]).ravel()
    g = np.asarray(p["G"]["G"]).ravel()
    o = np.argsort(v)
    return v[o], g[o]


nums = sys.argv[1:] or None
report = []
for lab, db, bg, ids, th_id, grp, opts in K.DATASETS:
    n = lab.split()[0]
    if nums and n not in nums:
        continue
    ids = list(ids)
    lo, hi = ids[0], max(ids[-1], th_id, bg)
    qc.config["core"]["db_location"] = db
    qc.initialise_or_create_database_at(db)
    md = meta(db, ids[0])
    sit = md["g"][5]
    con = sqlite3.connect("file:%s?mode=ro" % db.replace("\\", "/"), uri=True)
    ts0 = con.execute("SELECT run_timestamp FROM runs WHERE run_id=?", (ids[0],)).fetchone()[0]
    con.close()
    rb, ra = cond_runs(md["g"], ts0)
    print("\n=== %s ===  sit ch06 = %.5f V" % (lab, sit))
    have = [(r, w) for r, w in ((rb, "before"), (ra, "after")) if r is not None]
    if not have:
        print("   no conductance run at this gate configuration in any database")
        continue
    fig, ax = plt.subplots(1, len(have), figsize=(5.6 * len(have), 3.9), sharey=True, squeeze=False)
    ax = ax[0]
    ok = True
    for j, (rec, when) in enumerate(have):
        cdb = os.path.join(ROOT, rec["db"] + ".db")
        rid = rec["rid"]
        dt = (rec["ts"] - ts0) / 3600.0
        m = meta(cdb, rid)
        qc.config["core"]["db_location"] = cdb
        qc.initialise_or_create_database_at(cdb)
        t = trace(rid)
        qc.config["core"]["db_location"] = db
        qc.initialise_or_create_database_at(db)
        gdiff = [(i + 1, md["g"][i], m["g"][i]) for i in range(5)
                 if md["g"][i] is not None and m["g"][i] is not None
                 and abs(md["g"][i] - m["g"][i]) > 1e-4]        # same rule as gates_match
        Tlo, Thi = K.temp_range_K(m["ts"])
        dTlo, dThi = K.temp_range_K(md["ts"])
        dT = abs(0.5 * (Tlo + Thi) - 0.5 * (dTlo + dThi)) * 1e3
        stamp = datetime.datetime.fromtimestamp(m["ts"]).strftime("%Y-%m-%d %H:%M")
        print("   %-6s %-22s run %5d  %s  (%+.1f h)  T=%.1f mK (drive %.1f, d=%.1f)  gates: %s"
              % (when, rec["db"], rid, stamp, dt, 0.5 * (Tlo + Thi) * 1e3,
                 0.5 * (dTlo + dThi) * 1e3, dT, "match" if not gdiff else "DIFFER " + str(gdiff)))
        if gdiff or dT > 5:
            ok = False
        if t is None:
            print("      (no G data)"); continue
        v, g = t
        ax[j].plot(v, g * 1e6, lw=1.0)
        ax[j].axvline(sit, color="r", ls="--", lw=1.2)
        ip = int(np.argmax(g))
        ax[j].plot(v[ip], g[ip] * 1e6, "k.", ms=6)
        frac = np.interp(sit, v, g) / g[ip]
        side = "below" if sit < v[ip] else "above"
        ax[j].set_title("%s: %s run %d  (%s, %+.1f h)\npeak at %.5f V, sit %s at %.0f%% of max"
                        % (when, rec["db"].replace("CD12_B5_F4", ""), rid, stamp, dt,
                           v[ip], side, 100 * frac), fontsize=8.5)
        ax[j].set_xlabel(r"$V_{\rm ch06}$ (V)")
        print("      peak at %.5f V, G_max=%.4g uS;  sit is %s peak at %.0f%% of max"
              % (v[ip], g[ip] * 1e6, side, 100 * frac))
        report.append(dict(ds=n, when=when, run=rid, peak=v[ip], gmax=g[ip], sit=sit, frac=frac,
                           side=side, ok=ok))
        if when == "before":     # cache the pre-ladder sweep for the per-dataset K figure
            np.savez_compressed(os.path.join(K.CACHE, "cb_%s.npz" % lab.replace(" ", "_")),
                                v=v, g=g, sit=sit, peak=v[ip], gmax=g[ip], frac=frac,
                                side=side, run=rid, db=rec["db"], dt_h=dt,
                                gates=np.array([x if x is not None else np.nan for x in md["g"]]))
    ax[0].set_ylabel(r"$G$ ($\mu$S)")
    fig.suptitle("%s  sensor Coulomb peak, sit position ch06 = %.5f V%s"
                 % (lab, sit, "" if ok else "   [conditions differ - see log]"), fontsize=10)
    plt.tight_layout()
    p = os.path.join(K.FIGS, "sitpos_%s.png" % lab.replace(" ", "_"))
    plt.savefig(p, dpi=140); plt.close(fig)
    print("   wrote %s" % os.path.basename(p))
