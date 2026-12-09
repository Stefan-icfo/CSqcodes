"""Sensor working point (ch06 on the sensor Coulomb peak) of the group-A ladders and their undriven reference runs. Each run is placed
on the nearest same-gate G(ch06) sweep (trace_sitpos: g1-g5 within 1 mV, peak drift interpolated between sweeps <= 6 h apart).
Writes wp_groupA.png, wp_groupA.csv."""
import os, sys, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); MT = os.path.join(HERE, "..", "..", "metadata_timeline")
sys.path.insert(0, MT)
import trace_sitpos as TS
# (label, db, run, kind, reference used in the analysis has the long undriven tail?)
RUNS = [("#1 ladder", "CD12_B5_F4v2", 951, "ladder", True), ("run 1185 (ref #1)", "CD12_B5_F4v2", 1185, "ref", True),
        ("#3 ladder", "CD12_B5_F4v4_compacted", 29, "ladder", False), ("run 117 (ref #3)", "CD12_B5_F4v4_compacted", 117, "ref", False),
        ("#4 ladder (ref = own rows)", "CD12_B5_F4v4_compacted", 152, "ladder", True),
        ("#5 ladder (ref = own rows)", "CD12_B5_F4v5", 4, "ladder", True), ("run 154 (ref #6)", "CD12_B5_F4v5", 154, "ref", True),
        ("#6 ladder", "CD12_B5_F4v5", 66, "ladder", True)]
gt = pd.read_csv(os.path.join(MT, "gate_timeline.csv"), parse_dates=["time"])
d = pd.read_csv(TS.RUNS).merge(gt, on=["db", "run_id"]).sort_values("time").reset_index(drop=True)
gv = d[d.kind == "gvg"].reset_index(drop=True); GV, TG = gv[TS.G15].values, gv.time.values
T = pd.read_csv(TS.TEMP, sep="\t", parse_dates=["date"]).set_index("date")
cache, out = {}, []
for lab, db, run, kind, tail in RUNS:
    r = gt[(gt.db == db) & (gt.run_id == run)].iloc[0]; t = r.time.to_datetime64()
    m = np.abs(GV - r[TS.G15].values.astype(float)).max(1) <= TS.TOL; refs = []
    for ix in (np.where(m & (TG <= t))[0][-1:], np.where(m & (TG > t))[0][:1]):
        if len(ix):
            g = gv.loc[ix[0]]
            if (g.db, g.run_id) not in cache:
                cache[g.db, g.run_id] = TS.peak(*TS.load_gvg(g.db, g.tab, g.isens))
            refs.append((g, cache[g.db, g.run_id], (r.time - g.time).total_seconds() / 60))
    good = [x for x in refs if TS.place(x[1], r.ch06)["cls"] not in ("no data", "no peak", "outside")]
    g, P, dt = min(good or refs, key=lambda x: abs(x[2]))
    sh = 0.0
    if len(good) == 2 and good[0][2] >= 0 >= good[1][2] and good[0][2] - good[1][2] <= 360:
        (_, Pb, db_), (_, Pa, da) = good; sh = Pb["vpk"] + (Pa["vpk"] - Pb["vpk"]) * db_ / (db_ - da) - P["vpk"]
    pl = TS.place(P, r.ch06 - sh); day = r.time.normalize()
    tk = (T.loc[day] * 1e3).values if day in T.index else (np.nan, np.nan)
    dm = TS.demod(db, run); side = "above" if dm["f_osc0_MHz"] > dm["f_osc1_MHz"] else "below"
    amp = float(r.exp.split("outputsource=")[1][:8]) * 1e3 if "outputsource=" in r.exp else np.nan
    out.append(dict(label=lab, db=db, run=run, kind=kind, tail=tail, time=r.time, ch06=r.ch06, g1=r.ch01, g2=r.ch02, ref_run=g.run_id,
                    ref_dt_min=dt, drift_mV=sh * 1e3, vpk=P["vpk"] + sh, T_mK="%.0f-%.0f" % tuple(tk), osc0_MHz=dm["f_osc0_MHz"],
                    osc1_MHz=dm["f_osc1_MHz"], probe=side, probe_mV=amp, P=P, sh=sh, **pl))
    print("%-28s %s run %4d %s ch06 %.7f | sweep run %d (%+.0f min) peak %.5f V HWHM %.3f mV | G/Gmax %.2f, %+.2f HWHM | osc0 %.3f osc1 %.3f MHz, probe %s %.0f mV | T %s mK" % (
        lab, db[10:], run, r.time.strftime("%m-%d %H:%M"), r.ch06, g.run_id, dt, P["vpk"] + sh, P["hw"] * 1e3, pl["Gfrac"], pl["d_hw"],
        dm["f_osc0_MHz"], dm["f_osc1_MHz"], side, amp, out[-1]["T_mK"]))
pd.DataFrame(out).drop(columns=["P"]).to_csv(os.path.join(HERE, "wp_groupA.csv"), index=False)
dbs = list(dict.fromkeys(o["db"] for o in out))
fig, ax = plt.subplots(1, len(dbs) + 1, figsize=(4.3 * (len(dbs) + 1), 4))
for o in out:
    P, j = o["P"], dbs.index(o["db"]); c = "C3" if o["tail"] else "C0"; mk = "o" if o["kind"] == "ladder" else "s"
    a = ax[j]; V = (P["V"] + o["sh"]) * 1e3
    a.plot(V, (P["Gs"] - P["lo"]) / (P["hi"] - P["lo"]), color="0.6", lw=0.8)
    a.plot(o["ch06"] * 1e3, o["Gfrac"], mk, color=c, ms=8, mfc="none" if o["kind"] == "ref" else c)
    a.annotate("%s\nprobe %s, %.0f mV" % (o["label"], o["probe"], o["probe_mV"]), (o["ch06"] * 1e3, o["Gfrac"]),
               xytext=(-130, -28 - 22 * [p["run"] for p in out if p["db"] == o["db"]].index(o["run"])), textcoords="offset points",
               fontsize=7, color=c, arrowprops=dict(arrowstyle="-", color=c, lw=0.5))
    a.set(xlabel="ch06 (mV)", title="%s, 2025-%s, T %s mK" % (o["db"][10:], "/".join(sorted({p["time"].strftime("%m-%d") for p in out if p["db"] == o["db"]})),
                                                              "/".join(sorted({p["T_mK"] for p in out if p["db"] == o["db"]}))))
    b = ax[-1]; xx = (P["V"] - P["vpk"]) / P["hw"]
    b.plot(xx, (P["Gs"] - P["lo"]) / (P["hi"] - P["lo"]), color="0.8", lw=0.6)
    b.plot(o["d_hw"], o["Gfrac"], mk, color=c, ms=8, mfc="none" if o["kind"] == "ref" else c)
for a in ax[:-1]:
    a.set_ylabel("G / Gmax (sensor sweep)")
ax[-1].set(xlim=(-4, 4), xlabel="(ch06 - peak) / HWHM", ylabel="G / Gmax", title="all, peak-normalised")
ax[-1].plot([], [], "o", color="C3", label="long undriven tail"); ax[-1].plot([], [], "o", color="C0", label="compact undriven line")
ax[-1].plot([], [], "o", color="0.4", label="ladder"); ax[-1].plot([], [], "s", color="0.4", mfc="none", label="undriven reference run")
ax[-1].legend(fontsize=7, loc="upper left")
fig.tight_layout(); fig.savefig(os.path.join(HERE, "wp_groupA.png"), dpi=120); plt.close(fig)
