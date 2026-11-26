"""Group C: sensor-peak drift and the driven (foldover) K at the satellites' gate position.  The driven ladder (v8 1263-1292,
14 Sep 14:20-16:39) used its own top; here each trace is placed against the peak interpolated in time between the
conductance sweeps.  Satellites #8, #9 and the drift timeline for comparison."""
import os, re, sqlite3, json, datetime, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import qcodes as qc

HERE = os.path.dirname(os.path.abspath(__file__))
DB = r"D:\databases CD12_B5_F4\CD12_B5_F4v8.db"
SAT = {"#8": (871.64, "14 Sep 23:15", 73.0, 0.6), "#9": (871.60, "15 Sep 12:36", 78.0, 32.0)}

qc.initialise_or_create_database_at(DB)
c = sqlite3.connect("file:%s?mode=ro" % DB.replace("\\", "/"), uri=True)
pk = []                                            # (time, peak mV) of every group C conductance sweep
for rid, desc, ts, nm in c.execute("select r.run_id, r.run_description, r.run_timestamp, e.name from runs r join experiments e "
                                   "on r.exp_id=e.exp_id where r.run_id between 1200 and 1830"):
    if [p["name"] for p in json.loads(desc)["interdependencies"]["paramspecs"]][:2] == ["QDAC_ch06_dc_constant_V", "G"] and "-3.725" in nm:
        d = qc.load_by_id(rid).get_parameter_data()["G"]
        pk.append((ts, np.ravel(d["QDAC_ch06_dc_constant_V"])[np.argmax(np.ravel(d["G"]))] * 1e3))
pk = np.array(sorted(pk))
peak = lambda t: np.interp(t, pk[:, 0], pk[:, 1])
tr = {}                                            # driven ladder: absolute position and time of each trace
for rid, ts, nm in c.execute("select r.run_id, r.run_timestamp, e.name from runs r join experiments e on r.exp_id=e.exp_id "
                             "where r.run_id between 1263 and 1292"):
    m = re.search(r"sitpos_([\d.]+)mV", nm)
    if m:
        tr[round(float(m.group(1)), 2)] = ts
z = np.load(os.path.join(HERE, "rowdata", "positive_C.npz"))
TOP = 872.10                                       # the ladder's own top, used in the summary
rows = []
for v, K, dK, Kp, dKp in zip(z["dV"], z["dK"], z["ddK"], z["dKp"], z["ddKp"]):
    va = v + TOP
    t = tr[min(tr, key=lambda q: abs(q - va))]
    rows.append((va, v, va - peak(t), t, K, dK, Kp, dKp))
rows = np.array(rows)

fig, ax = plt.subplots(1, 2, figsize=(14, 5))
a = ax[0]
t0 = pk[0, 0]
a.plot((pk[:, 0] - t0) / 3600, pk[:, 1], "o-", color="k", label="sensor peak (conductance sweeps)")
for lab, (t1, t2, col) in {"driven ladder": (rows[:, 3].min(), rows[:, 3].max(), "C3"),
                           "#8": (datetime.datetime(2025, 9, 14, 23, 15).timestamp(), datetime.datetime(2025, 9, 15, 0, 8).timestamp(), "C0"),
                           "thermal 1489-1640": (datetime.datetime(2025, 9, 15, 9, 51).timestamp(), datetime.datetime(2025, 9, 15, 11, 26).timestamp(), "C2"),
                           "#9": (datetime.datetime(2025, 9, 15, 12, 36).timestamp(), datetime.datetime(2025, 9, 15, 13, 13).timestamp(), "C4")}.items():
    a.axvspan((t1 - t0) / 3600, (t2 - t0) / 3600, color=col, alpha=0.25, label=lab)
a.set(xlabel="hours from 14 Sep %s" % datetime.datetime.fromtimestamp(t0).strftime("%H:%M"), ylabel="peak position (mV)",
      title="sensor-peak position, group C gates")
a.legend(fontsize=8)
a = ax[1]
a.errorbar(rows[:, 6], rows[:, 1], xerr=rows[:, 7], fmt="s", mfc="none", color="0.6", ms=6, label="driven, own top (as in the summary)")
a.errorbar(rows[:, 6], rows[:, 2], xerr=rows[:, 7], fmt="s", color="C3", ms=6, label="driven, drift-corrected position")
for lab, (v, _, K, dK) in SAT.items():
    a.errorbar(K, v - 871.787, xerr=dK, fmt="D", color="k", ms=7, capsize=3)
    a.annotate(lab + " satellites", (K, v - 871.787), textcoords="offset points", xytext=(6, 4), fontsize=9)
a.axhspan(-0.24, -0.10, color="0.85", zorder=0, label="satellites' position $\\pm$0.05 mV")
a.axhline(0, color="0.4", ls="--", lw=0.8); a.axvline(0, color="0.7", lw=0.6)
a.set(xlabel=r"K (Hz), driven with K held $\geq$0", ylabel=r"$V_{ch06}-V_{top}$ (mV)", title="driven (foldover) K against position")
a.legend(fontsize=8, loc="lower right")
fig.tight_layout()
fig.savefig(os.path.join(HERE, "figs", "gC_drift.png"), dpi=130)
near = rows[(rows[:, 2] > -0.30) & (rows[:, 2] < -0.04)]
for r in near:
    print("driven trace %.3f mV: own-top %+.3f, corrected %+.3f mV; K free %.1f+-%.1f, held %.1f+-%.1f" % (r[0], r[1], r[2], r[4], r[5], r[6], r[7]))
print("peak rate during ladder: %.3f mV/h" % ((peak(rows[:, 3].max()) - peak(rows[:, 3].min())) / ((rows[:, 3].max() - rows[:, 3].min()) / 3600)))
