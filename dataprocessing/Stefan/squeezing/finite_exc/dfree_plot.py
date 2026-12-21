"""delta per slice (fit with delta free per slice, all_NAME.json) against drive and against measurement time, and the misfit per slice
compared with one delta for all slices (all_TDflat7.json, v5). usage: python dfree_plot.py [NAME] -> out_v1/dfree_NAME.png"""
import os, sys, json, datetime, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import fe_data as FD
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = FD.OUT; NAME = sys.argv[1] if len(sys.argv) > 1 else "TDflatd"
E, E5 = [json.load(open(os.path.join(OUT, "all_%s.json" % n))) for n in (NAME, "TDflat7")]; d5 = E5["params"]["delta"]
L = {r["drive_uV"]: r for r in FD.ladder()}; t0 = min(r["t_start"] for r in L.values())
DAY = datetime.datetime.fromtimestamp(t0).strftime("%Y-%m-%d")
TL = next("fridge %.0f mK" % (1e3 * float(l.split()[2])) for l in open(os.path.join(FD.HERE, *[".."] * 4, "minmaxtemp_triton2_CD12_B5_F4.txt")) if l.split()[0] == DAY) + (", readout filter divided out" if FD.FILT else "")
V = np.array([o["V"] for o in E["rows"]]); d = np.array([o["delta"] for o in E["rows"]]); fit = np.array([o["uV"] in E["fit_rows"] for o in E["rows"]])
t = np.array([(L[o["uV"]]["t_start"] - t0) / 60 for o in E["rows"]]); m, m5 = (np.array([o["misfit"] for o in e["rows"]]) for e in (E, E5))
fig, ax = plt.subplots(1, 3, figsize=(15, 4))
for a, xv, xl in ((ax[0], V, "drive (mV)"), (ax[1], t, "start of the slice (min after the first)")):
    a.plot(xv[~fit], d[~fit], "o", mfc="none", color="C3", label="delta of each slice")
    a.plot(xv[fit], d[fit], "o", color="C3", label="slices used for the shared parameters")
    a.axhline(d5, color="C0", ls="--", label="one delta for all slices (v5): %.2f kHz" % d5); a.set(xlabel=xl, ylabel="delta = f_d - f_0 (kHz)")
ax[0].set_xscale("log"); ax[0].legend(fontsize=8); ax[0].set_title("#1, %s: detuning free per slice" % TL, fontsize=10, loc="left")
ax[2].semilogx(V, m5, "s", mfc="none", color="C0", label="one delta for all slices (v5)"); ax[2].semilogx(V, m, "o", color="C3", label="delta free per slice")
ax[2].set(xlabel="drive (mV)", ylabel="misfit per pair of bins (0.5 = noise)", yscale="log"); ax[2].legend(fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "dfree_%s.png" % NAME), dpi=110)
