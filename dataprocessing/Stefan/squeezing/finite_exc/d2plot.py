"""Figures of a D2 fit (handoff Sec. 8): per row the data P - N - floor and the model A_T S (log), the masks, the 2x-offset guides at
2 w_j (strong side) and -2 w_j (weak side), the linear-power residual P - mu, and a linear zoom of the main pair.
usage: python d2plot.py NAME -> out_v1/fit_NAME_rows.png, fit_NAME_zoom.png"""
import os, sys, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
NAME = sys.argv[1]; F = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "out_v1", "fit_%s.json" % NAME)))
sys.argv = ["d2fit.py", NAME] + ["%s=%s" % kv for kv in F["opt"].items()] + F["flags"]
import d2fit as DF, datetime
LB = F.get("label", "D2 fit"); DAY = datetime.datetime.fromtimestamp(DF.FD.ladder()[0]["t_start"]).strftime("%Y-%m-%d")
TL = next("fridge %.1f-%.1f mK" % tuple(1e3 * float(v) for v in l.split()[1:3]) for l in open(os.path.join(DF.FD.HERE, *[".."] * 4, "minmaxtemp_triton2_CD12_B5_F4.txt")) if l.split()[0] == DAY)

x, bw, use, tw, R, IV = DF.prepare(); p = F["params"]; A = p["A_T"] * 1e3
sl = json.load(open(os.path.join(DF.FD.OUT, "stageA_1.json")))["rows"]; W = {round(o["drive_mV"], 3): o["main"]["x0"] for o in sl if "main" in o and o["main"]}
nr = len(R); fig, ax = plt.subplots(nr, 2, figsize=(16, 2.6 * nr), gridspec_kw=dict(width_ratios=[3, 1.2]), squeeze=False)
fz, az = plt.subplots(2, (nr + 1) // 2, figsize=(4 * ((nr + 1) // 2), 7), squeeze=False); az = az.T.flat
for i, (r, m) in enumerate(zip(R, F["model"])):
    S = np.array(m["S"]); y = r["P"] - r["N"] - r["floor"]; mu = DF.mu_of(p, r, S, x); mod = mu - r["N"] - r["floor"]; sd = np.sqrt(r["var"]); win = (x > -15) & (x < 30)
    a = ax[i, 0]; a.semilogy(x[win], np.maximum(y[win], 1e-2), color="k", lw=0.6, label="data")
    mw = win & (r["use"] if r["wins"] else win); a.semilogy(x[mw], np.maximum(mod[mw], 1e-2), ".-" if r["wins"] else "-", color="C3", lw=1.0, ms=1, label=LB + (" (+ local baseline, fitted windows)" if r["wins"] else ""))
    for lo, hi in IV + [(-0.7, 0.7)]:
        if hi > -15 and lo < 30:
            a.axvspan(lo, hi, color="0.85", lw=0, zorder=0)
    w = W.get(round(r["V"], 3))
    if w:
        for xx, c in ((w, "C3"), (2 * w, "C3"), (-w, "C0"), (-2 * w, "C0")):
            a.axvline(xx, color=c, lw=0.7, ls="-" if abs(xx) == w else "--", alpha=0.6)
    dev = F["parts"][i]["whittle"] / F["parts"][i]["nbins"]
    a.set(xlim=(-15, 30), ylim=(0.05, None)); a.text(0.005, 0.8, "%s   deviance/bin %.2f   tone window data %.1f, model %.1f k fW" % (
        r["label"], dev, F["parts"][i]["tone_data"] / 1e3, F["parts"][i]["tone_model"] / 1e3), transform=a.transAxes, fontsize=8)
    if i == 0:
        a.legend(fontsize=7, loc="upper right"); a.set_title("#1, %s '%s', %s: " % (LB, NAME, TL) + ", ".join("%s %.3g" % kv for kv in p.items()) + " (kHz, k fW; n_T = 1)", fontsize=9)
    a = ax[i, 1]; u = r["use"] & win; a.plot(x[u], (r["P"] - mu)[u], ".", color="0.3", ms=1.5); a.plot(x[win], 2 * sd[win], color="C1", lw=0.6); a.plot(x[win], -2 * sd[win], color="C1", lw=0.6)
    a.axhline(0, color="k", lw=0.5); a.set(xlim=(-15, 30), ylabel="P - mu (fW/Hz)"); a.text(0.02, 0.85, "residual (orange: 2 sigma)", transform=a.transAxes, fontsize=7)
    a = next(az); zm = (np.abs(x) > 0.7) & (np.abs(x) < (w + 3 if w else 8))
    mz = np.where(r["use"], mod, np.nan) if r["wins"] else mod
    a.plot(x[zm], y[zm], color="k", lw=0.7); a.plot(x[zm], mz[zm], color="C3", lw=1.1); a.set(title=r["label"], xlabel="x (kHz)"); a.title.set_fontsize(9)
for a in ax[-1]:
    a.set_xlabel(r"$x = f - f_F$ (kHz)")
fig.tight_layout(); fig.savefig(os.path.join(DF.FD.OUT, "fit_%s_rows.png" % NAME), dpi=100); plt.close(fig)
for a in az:
    a.axis("off")
fz.suptitle("#1, %s '%s', %s: main pair, linear (black data, red model)" % (LB, NAME, TL), fontsize=10); fz.tight_layout(); fz.savefig(os.path.join(DF.FD.OUT, "fit_%s_zoom.png" % NAME), dpi=100)
