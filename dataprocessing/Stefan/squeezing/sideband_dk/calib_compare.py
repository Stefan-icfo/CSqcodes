"""#1, readout-filter reanalysis: the numbers that depend on kerr_fit's thermal calibration. Calibrations: before (no h, whole span, eta <= 15),
emp (h divided out, thermal fit within +-40 kHz, eta <= 15) and empw10/15/20 (h, +-10/15/20 kHz, eta free; empw15 = the one used).
Memo: memos/readout_filter/readout_filter_calibration.  usage: python calib_compare.py -> out_filter/empw15/calib_compare_1.png, calib_table.tex"""
import os, csv, glob, json, pickle, datetime, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); SQ = os.path.dirname(HERE); OUT = os.path.join(HERE, "out_filter", "empw15")
TG = ("before", "emp", "empw10", "empw15", "empw20"); MAIN = ("before", "emp", "empw15")
LAB = {"before": "before (no h, whole span, $\\eta\\leq$15)", "emp": "h, fit $\\pm$40 kHz, $\\eta\\leq$15", "empw15": "h, fit $\\pm$15 kHz, $\\eta$ free"}
SD = {t: HERE if t == "before" else os.path.join(HERE, "out_filter", t) for t in TG}
ld = lambda t, f: json.load(open(os.path.join(SD[t], f))) if os.path.exists(os.path.join(SD[t], f)) else None
q = lambda v: "--" if v is None or not np.isfinite(v) else "%.3g" % v
sg = lambda x: ("$+$" if x >= 0 else "$-$") + "%.2f" % abs(x)   # signed number for LaTeX tables

def kerr(t):
    p = os.path.join(SQ, "kerr_v37", *([] if t == "before" else ["out_filter", t]), "rowdata", "rows_1_v2_951.csv"); hd = open(p).readline()
    return {k: float(hd.split(k + "=")[1].split()[0]) for k in ("Gamma", "dw", "f0", "nbar", "Area_th")}, list(csv.DictReader(open(p).readlines()[1:]))

def pk(pat):                                       # newest cached thermal fit matching pat
    return pickle.load(open(max(glob.glob(os.path.join(SQ, ".cache", pat)), key=os.path.getmtime), "rb"))

D = {}
for t in TG:
    if ld(t, "sb_dk_1_v2_951.json") is None:
        continue
    H, R = kerr(t); S = ld(t, "sb_dk_1_v2_951.json"); fF = S["fF"] * 1e6; tg = "" if t == "before" else "_f" + t
    qs = pk(("th_1 v2 951%s_" + "[0-9a-f]" * 12 + "_G_fix_kHz=%s*.pkl") % (tg, "0.4700918035389561" if t == "before" else "0.42733054853408603"))  # the calibration (quasistatic)
    dk = pk("th_1 v2 951%s_dk_*eta_max=40.0*.pkl" % tg)                                                     # the DK fit sb_dk_fit reads
    ka = [r for r in R if r["in_K_mean"] == "1" and int(r["drive_uV"]) != 3418]
    sr = [r for r in S["rows"] if r["drive"] != 3418 and np.isfinite(r.get("K_R", np.nan))]
    D[t] = dict(H=H, Rall=R, R=[r for r in R if r["valid"] == "1" and int(r["drive_uV"]) != 3418], S=S, sr=sr, KR=np.array([r["K_R"] for r in sr]),
                qs=dict(eta=qs["eta"], dw=(fF - qs["f0"]) / 1e3, area=qs["area_W"] * 1e15, Kth=qs["beta"] * 6.62607015e-34 * qs["f0"] / (1.380649e-23 * 0.2)),
                dk=dict(eta=dk["eta"], dw=(fF - dk["f0"]) / 1e3, area=dk["area_W"] * 1e15), KA=np.mean([float(r["K_row_Hz"]) for r in ka]),
                KAall=np.mean([float(r["K_row_Hz"]) for r in R if r["in_K_mean"] == "1"]), nka=len(ka))
    d = D[t]
    print("%-6s Gamma %.4f kHz  f0 %.6f MHz  dw %.3f kHz  Area_th %.0f fW | QS eta %.2f K_th %.0f Hz (pickle area %.0f, dw %.3f) | route A %.0f Hz "
          "(with 3.42 mV %.0f; %d rows) | K_R %.0f-%.0f median %.0f Hz | Kth_dk %.0f Hz | DK eta %.1f dw %.2f kHz area %.0f fW" % (
          t, H["Gamma"], H["f0"], H["dw"], H["Area_th"], d["qs"]["eta"], d["qs"]["Kth"], d["qs"]["area"], d["qs"]["dw"], d["KA"], d["KAall"], d["nka"],
          d["KR"].min(), d["KR"].max(), np.median(d["KR"]), S["Kth_dk"], d["dk"]["eta"], d["dk"]["dw"], d["dk"]["area"]))
for f, keys in (("mf_1.json", ("R", "th", "tot", "K", "Kb", "KR", "dR")), ("win_1.json", ("R", "th", "R_full", "th_full", "dR"))):   # model-free: must not move
    a, b = ld("emp", f), ld("empw15", f)
    if a and b:
        print("%s emp vs empw15, max |difference| (relative; dR absolute in kHz): " % f + "  ".join("%s %.1e" % (k, np.nanmax(
            [abs(y[k] - x[k]) if k == "dR" else abs(y[k] / x[k] - 1) for x, y in zip(a["rows"], b["rows"])])) for k in keys)
              + "  | dt %s / %s, db %s / %s, A0 %s / %s" % (q(a.get("dt")), q(b.get("dt")), q(a.get("db")), q(b.get("db")), q(a.get("A0", np.nan)), q(b.get("A0", np.nan))))
for t in MAIN:
    P, C = ld(t, "rep_ladder.json"), ld(t, "own_cal.json")
    if P and C:
        print("%-6s repeat-ladder K medians: %s | own_cal: %s" % (t, " / ".join("%s %s" % (l, q(v)) for l, v in P["summary"]["K"]["med"].items()),
                                                                 "  ".join("%s %s" % (k, q(v["ratio"])) for k, v in C["ladders"].items())))
with open(os.path.join(OUT, "calib_table.tex"), "w") as fh:                                  # rows of Table 2 of the memo (readout_filter_calibration)
    for t, a, w in (("before", "--", "whole span, $\\eta\\le15$"), ("emp", "$h$", "$\\pm$40\\,kHz, $\\eta\\le15$"), ("empw10", "$h$", "$\\pm$10\\,kHz"),
                    ("empw15", "$h$", "\\textbf{$\\pm$15\\,kHz}"), ("empw20", "$h$", "$\\pm$20\\,kHz")):
        if t in D:
            d = D[t]; fh.write("%s & %s & %.1f & %s & %.0f & %.0f (%.0f--%.0f) & %.0f & %.1f & %.0f \\\\\n" % (
                a, w, d["H"]["Area_th"] / 1e3, sg(d["H"]["dw"]), d["KA"], np.median(d["KR"]), d["KR"].min(), d["KR"].max(), d["qs"]["Kth"], d["dk"]["eta"], d["S"]["Kth_dk"]))
def routeA(t, A, dw):                               # route A of t's tracked rows with another thermal area A (fW) and detuning dw (kHz)
    rr = [r for r in D[t]["Rall"] if r["in_K_mean"] == "1" and int(r["drive_uV"]) != 3418]; w = np.array([float(r["wsat_kHz"]) for r in rr])
    nd = np.array([float(r["n_d"]) for r in rr]) * D[t]["H"]["Area_th"] / A; return float(np.mean((2 * dw + np.sqrt(dw ** 2 + 3 * w ** 2)) / 3 * 1e3 / nd))
SC = json.load(open(os.path.join(OUT, "th_window_scan.json")))
RA = {k: [(r["W"], routeA(b, r["area_fW"], r["dw_kHz"])) for r in SC if r["kind"] == k and r["eta_max"] > 100] for k, b in (("filt", "emp"), ("raw", "before"))}
print("route A recomputed (same rows, A_th and dw of the eta-free fit within +-W):")
for k in RA:
    print("  %-4s " % k + "  ".join("%g: %.0f" % (W, K) for W, K in RA[k]))
print("  checks: before %.1f (kerr %.1f), emp-rows at its own A/dw %.1f (kerr %.1f)" % (routeA("before", 118998, D["before"]["H"]["dw"]), D["before"]["KA"],
      routeA("emp", D["emp"]["H"]["Area_th"], D["emp"]["H"]["dw"]), D["emp"]["KA"]) + "".join(", empw%d: recomputed %.1f, run %.1f" % (w, dict(RA["filt"])[w], D["empw%d" % w]["KA"])
      for w in (10, 15, 20) if "empw%d" % w in D))
W4 = (10, 15, 20, 40); sc = lambda k, W, em=1e3: next(r for r in SC if r["kind"] == k and r["W"] == W and (r["eta_max"] > 100) == (em > 100))
with open(os.path.join(OUT, "window_table.tex"), "w") as fh:                                 # rows of Table 1 of the memo
    for k, lab in (("filt", "with $h$"), ("raw", "no $h$")):
        for key, nm, fm in (("eta", "$\\eta$", "%.1f"), ("area_fW", "area (10$^3$\\,fW)", "%.1f"), ("dw_kHz", "dw (kHz)", None)):
            v = [sc(k, W)[key] / (1e3 if key == "area_fW" else 1) for W in W4]
            ex = [sc("filt", 40, 15)[key] / (1e3 if key == "area_fW" else 1), None] if k == "filt" else [None, sc("raw", 110, 15)[key] / (1e3 if key == "area_fW" else 1)]
            fh.write("%s & %s & " % (lab, nm) + " & ".join(("--" if x is None else sg(x) if fm is None else fm % x) for x in v + ex) + " \\\\\n")
        ra = dict(RA[k]); ex = ["%.0f" % D["emp"]["KA"], "--"] if k == "filt" else ["--", "%.0f" % D["before"]["KA"]]
        fh.write("%s & route A (Hz) & " % lab + " & ".join(["%.0f" % ra[W] for W in W4] + ex) + " \\\\\n")
    fh.write("\\midrule\n & route A, with/no $h$ & " + " & ".join(["%.2f" % (dict(RA["filt"])[W] / dict(RA["raw"])[W]) for W in W4] + ["", ""]) + " \\\\\n")
fig, ax = plt.subplots(2, 3, figsize=(17, 8.5)); ax = ax.ravel()
for t, c, mk in zip(MAIN, ("C0", "C1", "C2"), ("o", "D", "s")):
    if t not in D:
        continue
    d = D[t]; V = np.array([float(r["drive_uV"]) for r in d["R"]]) / 1e3; Vs = np.array([r["drive"] for r in d["sr"]]) / 1e3; f = "none" if t == "before" else c
    ax[0].plot(V, [float(r["K_row_Hz"]) for r in d["R"]], mk, color=c, mfc=f, ms=6, label=LAB[t] + ": mean %.0f Hz" % d["KA"]); ax[0].axhline(d["KA"], color=c, lw=1, ls="--")
    ax[1].plot(V, [float(r["n_d"]) for r in d["R"]], mk, color=c, mfc=f, ms=6, label=LAB[t] + ": A$_{th}$ %.0fk fW" % (d["H"]["Area_th"] / 1e3))
    ax[2].plot(Vs, d["KR"], mk, color=c, mfc=f, ms=6, label=LAB[t] + ": median %.0f Hz" % np.median(d["KR"]))
for a, t, yl in zip(ax[:3], ("route A: K per row (dashed: mean of the rows used, 3.42 mV left out)", "$n_d$ per row (scales with 1/A$_{th}$)",
                             "sideband fits: $K_R$ per row"), ("K (Hz)", "$n_d$", "$K_R$ (Hz)")):
    a.set(xscale="log", xlabel="drive (mV)", ylabel=yl, title=t); a.grid(alpha=0.3); a.title.set_fontsize(10); a.legend(fontsize=7.5)
for k, c, lab in (("filt", "C1", "h divided out"), ("raw", "C0", "no h")):
    ax[3].plot(*zip(*RA[k]), "o-", color=c, ms=4, lw=1.5, label="recomputed, %s, $\\eta$ free" % lab)
WS = [(w, "empw%d" % w) for w in (10, 15, 20) if "empw%d" % w in D]
ax[3].plot([w for w, _ in WS], [D[t]["KA"] for _, t in WS], "s", color="C2", ms=9, mfc="none", mew=1.5, label="kerr_fit runs with h (empw10/15/20)")
ax[3].plot(40, D["emp"]["KA"], "D", color="C1", ms=8, mfc="none", mew=1.5, label="h, $\\pm$40 kHz, $\\eta\\leq$15: %.0f Hz" % D["emp"]["KA"])
ax[3].plot(45, D["before"]["KA"], "o", color="C0", ms=8, mfc="none", mew=1.5, label="before (no h, whole span): %.0f Hz" % D["before"]["KA"])
ax[3].set(xlabel="thermal-fit window $\\pm$W (kHz)", ylabel="route A K (Hz)", title="route A against the thermal-fit window (same tracked rows)", ylim=(0, None))
for key, c, lab in (("KRm", "C4", "$K_R$ median (sideband fits)"), ("Kthdk", "C5", "$K_{\\rm th,dk}$ (DK fit, $\\eta\\leq$40)"), ("KA", "C2", "route A")):
    g = lambda t: D[t]["KA"] if key == "KA" else np.median(D[t]["KR"]) if key == "KRm" else D[t]["S"]["Kth_dk"]
    ax[4].plot([w for w, _ in WS], [g(t) for _, t in WS], "o-", color=c, ms=6, lw=1.5, label=lab + ", h, $\\eta$ free")
    ax[4].plot(40, g("emp"), "D", color=c, ms=7); ax[4].plot(45, g("before"), "o", color=c, mfc="none", ms=7)
ax[4].set(xlabel="window $\\pm$W (kHz); diamonds: h, $\\pm$40 kHz, $\\eta\\leq$15; open at 45: before", ylabel="Hz",
          title="calibration-based K of the kerr_fit / sb_dk_fit runs", ylim=(0, None))
for k, c, lab in (("filt", "C1", "h divided out"), ("raw", "C0", "no h")):
    rr = [r for r in SC if r["kind"] == k and r["eta_max"] > 100]; ax[5].plot([r["W"] for r in rr], [r["dw_kHz"] for r in rr], "o-", color=c, ms=4, lw=1.5, label="undriven line, " + lab)
Wm = ld("empw15", "win_1.json") or ld("emp", "win_1.json")
for v, ls, lab in ((Wm["dt"], "--", "$\\delta\\omega_{\\rm tone}$ = %.2f kHz (model-free)"), (Wm["db"], ":", "best detuning from the windowed R = %.2f kHz")):
    ax[5].axhline(v, color="k", ls=ls, lw=1.2, label=lab % v)
ax[5].plot(45, D["before"]["H"]["dw"], "o", color="C0", mfc="none", ms=8, label="before: whole span, $\\eta\\leq$15")
ax[5].set(xlabel="thermal-fit window $\\pm$W (kHz)", ylabel="kHz", title="undriven-line detuning dw = f$_F$ $-$ f$_0$ against the window")
for a in ax[3:]:
    a.grid(alpha=0.3); a.title.set_fontsize(10); a.legend(fontsize=7)
DAY = datetime.datetime.fromtimestamp(1754144962).strftime("%Y-%m-%d")
TL = next("fridge %.0f mK" % (1e3 * float(l.split()[2])) for l in open(os.path.join(HERE, *[".."] * 4, "minmaxtemp_triton2_CD12_B5_F4.txt")) if l.split()[0] == DAY)
fig.suptitle("#1 (v2 951, %s; calibration at 200 mK): calibration-based numbers for the thermal calibrations (3.42 mV left out)" % TL, fontsize=11)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "calib_compare_1.png"), dpi=110); print("saved")
