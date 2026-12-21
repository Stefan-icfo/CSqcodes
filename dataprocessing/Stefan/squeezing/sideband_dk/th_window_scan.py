"""#1 undriven line (run 1185): kerr_fit's quasistatic thermal fit (Gamma fixed to the satellite width) against the fit window, eta unbounded,
with (filt) and without (raw) the readout gain h divided out.  Memo: memos/readout_filter/readout_filter_calibration.
usage: python th_window_scan.py [run | plot] -> out_filter/empw15/th_window_scan.json, th_window_scan_1.png"""
import os, sys, json, datetime, numpy as np
os.environ["FE_FILTER"] = "emp"; ARGS = sys.argv[1:]; sys.argv = ["kerr_fit.py", "t200", "dkover"]
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE))
import kerr_fit as KF
OUT = os.path.join(HERE, "out_filter", "empw15"); os.makedirs(OUT, exist_ok=True)
G = {"filt": 0.42733054853408603, "raw": 0.4700918035389561}     # satellite HWHM (kHz) of the filtered / unfiltered calibration
WS = (3, 5, 7.5, 10, 12.5, 15, 20, 25, 30, 40)

def data(kind):
    lab, db, bg, ids, tid = [d for d in KF.DATASETS if d[0] == KF.FLAB][0][:5]
    x, y = KF.thermal_override(lab, *(KF.cached if kind == "filt" else KF._cached)(os.path.basename(db)[:-3], db, bg, ids, tid)[3:5])
    return KF.th_bin(lab, x, np.asarray(y))

def tone():                                         # kerr_fit's fF (find_tone of the driven rows): dw = fF - f0 as in its rowdata
    lab, db, bg, ids, tid = [d for d in KF.DATASETS if d[0] == KF.FLAB][0][:5]
    x, sp = KF.cached(os.path.basename(db)[:-3], db, bg, ids, tid)[:2]; return KF.find_tone(x, sp)[0] * 1e6

def job(a):
    kind, W, em = a                                 # window centred on the tone of h's file, as kerr_fit's THWIN mask
    fx, py = data(kind); fF = float(KF._hz()["fF_Hz"]); m = np.abs(fx * 1e6 - fF) < W * 1e3
    t = KF.fit_thermal_kerr(fx[m], py[m], G_fix_kHz=G[kind], eta_max=em)
    return dict(kind=kind, W=W, eta_max=em, eta=float(t["eta"]), beta_kHz=t["beta"] / 1e3, dw_kHz=(tone() - t["f0"]) / 1e3, area_fW=t["area_W"] * 1e15,
                Kth_Hz=t["beta"] * KF.h * t["f0"] / (KF.kB * 0.2), pivot=t["pivot"], popt=[float(v) for v in t["popt_scaled"]], n=int(m.sum()))

if __name__ == "__main__" and "plot" not in ARGS:
    from multiprocessing import Pool
    jobs = [(k, W, 1e3) for k in ("filt", "raw") for W in WS] + [("filt", 40, 15.0), ("raw", 110, 15.0)]
    with Pool(6) as p:
        R = p.map(job, jobs)
    json.dump(R, open(os.path.join(OUT, "th_window_scan.json"), "w"), indent=1)
    for r in R:
        print("%-4s W %5.1f eta_max %6.0f | eta %6.2f  beta %5.2f kHz  dw %6.3f kHz  area %7.0f fW  K_th %4.0f Hz" % (
            r["kind"], r["W"], r["eta_max"], r["eta"], r["beta_kHz"], r["dw_kHz"], r["area_fW"], r["Kth_Hz"]))

if __name__ == "__main__" and "plot" in ARGS:
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    R = json.load(open(os.path.join(OUT, "th_window_scan.json"))); fF = tone()
    DAY = datetime.datetime.fromtimestamp(1754144962).strftime("%Y-%m-%d")
    TL = next("fridge %.0f mK" % (1e3 * float(l.split()[2])) for l in open(os.path.join(HERE, *[".."] * 4, "minmaxtemp_triton2_CD12_B5_F4.txt")) if l.split()[0] == DAY)
    fig, ax = plt.subplots(2, 2, figsize=(12, 8.5)); ax = ax.ravel()
    for kind, c, lab in (("filt", "C1", "h divided out"), ("raw", "C0", "as measured (no filter correction)")):
        rr = [r for r in R if r["kind"] == kind and r["eta_max"] > 100]
        for a, k in zip(ax[:3], ("eta", "area_fW", "dw_kHz")):
            a.plot([r["W"] for r in rr], [r[k] / (1e3 if k == "area_fW" else 1) for r in rr], "o-", color=c, ms=5, lw=1.5, label=lab + ", $\\eta$ free")
    for r, mk, lab in ((next(r for r in R if r["kind"] == "raw" and r["W"] == 110), "s", "used before (unfiltered, whole span)"),
                       (next(r for r in R if r["kind"] == "filt" and r["eta_max"] == 15), "D", "used with h so far ($\\pm$40 kHz, $\\eta\\leq$15)"),
                       (next(r for r in R if r["kind"] == "filt" and r["W"] == 15), "*", "new: $\\pm$15 kHz, $\\eta$ free")):
        for a, k in zip(ax[:3], ("eta", "area_fW", "dw_kHz")):
            a.plot(min(r["W"], 45), r[k] / (1e3 if k == "area_fW" else 1), mk, ms=11 if mk == "*" else 8, mfc="none", mec="k", mew=1.3, label=lab)
    for a, t in zip(ax[:3], ("$\\eta$ = mean Kerr shift / $\\Gamma$", "fitted line area (10$^3$ fW)", "dw = f$_F$ $-$ f$_0$ (kHz)")):
        a.set(xlabel="fit window $\\pm$W around the tone (kHz)  (whole span plotted at 45)", title=t); a.grid(alpha=0.3); a.title.set_fontsize(10)
    ax[0].legend(fontsize=7.5, loc="upper left")
    fx, py = data("filt"); x = (fx * 1e6 - fF) / 1e3; m = np.abs(x) < 40
    ax[3].semilogy(x[m], py[m] * 1e15, ".", color="0.55", ms=2.5, label="undriven run 1185, h divided out")
    for r, c, ls, lab in ((next(r for r in R if r["kind"] == "filt" and r["W"] == 15), "C2", "-", "fit $\\pm$15 kHz, $\\eta$ free (new)"),
                          (next(r for r in R if r["kind"] == "filt" and r["eta_max"] == 15), "C3", "--", "fit $\\pm$40 kHz, $\\eta\\leq$15"),
                          (next(r for r in R if r["kind"] == "filt" and r["W"] == 40 and r["eta_max"] > 100), "C4", ":", "fit $\\pm$40 kHz, $\\eta$ free")):
        ax[3].semilogy(x[m], KF._kerr_scaled((fx[m] * 1e6 - r["pivot"]) / 1e3, *r["popt"]), ls, color=c, lw=1.6, label=lab)
    ax[3].axvline(15, color="C2", lw=0.8, alpha=0.6); ax[3].axvline(-15, color="C2", lw=0.8, alpha=0.6)
    ax[3].set(xlabel="frequency $-$ tone (kHz)", ylabel="PSD (fW/Hz)", title="undriven line and the three fits (vertical lines: $\\pm$15 kHz)", ylim=(0.3, None))
    ax[3].legend(fontsize=7.5); ax[3].grid(alpha=0.3); ax[3].title.set_fontsize(10)
    fig.suptitle("#1 (v2 951, %s; calibration at 200 mK): quasistatic thermal fit against the fit window, $\\Gamma$ fixed to the satellite width" % TL, fontsize=11)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "th_window_scan_1.png"), dpi=110); print("saved")
