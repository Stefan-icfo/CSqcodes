"""#1, every drive slice (3.42 mV excluded by rule) with the model of one fit (default TD_bg7): parameters and gain fixed, the smooth
background re-fitted per slice; slices not used in the fit are predictions.
usage: python slices_all.py run [NAME] -> out_v1/all_NAME.json;  python slices_all.py plot [NAME] -> out_v1/slices_all_NAME.png"""
import os, sys, json, datetime, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
MODE = sys.argv[1] if len(sys.argv) > 1 else ""; NAME = sys.argv[2] if len(sys.argv) > 2 and "=" not in sys.argv[2] else "TD_bg7"
import fe_data as FD
OUT = FD.OUT                                       # out_v1, or out_filter/<FE_FILTER>/v1
DR = [r["drive_uV"] for r in FD.ladder() if r["drive_uV"] != 3418]
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "..", "..", "simulations")))
FIT = os.path.join(OUT, "fit_%s.json" % NAME)       # the fit's background (5 Gaussians or flat); spawned pool workers re-import this
BG = json.load(open(FIT))["opt"].get("bg", "0") if os.path.exists(FIT) else "flat"   # module with the rewritten argv (NAME wrong there): unused
sys.argv = ["thermal_duffing_fit.py", "all", "rows=" + ",".join(map(str, DR)), "bg=" + BG, "both"]       # both: bistable drives keep all trajectories
import thermal_duffing_fit as T
DF = T.DF

if __name__ == "__main__" and MODE == "run":
    from multiprocessing import Pool
    F = json.load(open(os.path.join(OUT, "fit_%s.json" % NAME))); p = F["params"]; ctx = T.prepare()
    with Pool(12) as pool:
        sims, kept = T.model(p, pool, ctx, ntraj=2000, ch=6, seed0=9011)
    L, parts = DF.nll(p, ctx, sims)
    rows = [dict(label=r["label"], V=r["V"], uV=r["drives"][0], S=s[0].tolist(), coh=s[1], n2=s[2], kept=k, misfit=q["whittle"] / q["nbins"],
                 tone=q["tone_model"] / q["tone_data"] if q["tone_data"] > 0 else None) for r, s, q, k in zip(ctx[4], sims, parts, kept)]
    for o in rows:
        print("%-10s misfit %5.1f  tone m/d %s  <|b|^2> %.3f |<b>|^2 %.3f kept %.2f" % (o["label"], o["misfit"], "%.2f" % o["tone"] if o["tone"] else "-", o["n2"], o["coh"], o["kept"]))
    json.dump(dict(name=NAME, params=p, fit_rows=[int(v) for v in F["opt"]["rows"].split(",")], rows=rows), open(os.path.join(OUT, "all_%s.json" % NAME), "w"))

if __name__ == "__main__" and MODE == "plot":
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    E = json.load(open(os.path.join(OUT, "all_%s.json" % NAME))); p = E["params"]; x, bw, use, tw, R, IV = T.prepare(); w = (x > -15) & (x < 30)
    DAY = datetime.datetime.fromtimestamp(FD.ladder()[0]["t_start"]).strftime("%Y-%m-%d")
    TL = next("fridge %.0f mK" % (1e3 * float(l.split()[2])) for l in open(os.path.join(FD.HERE, *[".."] * 4, "minmaxtemp_triton2_CD12_B5_F4.txt")) if l.split()[0] == DAY) + (", readout filter divided out" if FD.FILT else "")
    pages = np.array_split(np.arange(len(R)), 6)                     # 6 pages of 6-7 full-width panels, as slices.py
    for k, idx in enumerate(pages, 1):
        fig, ax = plt.subplots(len(idx), 1, figsize=(10, 1.9 * len(idx)), sharex=True)
        for a, i in zip(ax, idx):
            r, o = R[i], E["rows"][i]; fit = o["uV"] in E["fit_rows"]
            S = np.array(o["S"]); y = DF.inp(r, r["P"]); mod = DF.inp(r, DF.mu_of(p, r, S, x)); bg = mod - p["A_T"] * 1e3 * S
            a.semilogy(x[w], np.maximum(y[w], 0.05), color="k", lw=0.6, label="data")
            a.semilogy(x[w], np.where(r["use"], mod, np.nan)[w], color="C3", lw=1.1, label="model")
            a.semilogy(x[w], bg[w], color="C0", lw=0.9, ls="--", label=("flat" if DF.BGN == "flat" else "smooth") + " background (part of the model)")
            for lo, hi in IV + [(-0.7, 0.7)]:
                if hi > -15 and lo < 30:
                    a.axvspan(lo, hi, color="0.9", lw=0, zorder=0)
            a.set(xlim=(-15, 30), ylim=(0.3, 2 * max(y[w & ~tw].max(), 3)))
            a.text(0.01, 0.82, "%s%s    misfit %.1f per bin" % (r["label"], " (fitted)" if fit else "", o["misfit"]) + ("    $\\delta$ = %.2f kHz" % o["delta"] if "delta" in o else ""), transform=a.transAxes,
                   fontsize=9, fontweight="bold" if fit else "normal")
        ax[0].legend(loc="upper right", fontsize=8); ax[-1].set_xlabel("offset from drive frequency (kHz)"); fig.supylabel("signal (fW/Hz)")
        ax[0].set_title("#1, %s: model with the parameters fitted to the 7 bold slices, the same for all slices (grey: masked)   [%d/%d]"
                        % (TL, k, len(pages)), fontsize=10)
        fig.tight_layout(); fig.savefig(os.path.join(OUT, "slices_all_%s_p%d.png" % (NAME, k)), dpi=110); plt.close(fig)
