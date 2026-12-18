"""What K2 does to the #1 slices: model of the D fit (fit_TD_bg7) with K2 changed and the other parameters fixed (gain profiled).
usage: python k2_effect.py run  -> out_v1/k2_effect.json (misfit for K2 = -0.1 ... 0.1 kHz, spectra at -0.03, 0, +0.03 kHz)
       python k2_effect.py plot -> out_v1/k2_effect.png (with the D2 search of fit_TD2_bg7_search.log: every 10th evaluation; the
       search stopped after 321 evaluations, out of memory, having returned to K2 = 0 after ~150)"""
import os, sys, re, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); MODE = sys.argv[1] if len(sys.argv) > 1 else ""
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "..", "..", "simulations")))
sys.argv = ["thermal_duffing_fit.py", "k2effect", "rows=552,795,1145,1648,2374,4102,5907", "bg=5", "chunks=3", "k2"]
import thermal_duffing_fit as T
DF = T.DF; OUT = DF.FD.OUT; K2S = [-0.1, -0.03, -0.01, 0.0, 0.01, 0.03, 0.1]; SHOW = [-0.03, 0.0, 0.03]

if __name__ == "__main__" and MODE == "run":
    from multiprocessing import Pool
    p0 = json.load(open(os.path.join(OUT, "fit_TD_bg7.json")))["params"]; ctx = T.prepare(); res = []
    with Pool(12) as pool:
        for k2 in K2S:
            p = dict(p0, k2=k2); sims, kept = T.model(p, pool, ctx); A, L, parts = T.profile(p, ctx, sims)
            res.append(dict(k2=k2, A_T=A, L=L, nbins=[q["nbins"] for q in parts], rows=[q["whittle"] for q in parts], kept=min(kept),
                            tone=[q["tone_model"] / q["tone_data"] for q in parts], S=[s[0].tolist() for s in sims] if k2 in SHOW else None))
            print("k2 %+.2f  L %.0f  A_T %.1f" % (k2, L, A), flush=True)
    json.dump(dict(p0=p0, res=res), open(os.path.join(OUT, "k2_effect.json"), "w"))

if __name__ == "__main__" and MODE == "plot":
    import matplotlib, datetime
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    E = json.load(open(os.path.join(OUT, "k2_effect.json")))
    H = [dict(L=float(m.group(1)), k2=float(m.group(2))) for m in (re.search(r"L ([\d.]+) .* k2 (\S+)", l) for l in
         open(os.path.join(OUT, "fit_TD2_bg7_search.log"), encoding="utf-8-sig")) if m]
    x, bw, use, tw, R, IV = T.prepare(); nb = sum(E["res"][0]["nbins"]); w = (x > -15) & (x < 30)
    DAY = datetime.datetime.fromtimestamp(DF.FD.ladder()[0]["t_start"]).strftime("%Y-%m-%d")
    TL = next("fridge %.0f mK" % (1e3 * float(l.split()[2])) for l in open(os.path.join(DF.FD.HERE, *[".."] * 4, "minmaxtemp_triton2_CD12_B5_F4.txt")) if l.split()[0] == DAY)
    fig, ax = plt.subplots(4, 1, figsize=(10, 10), gridspec_kw=dict(height_ratios=[1.3, 1, 1, 1]))
    a = ax[0]
    a.plot([q["k2"] for q in H], [q["L"] / nb for q in H], ".", color="0.35", ms=5, zorder=3, label="D2 fit search, all other parameters free (every 10th evaluation)")
    a.plot([q["k2"] for q in E["res"]], [q["L"] / nb for q in E["res"]], "o-", color="C3", ms=4, lw=1, label="other parameters fixed at the D fit")
    a.set(xlim=(-0.11, 0.11), xlabel=r"$k_2 = K_2 n_T^2/2\pi$ (kHz)", ylabel="misfit per bin (all slices)")
    a.legend(fontsize=8, loc="upper center"); a.set_title("#1, %s: what $K_2$ does (top: misfit; below: three slices, other parameters fixed)" % TL, fontsize=10)
    col = {-0.03: "C0", 0.0: "C3", 0.03: "C1"}
    for a, i in zip(ax[1:], [0, 4, 6]):
        r = R[i]; y = r["P"] - r["N"] - r["floor"]
        a.semilogy(x[w], np.maximum(y[w], 0.05), color="k", lw=0.6, label="data")
        for q in sorted(E["res"], key=lambda q: q["k2"] == 0.0):           # K2 = 0 (the D fit) drawn last
            if q["S"]:
                mod = DF.mu_of(dict(E["p0"], A_T=q["A_T"]), r, np.array(q["S"][i]), x) - r["N"] - r["floor"]
                a.semilogy(x[w], np.where(r["use"], mod, np.nan)[w], color=col[q["k2"]], lw=1.3 if q["k2"] == 0 else 0.9,
                           label="$k_2$ = %+.2f kHz: misfit %.1f per bin" % (q["k2"], q["rows"][i] / q["nbins"][i]))
        for lo, hi in IV + [(-0.7, 0.7)]:
            if hi > -15 and lo < 30:
                a.axvspan(lo, hi, color="0.9", lw=0, zorder=0)
        a.set(xlim=(-15, 30), ylim=(0.3, 2 * y[w & ~tw].max()), ylabel="fW/Hz"); a.text(0.01, 0.85, r["label"], transform=a.transAxes, fontsize=9)
        h, l = a.get_legend_handles_labels(); a.legend([h[k] for k in (0, 1, 3, 2)], [l[k] for k in (0, 1, 3, 2)], fontsize=7, loc="upper right")
    ax[-1].set_xlabel("offset from drive frequency (kHz)")
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "k2_effect.png"), dpi=110)

    def pk(S, lo, hi):                                             # peak position (parabola through the top three bins)
        k = np.where((x > lo) & (x < hi))[0]; j = k[np.argmax(S[k])]; a_, b_, c_ = S[j - 1], S[j], S[j + 1]
        return x[j] + 0.5 * (a_ - c_) / (a_ - 2 * b_ + c_) * (x[1] - x[0])
    for i, wins in ((4, [(4, 9)]), (6, [(8, 14), (18.5, 26)])):
        y = np.where(R[i]["use"], R[i]["P"] - R[i]["N"] - R[i]["floor"], 0)
        print(R[i]["label"], "peaks (kHz): data", " ".join("%.2f" % pk(y, *v) for v in wins), "| " + " | ".join(
            "k2 %+.2f: %s" % (q["k2"], " ".join("%.2f" % pk(np.array(q["S"][i]), *v) for v in wins)) for q in E["res"] if q["S"]))
