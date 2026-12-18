"""Which noise level does each #1 slice want? Model of the K2 = 0 fit (fit_TD_bg7, gain fixed) with the noise level of all slices set
to tau = 0.5 ... 2 (theta of thermal_duffing_fit); per slice the misfit (Whittle + tone constraint) against tau and its minimum.
usage: python noise_scan.py run  -> out_v1/noise_scan.json
       python noise_scan.py plot -> out_v1/noise_scan.png"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); MODE = sys.argv[1] if len(sys.argv) > 1 else ""
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "..", "..", "simulations")))
sys.argv = ["thermal_duffing_fit.py", "noisescan", "rows=552,795,1145,1648,2374,4102,5907", "bg=5", "chunks=3"]
import thermal_duffing_fit as T
DF = T.DF; OUT = DF.FD.OUT; TAUS = [0.5, 0.7, 0.85, 1.0, 1.2, 1.4, 2.0]

if __name__ == "__main__" and MODE == "run":
    from multiprocessing import Pool
    p0 = json.load(open(os.path.join(OUT, "fit_TD_bg7.json")))["params"]; ctx = T.prepare(); res = []
    with Pool(12) as pool:
        for th in TAUS:
            sims, kept = T.model(p0, pool, ctx, th=th); L, parts = DF.nll(p0, ctx, sims)
            res.append(dict(tau=th, L=L, rows=[q["whittle"] + q["tone"] for q in parts], nbins=[q["nbins"] for q in parts],
                            tone=[q["tone_model"] / q["tone_data"] for q in parts]))
            print("tau %.2f  L %.0f  rows %s  tone m/d %s" % (th, L, " ".join("%.0f" % v for v in res[-1]["rows"]),
                                                            " ".join("%.2f" % v for v in res[-1]["tone"])), flush=True)
    json.dump(dict(p0=p0, labels=[r["label"] for r in ctx[4]], V=[r["V"] for r in ctx[4]], res=res), open(os.path.join(OUT, "noise_scan.json"), "w"))

if __name__ == "__main__" and MODE == "plot":
    import matplotlib, datetime
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    E = json.load(open(os.path.join(OUT, "noise_scan.json"))); t = np.array([q["tau"] for q in E["res"]]); V = np.array(E["V"])
    M = np.array([q["rows"] for q in E["res"]]) / np.array(E["res"][0]["nbins"])                        # misfit per bin, [tau, row]
    best = []
    for i in range(len(V)):
        j = min(max(int(np.argmin(M[:, i])), 1), len(t) - 2); c = np.polyfit(np.log(t[j - 1:j + 2]), M[j - 1:j + 2, i], 2)
        best.append(float(np.exp(-c[1] / (2 * c[0]))) if c[0] > 0 else float(t[np.argmin(M[:, i])]))
    best = np.array(best); sl = np.polyfit(np.log(V / 2.374), np.log(best), 1)
    DAY = datetime.datetime.fromtimestamp(DF.FD.ladder()[0]["t_start"]).strftime("%Y-%m-%d")
    TL = next("fridge %.0f mK" % (1e3 * float(l.split()[2])) for l in open(os.path.join(DF.FD.HERE, *[".."] * 4, "minmaxtemp_triton2_CD12_B5_F4.txt")) if l.split()[0] == DAY)
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    for i, lab in enumerate(E["labels"]):
        ax[0].plot(t, M[:, i] - M[:, i].min(), "o-", ms=3, lw=1, color=plt.cm.viridis(i / (len(V) - 1)), label=lab)
    ax[0].set(xscale="log", xlabel=r"noise level $\tau$ (all slices; 1 = $K_2=0$ fit)", ylabel="misfit per bin minus its minimum", ylim=(-0.2, 6))
    ax[0].set_xticks(t); ax[0].set_xticklabels(["%g" % v for v in t]); ax[0].legend(fontsize=8, title="slice")
    ax[1].loglog(V, best, "o", color="C3", label="best noise level per slice")
    vv = np.geomspace(V.min(), V.max(), 50); ax[1].loglog(vv, np.exp(sl[1]) * (vv / 2.374) ** sl[0], "--", color="0.4", lw=1,
                                                          label=r"power law: $\tau\propto V^{%.2f}$" % sl[0])
    ax[1].set(xlabel="drive (mV)", ylabel=r"best $\tau$"); ax[1].legend(fontsize=8)
    ax[1].set_xticks([0.5, 1, 2, 5]); ax[1].set_xticklabels(["0.5", "1", "2", "5"]); ax[1].set_yticks([0.6, 0.8, 1, 1.2, 1.5]); ax[1].set_yticklabels(["0.6", "0.8", "1", "1.2", "1.5"])
    for a in ax:
        a.grid(alpha=0.3, which="both"); a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); a.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    fig.suptitle("#1, %s: noise level preferred by each slice (other parameters and gain of the $K_2=0$ fit)" % TL, fontsize=10)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "noise_scan.png"), dpi=110)
    print("best tau per slice:", " ".join("%.2f" % b for b in best), "| power law exponent %.2f, tau(2.374 mV) %.2f" % (sl[0], np.exp(sl[1])))
