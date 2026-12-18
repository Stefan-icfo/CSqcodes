"""#1: the 50 Hz lines around the tone taken as extra drive (drive x (1 + am sin th) e^{i pm sin th}, th = 2 pi 50 Hz t + random phase),
at the parameters of the one-noise-level fit TD_bg7 (gain re-fitted). pm = 1.19 rad gives the measured +-50 Hz lines (J1^2/J0^2 = 0.56, #4).
usage: python drive50.py run   -> out_v1/drive50.json;   python drive50.py plot -> out_v1/drive50.png"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); MODE = sys.argv[1] if len(sys.argv) > 1 else ""
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "..", "..", "simulations")))
sys.argv = ["thermal_duffing_fit.py", "drive50", "rows=552,795,1145,1648,2374,4102,5907", "bg=5", "chunks=3"]
import thermal_duffing_fit as T
DF = T.DF; OUT = DF.FD.OUT
VAR = [("no modulation", {}), ("PM 1.19 rad", dict(pm=1.19)), ("AM 3 %", dict(am=0.03)), ("AM 10 %", dict(am=0.1)), ("AM 30 %", dict(am=0.3))]

if __name__ == "__main__" and MODE == "run":
    from multiprocessing import Pool
    p0 = json.load(open(os.path.join(OUT, "fit_TD_bg7.json")))["params"]; ctx = T.prepare(); x, bw, R = ctx[0], ctx[1], ctx[4]; res = []
    i0 = int(np.argmin(abs(x)))
    with Pool(12) as pool:
        for lab, mp in VAR:
            p = dict(p0, am=0.0, pm=0.0, fm=50.0); p.update(mp); sims, kept = T.model(p, pool, ctx); A, L, parts = T.profile(p, ctx, sims)
            nb = [q["nbins"] for q in parts]; near = [((s[0][i0 - 1] + s[0][i0 + 1]) / 2) / (s[0][i0] + s[1] / bw) for s in sims]
            res.append(dict(label=lab, mod=mp, A_T=A, L=L, rows=[q["whittle"] / q["nbins"] for q in parts], tone=[q["tone_model"] / q["tone_data"] for q in parts],
                            near=near, S=[(A * 1e3 * s[0]).tolist() for s in sims], coh=[A * 1e3 * s[1] for s in sims]))
            print("%-14s L %.0f (%.2f/bin)  A_T %.1f  rows %s  tone m/d %s  near-tone bins +-1 / centre %s" % (
                lab, L, L / sum(nb), A, " ".join("%.1f" % v for v in res[-1]["rows"]), " ".join("%.2f" % v for v in res[-1]["tone"]),
                " ".join("%.2f" % v for v in near)), flush=True)
    dnear = [(((r["P"] - r["N"] - r["floor"])[i0 - 1] + (r["P"] - r["N"] - r["floor"])[i0 + 1]) / 2) / (r["P"] - r["N"] - r["floor"])[i0] for r in R]
    print("data near-tone bins +-1 / centre:", " ".join("%.2f" % v for v in dnear))
    json.dump(dict(p0=p0, labels=[r["label"] for r in R], V=[r["V"] for r in R], data_near=dnear, res=res), open(os.path.join(OUT, "drive50.json"), "w"))

if __name__ == "__main__" and MODE == "plot":
    import matplotlib, datetime
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from scipy.special import jv
    E = json.load(open(os.path.join(OUT, "drive50.json"))); x, bw, use, tw, R, IV = T.prepare(); B = 1.19
    DAY = datetime.datetime.fromtimestamp(DF.FD.ladder()[0]["t_start"]).strftime("%Y-%m-%d")
    TL = next("fridge %.0f mK" % (1e3 * float(l.split()[2])) for l in open(os.path.join(DF.FD.HERE, *[".."] * 4, "minmaxtemp_triton2_CD12_B5_F4.txt")) if l.split()[0] == DAY)
    SQ = os.path.normpath(os.path.join(HERE, "..")); sys.path[:0] = [SQ, os.path.join(SQ, "sideband_dk")]; os.chdir(os.path.join(SQ, "sideband_dk"))
    import sb_dk_fit as SB
    x4, sp4, dr4, fF4, _, _ = SB.load("4 v4 152"); d4 = (x4 - fF4) * 1e6; sp4 = np.asarray(sp4) * 1e15; w4 = np.abs(d4) < 450
    fig = plt.figure(figsize=(12, 8.2)); g = fig.add_gridspec(2, 3)
    a = fig.add_subplot(g[0, :2])
    for v, c in ((319, "C0"), (5907, "C3")):
        i = int(np.argmin(abs(np.asarray(dr4, float) - v))); y = sp4[i] / sp4[i][np.argmin(abs(d4))]
        a.semilogy(d4[w4], np.maximum(y[w4], 1e-4), color=c, lw=0.7, label="#4, %.2f mV (3.35 Hz bins)" % (v / 1e3))
    k = np.arange(-8, 9); a.plot(50 * k, jv(k, B) ** 2 / jv(0, B) ** 2, "k_", ms=14, mew=2, label="phase modulation %.2f rad at 50 Hz" % B)
    a.set(xlim=(-450, 450), ylim=(1e-4, 2), xlabel="offset from the tone (Hz)", ylabel="PSD / PSD at the tone",
          title="lines around the drive tone (#4 at full resolution, %s)" % SB.TMK["4"])
    a.legend(fontsize=8, loc="upper right")
    a = fig.add_subplot(g[0, 2]); i0 = int(np.argmin(abs(x))); kk = np.arange(-6, 7)
    for r, c in zip([R[0], R[4], R[6]], ("C0", "C2", "C3")):
        y = r["P"] - r["N"] - r["floor"]; a.semilogy(x[i0 + kk] * 1e3, y[i0 + kk] / y[i0], "o-", color=c, ms=3, lw=0.8, label="#1, " + r["label"])
    J = jv(np.arange(-12, 13), B) ** 2; f = 50 * np.arange(-12, 13); pb = [J[np.abs(f - xb * 1e3) <= 35.2].sum() / J[np.abs(f) <= 35.2].sum() for xb in x[i0 + kk]]
    a.plot(x[i0 + kk] * 1e3, pb, "k_", ms=10, mew=2, label="same modulation,\nin 70.4 Hz bins")
    a.set(xlabel="offset from the tone (Hz)", ylabel="bin / centre bin", title="#1 (70.4 Hz bins), %s" % TL, ylim=(1e-3, 2)); a.legend(fontsize=7)
    p0 = E["p0"]; show = [("no modulation", "C2", "-"), ("PM 1.19 rad", "C3", "--"), ("AM 10 %", "C1", "-")]; wx = (x > -15) & (x < 30)
    for j, i in enumerate((0, 4, 6)):
        a = fig.add_subplot(g[1, j]); r = R[i]; y = r["P"] - r["N"] - r["floor"]; a.semilogy(x[wx], np.maximum(y[wx], 0.05), "k", lw=0.5, label="data")
        for lab, c, ls in show:
            q = next(q for q in E["res"] if q["label"] == lab); S = np.array(q["S"][i]) / (q["A_T"] * 1e3)
            m = DF.mu_of(dict(p0, A_T=q["A_T"]), r, S, x) - r["N"] - r["floor"]
            a.semilogy(x[wx], np.where(r["use"], m, np.nan)[wx], color=c, ls=ls, lw=1, label="model, %s (misfit %.1f per bin)" % (lab, q["rows"][i]))
        a.set(xlim=(-15, 30), ylim=(0.3, 2 * y[wx & ~tw].max()), xlabel="offset from drive frequency (kHz)", title="#1, " + r["label"])
        a.legend(fontsize=6.5, loc="upper right")
    fig.axes[2].set_ylabel("signal (fW/Hz)")
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "drive50.png"), dpi=110)
