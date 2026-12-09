"""Figures for the strong-vs-weak satellite note (memos/satellite_strong_weak.tex)."""
import os, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sat_strong_weak as S

HERE = S.HERE
FD = os.path.join(HERE, "memos", "figs", "figs_satsw")
os.makedirs(FD, exist_ok=True)
STRONG, WEAK, INK, MUTED, GRID = "#2a78d6", "#eb6834", "#0b0b0b", "#8c8c8c", "#e3e3e0"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#9a9a96", "axes.linewidth": 0.7, "axes.grid": True,
                     "grid.color": GRID, "grid.linewidth": 0.6, "grid.linestyle": "-", "xtick.color": "#52514e",
                     "ytick.color": "#52514e", "axes.labelcolor": "#1a1a19", "axes.titlesize": 9.5, "legend.frameon": False,
                     "legend.fontsize": 7.5, "savefig.dpi": 170})
T_MK = {"1 v2 951": 34, "3 v4 29": 34, "4 v4 152": 34, "5 v5 4": 34, "6 v5 66": 34, "7 v8 1074": 133, "8 v8 1381": 137,
        "9 v8 1708": 137, "10 v11 2948": 157}


def short(lab):
    return "#" + lab.split()[0]


def nbar(lab):
    return float(open(os.path.join(HERE, "rowdata", "rows_%s.csv" % lab.replace(" ", "_"))).readline().split("nbar=")[1]) + 0.5


def fig_overlay():
    """rows at four drives on one axis: where the extra level beside the strong satellite sits"""
    fig, ax = plt.subplots(2, 2, figsize=(11.5, 7.2))
    for a, lab in zip(ax.ravel(), ["4 v4 152", "1 v2 951", "3 v4 29", "7 v8 1074"]):
        D = S.load(lab); G = D["G"]
        v = np.flatnonzero(D["valid"] & (D["w"] > 4 * D["g"]))
        pick = v[np.linspace(0, len(v) - 1, min(4, len(v))).astype(int)]
        cols = plt.cm.Blues(np.linspace(0.45, 0.98, len(pick)))
        nb = max(1, int(round(0.25 * G / abs(D["df"][1] - D["df"][0]))))
        n = (len(D["df"]) // nb) * nb
        x = D["df"][:n].reshape(-1, nb).mean(1)
        lim = 1.45 * D["w"][pick].max() + 5 * G
        for c, k in zip(cols, pick):
            y = D["Y"][k][:n].reshape(-1, nb).mean(1)
            a.semilogy(x, np.clip(y, 1e-2, None), color=c, lw=0.9,
                       label="%.0f $\\mu$V:  $\\omega_j$ = %.1f kHz,  $n_d$ = %.0f" % (D["drive"][k], D["w"][k], D["nd"][k]))
            for s in (+1, -1):
                ys = np.interp(s * D["w"][k], x, y)
                a.plot(s * D["w"][k], ys * 2.2, marker="v", color=c, ms=5, mec="white", mew=0.6)
        ymin, ymax = a.get_ylim()
        for s, nm, col in ((D["strong"], "strong side", STRONG), (-D["strong"], "weak side", WEAK)):
            a.text(s * 0.62 * lim, ymax * 0.35, nm, ha="center", color=INK, fontsize=8.5,
                   bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=col, lw=1.0))
        a.set(xlim=(-lim, lim), xlabel=r"$f-f_F$ (kHz)", ylabel="PSD (fW/Hz)",
              title="%s  (group %s, %d mK)" % (short(lab), S.GROUP[lab], T_MK[lab]))
        a.legend(loc="lower left" if lab == "3 v4 29" else "lower center", fontsize=7, frameon=True, framealpha=0.92, edgecolor="none")
    fig.tight_layout()
    fig.savefig(os.path.join(FD, "overlay.png"))


def fig_lineshapes(linear=False):
    """the two satellites of every dataset, each normalised to its own height and width, outward coordinate"""
    S.LINEAR = linear
    fig, ax = plt.subplots(3, 3, figsize=(11.5, 10.3))
    tt = np.linspace(-6, 6, 400)
    m = np.abs(S.TGRID) <= 6
    for a, lab in zip(ax.ravel(), S.LABS):
        D = S.load(lab)
        R = S.analyse(lab, "raw", D)
        Rt = S.analyse(lab, "raw", linD(D))
        nd = np.array([r["strong"]["nd"] for r in R["rows"]])
        rr = nbar(lab) / nd
        hr = np.median([r["strong"]["A"] / r["weak"]["A"] for r in R["rows"] if r["weak"]["A"] > 0])
        for key, col in (("strong", STRONG), ("weak", WEAK)):
            st, sl = S.stack(R, key), S.stack(Rt, key)
            if sl is not None:
                a.semilogy(S.TGRID[m], np.clip(sl["mean"][m], 2e-3, None), "--", color=col, lw=1.0, label="exact linear [H], %s" % key)
            if st is None:
                continue
            t, y, e = S.TGRID[m], st["mean"][m], st["sem"][m]
            a.fill_between(t, np.clip(y - e, 2e-3, None), np.clip(y + e, 2e-3, None), color=col, alpha=0.22, lw=0)
            a.semilogy(t, np.clip(y, 2e-3, None), "-", color=col, lw=1.4, label="%s satellite, data" % key)
        a.semilogy(tt, 1 / (1 + tt ** 2), ":", color=INK, lw=1.0, label="Lorentzian")
        a.set(ylim=(8e-3, 1.6), xlim=(-6, 6), xlabel=r"$(u-u_0)/\gamma$,  outward from the tone $\rightarrow$",
              ylabel="normalised PSD",
              title="%s  group %s, %d mK" % (short(lab), S.GROUP[lab], T_MK[lab]))
        a.text(0.97, 0.97, "%d rows\n$A_s/A_w$ = %.0f" % (len(R["rows"]), hr), transform=a.transAxes, fontsize=7.5,
               color="#52514e", va="top", ha="right")
    h, l = ax[0, 0].get_legend_handles_labels()
    o = [l.index(x) for x in ("strong satellite, data", "weak satellite, data", "exact linear [H], strong", "exact linear [H], weak", "Lorentzian")]
    fig.legend([h[i] for i in o], [l[i] for i in o], loc="upper center", ncol=5, fontsize=8.5, bbox_to_anchor=(0.5, 1.0))
    S.LINEAR = True
    fig.tight_layout(rect=(0, 0, 1, 0.975))
    fig.savefig(os.path.join(FD, "lineshapes%s.png" % ("_lin" if linear else "")))


def fig_steps():
    """the level just outside each satellite minus just inside, over its height, against thermal/driven energy"""
    fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.3), sharey=True)
    summ = {}
    for lab in S.LABS:
        D = S.load(lab); nb = nbar(lab)
        st, sl = S.steps(D), S.steps(linD(D))
        r = nb / np.array([q["nd"] for q in st]); s = np.array([q["strong"] for q in st]); w = np.array([q["weak"] for q in st])
        ls, lw_ = np.array([q["strong"] for q in sl]), np.array([q["weak"] for q in sl])
        summ[lab] = dict(ratio=(float(np.min(r)), float(np.max(r))), strong=float(np.nanmedian(s)), weak=float(np.nanmedian(w)),
                         s_sd=float(np.nanstd(s)), w_sd=float(np.nanstd(w)), n=int(np.isfinite(s).sum()),
                         lin_strong=float(np.nanmedian(ls)), lin_weak=float(np.nanmedian(lw_)))
        for a, y, yl, col in ((ax[0], s, ls, STRONG), (ax[1], w, lw_, WEAK)):
            ok = np.isfinite(y) & (np.abs(y) < 0.6)
            a.semilogx(r[ok], y[ok], "o", color=col, ms=3.2, alpha=0.45, mec="none", label="data, row")
            if ok.sum():
                xm, ym = np.median(r[ok]), np.median(y[ok])
                a.semilogx(xm, np.nanmedian(yl[ok]), "D", color=INK, ms=5.5, mfc="white", mew=1.0, label="exact linear [H], median")
                a.semilogx(xm, ym, "o", color=col, ms=8, mec="white", mew=1.2, label="data, median")
                a.annotate(short(lab), (xm, ym), textcoords="offset points", xytext=(5, 5 if col == STRONG else -11),
                           fontsize=7.5, color=INK)
    for a, t in zip(ax, ("strong satellite", "weak satellite")):
        a.axhline(0, color=INK, lw=0.7)
        a.set(xlabel=r"thermal over driven energy, $(\bar n+\frac{1}{2})/n_d$", title=t, ylim=(-0.32, 0.34))
        h, l = a.get_legend_handles_labels()
        a.legend([h[l.index(x)] for x in ("data, row", "data, median", "exact linear [H], median")],
                 ["data, row", "data, median", "exact linear [H], median"], loc="lower left", fontsize=7.5)
    ax[0].set_ylabel("(level just outside $-$ just inside) / height")
    fig.tight_layout()
    fig.savefig(os.path.join(FD, "steps.png"))
    return summ


def fig_background():
    """full span, every dataset: one driven row and the undriven reference run"""
    fig, ax = plt.subplots(3, 3, figsize=(11.5, 9.6))
    for a, lab in zip(ax.ravel(), S.LABS):
        D = S.load(lab)
        nb = max(1, int(round(0.5 / abs(D["df"][1] - D["df"][0]))))
        n = (len(D["df"]) // nb) * nb
        x = D["df"][:n].reshape(-1, nb).mean(1)
        v = np.flatnonzero(D["valid"])
        k = v[len(v) // 2]
        dth = (D["x_th"] - D["fF"]) * 1e3
        nbt = max(1, int(round(0.5 / abs(dth[1] - dth[0])))); nt = (len(dth) // nbt) * nbt
        a.semilogy(dth[:nt].reshape(-1, nbt).mean(1), np.clip(D["y_th"][:nt].reshape(-1, nbt).mean(1), 2e-2, None),
                   color=MUTED, lw=0.9, label="undriven reference")
        a.semilogy(x, np.clip(D["Y"][k][:n].reshape(-1, nb).mean(1), 2e-2, None), color=STRONG, lw=0.9,
                   label="driven, %.0f $\\mu$V" % D["drive"][k])
        a.axvline(0, color="#c3c2b7", lw=0.6)
        a.text(0.5 * x.max() * D["strong"], 0.6 * a.get_ylim()[1], "strong side", ha="center", fontsize=8)
        a.set(xlabel=r"$f-f_F$ (kHz)", ylabel="PSD (fW/Hz)", title="%s  group %s, %d mK" % (short(lab), S.GROUP[lab], T_MK[lab]))
        a.legend(loc="upper left" if D["strong"] > 0 else "upper right", fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(FD, "background.png"))


def fig_baselines(labs=("1 v2 951", "4 v4 152", "10 v11 2948")):
    """the same satellites with a constant baseline (the usual Lorentzian + offset) and with a straight line through the
    window edges: a smooth slope is removed by the second, a step at the satellite survives only in the first"""
    fig, ax = plt.subplots(2, len(labs), figsize=(11.5, 6.6))
    tt = np.linspace(-6, 6, 400)
    for row, lin in enumerate((False, True)):
        S.LINEAR = lin
        for a, lab in zip(ax[row], labs):
            R = S.analyse(lab, "raw")
            for key, col in (("strong", STRONG), ("weak", WEAK)):
                st = S.stack(R, key)
                if st is None:
                    continue
                m = np.abs(S.TGRID) <= 6
                t, y, e = S.TGRID[m], st["mean"][m], st["sem"][m]
                a.fill_between(t, np.clip(y - e, 2e-3, None), np.clip(y + e, 2e-3, None), color=col, alpha=0.22, lw=0)
                a.semilogy(t, np.clip(y, 2e-3, None), "-", color=col, lw=1.4, label="%s (%d rows)" % (key, st["n"]))
            a.semilogy(tt, 1 / (1 + tt ** 2), "--", color=INK, lw=0.9, label="Lorentzian")
            a.set(ylim=(8e-3, 1.6), xlim=(-6, 6), xlabel=r"$(u-u_0)/\gamma$, outward $\rightarrow$", ylabel="normalised PSD",
                  title="%s, %s baseline" % (short(lab), "straight-line" if lin else "constant"))
            a.legend(loc="upper right", fontsize=6.8)
    S.LINEAR = True
    fig.tight_layout()
    fig.savefig(os.path.join(FD, "baselines.png"))


def metrics(D, k, s):
    """one row through the data pipeline: strong-peak offset from w, strong HWHM, A_s/A_w, outward steps"""
    y, w = D["Y"][k], D["w"][k]
    fs, fw = S.sat(D, k, s, y), S.sat(D, k, -s, y)
    m = np.abs(s * D["df"] - w) < 0.5 * w
    st = {round(q["drive"]): q for q in S.steps(D)}.get(round(D["drive"][k]), {})
    hr = fs["A"] / fw["A"] if fs and fw and fw["A"] > 0 else np.nan
    return dict(shift=s * D["df"][m][np.argmax(y[m])] - w, g=fs["g"] if fs else np.nan, hr=hr if hr < 500 else np.nan,
                step_s=st.get("strong", np.nan), step_w=st.get("weak", np.nan))


def simD(sim, D, k):
    """a simulated spectrum dressed as a one-row dataset with the measured row's w, Gamma_sat window; strong side = upper"""
    nu = np.array(sim["nu"])
    return dict(df=nu, Y=np.array(sim["P"])[None, :], bad=np.zeros(len(nu), bool), valid=np.array([True]), w=np.array([sim["w_sim"]]),
                g=np.array([D["g"][k]]), G=D["G"], drive=np.array([sim["drive"]]), nd=np.array([sim["nd"]]), strong=+1)


def model_table(labs=("7 v8 1074", "10 v11 2948", "4 v4 152", "1 v2 951", "6 v5 66")):
    """measured and model metrics for every simulated row; model at the measured ratio (fac 1) and, where run, reduced"""
    out = []
    for lab in labs:
        D = S.load(lab)
        sims = [dict(q, fac=1.0) for q in json.load(open(os.path.join(HERE, "rowdata", "langevin_%s.json" % lab.replace(" ", "_"))))]
        p = os.path.join(HERE, "rowdata", "langevin_scan_%s.json" % lab.replace(" ", "_"))
        sims += json.load(open(p)) if os.path.exists(p) else []
        for sim in sims:
            k = int(np.argmin(np.abs(D["drive"] - sim["drive"])))
            out.append(dict(lab=lab, drive=sim["drive"], fac=sim["fac"], ratio=sim["ratio"], G=D["G"], w=D["w"][k],
                            data=metrics(D, k, D["strong"]), model=metrics(simD(sim, D, k), 0, +1)))
        Lt = linD(D)
        for drv in sorted({q["drive"] for q in sims}):
            k = int(np.argmin(np.abs(D["drive"] - drv)))
            sim = dict(nu=D["df"], P=Lt["Y"][k], w_sim=D["w"][k], drive=drv, nd=D["nd"][k])
            out.append(dict(lab=lab, drive=drv, fac=0.0, ratio=0.0, G=D["G"], w=D["w"][k], data=metrics(D, k, D["strong"]),
                            model=metrics(simD(sim, D, k), 0, +1)))
    return out


def linD(D):
    """the dataset with every row's spectrum replaced by the exact linear [H] spectrum at its own u, dw, Gamma (strong side upper)"""
    import sat_langevin as L
    dw = float(open(os.path.join(HERE, "rowdata", "rows_%s.csv" % D["lab"].replace(" ", "_"))).readline().split("dw=")[1].split()[0])
    Y = np.array([L.linear(D["df"], float(r["u_kHz"]), dw, D["G"]) if np.isfinite(float(r["u_kHz"])) else np.full(len(D["df"]), np.nan)
                  for r in D["rows"]])
    return dict(D, Y=Y, strong=+1)


def fig_model(cases=(("7 v8 1074", 5724), ("4 v4 152", 5907), ("1 v2 951", 5907))):
    """one row each: data against the forward model at the measured thermal/driven ratio and at a tenth of it"""
    MOD, MOD2 = "#6a3fb5", "#a98bd9"
    fig, ax = plt.subplots(1, 3, figsize=(11.5, 3.9))
    for a, (lab, drv) in zip(ax, cases):
        D = S.load(lab); k = int(np.argmin(np.abs(D["drive"] - drv))); w = D["w"][k]
        sims = [dict(q, fac=1.0) for q in json.load(open(os.path.join(HERE, "rowdata", "langevin_%s.json" % lab.replace(" ", "_"))))]
        p = os.path.join(HERE, "rowdata", "langevin_scan_%s.json" % lab.replace(" ", "_"))
        sims += json.load(open(p)) if os.path.exists(p) else []
        nb = max(1, int(round(0.25 * D["G"] / abs(D["df"][1] - D["df"][0])))); n = (len(D["df"]) // nb) * nb
        x, y = D["df"][:n].reshape(-1, nb).mean(1), D["Y"][k][:n].reshape(-1, nb).mean(1)
        pk = lambda xx, yy: yy[np.abs(xx - w) < 0.5 * w].max()
        a.semilogy(x, y / pk(x, y), color=INK, lw=0.9, label="data")
        for fac, col, ls, nm in ((1.0, MOD, "-", "model at the measured thermal/driven ratio"), (0.1, MOD2, "--", "model at a tenth of it")):
            q = [z for z in sims if abs(z["drive"] - drv) < 1 and abs(z["fac"] - fac) < 1e-6]
            if q:
                nu, P = np.array(q[0]["nu"]), np.array(q[0]["P"])
                a.semilogy(nu, P / pk(nu, P), ls, color=col, lw=1.2, label=nm)
        for sgn in (+1, -1):
            a.plot(sgn * w, 2.2, "v", color=MUTED, ms=5)
        a.set(xlim=(-1.7 * w, 1.7 * w), ylim=(1e-3, 3.5), xlabel=r"$f-f_F$ (kHz)", ylabel="PSD / strong-satellite peak",
              title="%s  %.0f $\\mu$V, group %s, %d mK\nmeasured $(\\bar n+\\frac{1}{2})/n_d$ = %.2f" % (
                  short(lab), D["drive"][k], S.GROUP[lab], T_MK[lab], nbar(lab) / D["nd"][k]))
    h, l = ax[1].get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", ncol=3, fontsize=8.5, bbox_to_anchor=(0.5, 1.0))
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(os.path.join(FD, "model.png"))
    tab = [dict(lab=r["lab"], drive=r["drive"], fac=r["fac"], ratio=r["ratio"], G=r["G"], data=r["data"], model=r["model"])
           for r in model_table(("4 v4 152", "1 v2 951")) if abs(r["drive"] - 5907) < 1]
    json.dump(tab, open(os.path.join(HERE, "rowdata", "sat_model_table.json"), "w"), indent=1, default=float)
    return tab


if __name__ == "__main__":
    fig_overlay()
    fig_lineshapes()
    summ = fig_steps()
    fig_background()
    fig_baselines()
    fig_model()
    json.dump(summ, open(os.path.join(HERE, "rowdata", "sat_steps_summary.json"), "w"), indent=1)
    for l, v in summ.items():
        print("%-12s ratio %.2f-%.2f  strong %+.3f (lin %+.3f)  weak %+.3f (lin %+.3f)" % (l, *v["ratio"], v["strong"], v["lin_strong"], v["weak"], v["lin_weak"]))
