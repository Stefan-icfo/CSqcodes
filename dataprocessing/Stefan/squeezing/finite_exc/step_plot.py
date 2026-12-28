"""#1 (baseline, no readout filter): the core + step fit (dfree_fit.py step -> all_NAME.json) against the plain delta-per-slice fit
(all_TDflatd.json) and the one with the side peaks weighted x10 (all_TDflatd_pk_b.json), on every slice: spectra with the core and the step
drawn separately, delta, misfit, core share q, side-peak heights (model/data) and misfit and model/data area by region on the seven fitted
slices (as stoch_peaks_plot.py). Memo: memos/misfit/step_fit.
usage: python step_plot.py NAME [all-file] [out-dir] -> step_NAME_p1-6.png, step_NAME_summary.png, step_NAME.json, step_NAME_table.tex"""
import os, sys, json, math, datetime, numpy as np
from scipy.special import exp1
A = sys.argv[1:]; NAME = A[0] if A else "TDflatd_step_b"; AF = A[1] if len(A) > 1 else None; OD = A[2] if len(A) > 2 else None
sys.argv = sys.argv[:1] + ["plot_all"]
import jacobi_dfree as JD
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
T, DF, FD = JD.T, JD.DF, JD.FD
OUT, FIT = OD or FD.OUT, [552, 795, 1145, 1648, 2374, 4102, 5907]
REG = [("weak side", -15, -0.7), ("0.7-10", 0.7, 10), ("10-20", 10, 20), ("20-30", 20, 30)]
x, bw, use, tw, R, IV = JD.allrows(); Wp = JD.tracked()
DAY = datetime.datetime.fromtimestamp(FD.ladder()[0]["t_start"]).strftime("%Y-%m-%d")
TL = next("fridge %.0f mK" % (1e3 * float(l.split()[2])) for l in open(os.path.join(FD.HERE, *[".."] * 4, "minmaxtemp_triton2_CD12_B5_F4.txt")) if l.split()[0] == DAY)
ld = lambda f: json.load(open(f))
FITS = [("stochastic", "C3", ld(os.path.join(FD.OUT, "all_TDflatd.json"))), ("stochastic, peaks x10", "C1", ld(os.path.join(FD.OUT, "all_TDflatd_pk_b.json"))),
        ("core + step", "C0", ld(AF or os.path.join(FD.OUT, "all_%s.json" % NAME)))]
ROW = [{o["uV"]: o for o in F["rows"]} for _, _, F in FITS]
FF = os.path.join(FD.OUT, "fit_%s.json" % NAME); STP = (ld(FF).get("step") if os.path.exists(FF) else None) or dict(w_kHz=0.35, kappa_kHz=17.0)
AT = FITS[2][2]["params"]["A_T"]


def curve(k, r):
    o = ROW[k][r["drives"][0]]; return DF.mu_of(FITS[k][2]["params"], r, np.array(o["S"]), x)


def parts(r, mu):
    """core and step of the step fit in signal units, each on the slice's fitted flat level"""
    o = ROW[2][r["drives"][0]]; St = np.array(o["S"]); b = float(np.median(DF.inp(r, mu) - AT * 1e3 * St))
    a = (o["x0"] - x + 1j * STP["w_kHz"]) / STP["kappa_kHz"]; J = np.imag(-np.exp(a) * exp1(a)) / (math.pi * STP["kappa_kHz"]) / 1e3
    return AT * 1e3 * o["q"] * np.array(o["S_core"]) + b, AT * 1e3 * (1 - o["q"]) * max(o["n2"] - o["coh"], 0.0) * J + b


def heights(r, w, curves):
    """strong / weak side-peak height: max of the data (3-bin mean) and of each model curve over the unmasked bins of the side-peak window
    (tracked position +-1 kHz, else 0.8-3 kHz above / below the tone), as stoch_peakpar.heights"""
    y = DF.inp(r, r["P"]); u = r["use"]; ys = np.convolve(np.where(u, y, np.nan), np.ones(3) / 3, "same"); out = []
    for lo, hi in (((w - 1, w + 1), (-w - 1, -w + 1)) if w else ((0.8, 3.0), (-3.0, -0.8))):
        k = (x > lo) & (x < hi) & u; out.append([float(np.nanmax(ys[k]))] + [float(np.max(m[k])) for m in curves])
    return out


def pdev(r, mu):
    """misfit per pair of bins (as d2fit.nll) and the pair indices"""
    u = r["use"]; i = np.where(u)[0]; i = i[:len(i) // 2 * 2].reshape(-1, 2); i = i[i[:, 1] - i[:, 0] == 1]
    Pm, mm, vm = r["P"][i].mean(1), np.maximum(mu[i].mean(1), 1e-6), r["var"][i].mean(1) / 2
    return mm ** 2 / vm * (np.log(mm / Pm) + Pm / mm - 1), i


def peakmis(r, mu, w):
    """misfit per pair in the side-peak windows (a bin of the pair within 1 kHz of +-w, as dfree_fit peaks)"""
    dev, i = pdev(r, mu); k = ((np.abs(x[i] - w) < 1) | (np.abs(x[i] + w) < 1)).any(1); return float(dev[k].mean())


def regions(r, mu):
    """misfit per pair of bins and model/data signal area by region (filter_regions.py)"""
    u = r["use"]; dev, i = pdev(r, mu); xp = x[i].mean(1)
    sd, sm = DF.inp(r, r["P"]), DF.inp(r, mu); q = dict(misfit=float(dev.mean()))
    for lab, a, b in REG:
        kk = u & (x > a) & (x < b); q[lab] = dict(misfit=float(dev[(xp > a) & (xp < b)].mean()), ratio=float(sm[kk].sum() / sd[kk].sum()))
    return q


res = []
for r in R:
    uv = r["drives"][0]; w = Wp.get(round(r["V"], 3)); C = [curve(k, r) for k in range(3)]; H = heights(r, w, [DF.inp(r, m) for m in C]); o2 = ROW[2][uv]
    res.append(dict(label=r["label"], V=r["V"], uV=uv, fitted=uv in FIT, tracked=w is not None, delta=[ROW[k][uv]["delta"] for k in range(3)],
                    misfit=[ROW[k][uv]["misfit"] for k in range(3)], misfit_peaks=[peakmis(r, C[k], w) if w else None for k in range(3)], q=o2["q"], x0=o2["x0"],
                    strong=[v / H[0][0] for v in H[0][1:]], weak=[v / H[1][0] for v in H[1][1:]], regions=[regions(r, C[k]) if uv in FIT else None for k in range(3)]))
json.dump(dict(name=NAME, fits=[f[0] for f in FITS], params=[f[2]["params"] for f in FITS], step=STP, rows=res), open(os.path.join(OUT, "step_%s.json" % NAME), "w"), indent=1, default=float)
rg = lambda v, f: (f + "--" + f) % (min(v), max(v))
with open(os.path.join(OUT, "step_%s_table.tex" % NAME), "w") as fh:                         # memo table: ranges over the seven fitted slices
    for k, (nm, _, _) in enumerate(FITS):
        Q = [o["regions"][k] for o in res if o["fitted"]]
        fh.write("%s & %s & " % (nm.replace("x10", "$\\times10$"), rg([q["misfit"] for q in Q], "%.1f")) + " & ".join(rg([q[l]["ratio"] for q in Q], "%.2f") for l, _, _ in REG)
                 + " & %s \\\\\n" % rg([o["strong"][k] for o in res if o["fitted"]], "%.2f"))
print("%-10s %20s | %20s | %5s | %16s | %16s" % ("slice", "delta st / pk / step", "misfit st / pk / step", "q", "strong m/d", "weak m/d"))
for o in res:
    print("%-10s%s %s | %s | %5.2f | %s | %s" % (o["label"], "*" if o["fitted"] else " ", " / ".join("%5.2f" % d for d in o["delta"]), " / ".join("%5.1f" % v for v in o["misfit"]),
                                                 o["q"], " / ".join("%.2f" % v for v in o["strong"]), " / ".join("%.2f" % v for v in o["weak"])))
pages = np.array_split(np.arange(len(R)), 6)
for pg, idx in enumerate(pages, 1):
    fig, ax = plt.subplots(len(idx), 2, figsize=(15, 2.2 * len(idx)), gridspec_kw=dict(width_ratios=[1.6, 1]), squeeze=False)
    for j, i in enumerate(idx):
        r = R[i]; o = res[i]; y = DF.inp(r, r["P"]); w = Wp.get(round(r["V"], 3)); C0, C2 = curve(0, r), curve(2, r); core, stp = parts(r, C2)
        for a, (lo, hi) in ((ax[j, 0], (-15, 30)), (ax[j, 1], (-w - 2, 2 * w + 2) if w else (-6, 8))):
            kk = (x > lo) & (x < hi); m = lambda v: np.where(r["use"], v, np.nan)[kk]
            a.semilogy(x[kk], np.maximum(y[kk], 0.05), color="k", lw=0.6)
            a.semilogy(x[kk], m(DF.inp(r, C0)), color="C3", lw=1.0); a.semilogy(x[kk], m(DF.inp(r, C2)), color="C0", lw=1.2)
            a.semilogy(x[kk], m(core), color="C0", lw=0.9, ls="--"); a.semilogy(x[kk], m(stp), color="C0", lw=0.9, ls=":")
            for l0, h0 in IV + [(-0.7, 0.7)]:
                if h0 > lo and l0 < hi:
                    a.axvspan(l0, h0, color="0.9", lw=0, zorder=0)
            a.set(xlim=(lo, hi), ylim=(0.3, 2 * max(y[kk & ~tw].max(), 3)))
        ax[j, 0].text(0.01, 0.82, "%s%s   $\\delta$ (kHz) %.2f / %.2f   misfit %.1f / %.1f   core share q %.2f" % (
            r["label"], " (fitted)" if o["fitted"] else "", o["delta"][0], o["delta"][2], o["misfit"][0], o["misfit"][2], o["q"]),
            transform=ax[j, 0].transAxes, fontsize=8.5, fontweight="bold" if o["fitted"] else "normal")
    H = [plt.Line2D([], [], color="k", lw=1, label="data"), plt.Line2D([], [], color="C3", lw=1, label="stochastic, $\\delta$ per slice"),
         plt.Line2D([], [], color="C0", lw=1.2, label="core + step"), plt.Line2D([], [], color="C0", lw=0.9, ls="--", label="core (q of the weight)"),
         plt.Line2D([], [], color="C0", lw=0.9, ls=":", label="step (1 - q)")]
    fig.legend(handles=H, loc="upper center", bbox_to_anchor=(0.5, 0.975), ncol=5, fontsize=9, frameon=False)
    ax[-1, 0].set_xlabel("offset from drive frequency (kHz)"); ax[-1, 1].set_xlabel("offset (kHz), zoom on the side peaks"); fig.supylabel("signal (fW/Hz)")
    fig.suptitle("#1, %s: every slice; text: delta and misfit per bin, stochastic / core + step (bold: fitted; grey: masked)   [%d/%d]" % (TL, pg, len(pages)), fontsize=10, y=0.995)
    fig.tight_layout(rect=(0, 0, 1, 0.96)); fig.savefig(os.path.join(OUT, "step_%s_p%d.png" % (NAME, pg)), dpi=100); plt.close(fig)
V = np.array([o["V"] for o in res]); fig, ax = plt.subplots(2, 3, figsize=(18, 9)); ax = ax.ravel(); RS = np.array(res)
for k, (nm, cl, _) in enumerate(FITS):
    ax[0].plot(V, [o["delta"][k] for o in res], "o-", color=cl, ms=4, lw=1, label=nm)
    ax[1].plot(V, [o["misfit"][k] for o in res], "o-", color=cl, ms=4, lw=1, label=nm)
    pk = np.array([o["misfit_peaks"][k] is not None for o in res]); ax[2].plot(V[pk], [o["misfit_peaks"][k] for o in RS[pk]], "o-", color=cl, ms=4, lw=1, label=nm)
    for a, key in ((ax[3], "strong"), (ax[4], "weak")):
        tr = np.array([o["tracked"] for o in res]); a.plot(V[tr], [o[key][k] for o in RS[tr]], "o-", color=cl, ms=4, lw=1, label=nm)
ax[5].plot(V, [o["q"] for o in res], "o-", color="C0", ms=4, lw=1, label="core + step: core share q")
ax[5].plot(V[[o["fitted"] for o in res]], [o["q"] for o in res if o["fitted"]], "o", color="C0", ms=8, mfc="none", label="fitted slices")
for a, t, yl in zip(ax, ("detuning per slice", "misfit per slice", "misfit in the side-peak windows", "strong side peak: model / data height",
                         "weak side peak: model / data height", "core share of the slice's incoherent weight"),
                    ("$\\delta$ (kHz)", "misfit per bin (0.5 = noise only)", "misfit per bin", "model / data", "model / data", "q")):
    a.set(xscale="log", xlabel="drive (mV)", ylabel=yl, title=t); a.grid(alpha=0.3); a.legend(fontsize=8)
ax[1].set_yscale("log"); ax[2].set_yscale("log"); ax[3].axhline(1, color="0.5", lw=0.8); ax[4].axhline(1, color="0.5", lw=0.8); ax[5].set_ylim(-0.03, 1.05)
fig.suptitle("#1, %s: core + step fit (%s) against the stochastic fit and the one with the side peaks x10 (heights: slices with a tracked peak)" % (TL, NAME), fontsize=10)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "step_%s_summary.png" % NAME), dpi=110); plt.close(fig); print("saved")
