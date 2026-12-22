"""#1 (baseline, no readout filter): the stochastic delta-per-slice fit with the side peaks weighted x10 (dfree_fit.py peaks -> all_NAME.json)
against the unweighted one (all_TDflatd.json) and the Jacobi V fit with the side peaks x10 (out_jacobi/all_JBd_V_peaks.json), on every slice:
spectra, delta, misfit, side-peak heights (model/data, as stoch_peakpar.heights), and misfit and model/data area by region on the seven fitted
slices (as filter_regions.py). Memo: memos/finite_exc/stoch_peaks.
usage: python stoch_peaks_plot.py NAME -> out_v1/stoch_peaks_NAME_p1-6.png, stoch_peaks_NAME_summary.png, stoch_peaks_NAME.json, _table.tex"""
import os, sys, json, math, datetime, numpy as np
NAME = sys.argv[1] if len(sys.argv) > 1 else "TDflatd_pk_a"; sys.argv = sys.argv[:1] + ["plot_all"]
import jacobi_dfree as JD
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
T, DF, FD = JD.T, JD.DF, JD.FD
OUT, FIT = FD.OUT, [552, 795, 1145, 1648, 2374, 4102, 5907]
REG = [("weak side", -15, -0.7), ("0.7-10", 0.7, 10), ("10-20", 10, 20), ("20-30", 20, 30)]
x, bw, use, tw, R, IV = JD.allrows(); Wp = JD.tracked()
DAY = datetime.datetime.fromtimestamp(FD.ladder()[0]["t_start"]).strftime("%Y-%m-%d")
TL = next("fridge %.0f mK" % (1e3 * float(l.split()[2])) for l in open(os.path.join(FD.HERE, *[".."] * 4, "minmaxtemp_triton2_CD12_B5_F4.txt")) if l.split()[0] == DAY) + (", readout filter divided out" if FD.FILT else "")
ld = lambda f: json.load(open(f))
FITS = [("stochastic", "C3", ld(os.path.join(OUT, "all_TDflatd.json"))), ("stochastic, peaks x10", "C1", ld(os.path.join(OUT, "all_%s.json" % NAME))),
        ("Jacobi V, peaks x10", "C2", ld(os.path.join(JD.JOUT, "all_JBd_V_peaks.json")))]
ROW = [{o["uV"]: o for o in F["rows"]} for _, _, F in FITS]
shown = lambda k, o: k < 2 or o["fitted"] or not (o["at_margin"] or o["delta"] < -0.95 or o["delta"] > 0.97 * JD.MARG * o["dmax"])   # as plot_all


def curve(k, r):
    o = ROW[k][r["drives"][0]]; return DF.mu_of(FITS[k][2]["params"], r, np.array(o["S"]), x)


def heights(r, w, curves):
    """strong / weak side-peak height: max of the data (3-bin mean) and of each model curve over the unmasked bins of the side-peak window
    (tracked position +-1 kHz, else 0.8-3 kHz above / below the tone), as stoch_peakpar.heights"""
    y = DF.inp(r, r["P"]); u = r["use"]; ys = np.convolve(np.where(u, y, np.nan), np.ones(3) / 3, "same"); out = []
    for lo, hi in (((w - 1, w + 1), (-w - 1, -w + 1)) if w else ((0.8, 3.0), (-3.0, -0.8))):
        k = (x > lo) & (x < hi) & u; out.append([float(np.nanmax(ys[k]))] + [float(np.max(m[k])) if m is not None else None for m in curves])
    return out


def regions(r, mu):
    """misfit per pair of bins and model/data signal area by region (filter_regions.py)"""
    u = r["use"]; i = np.where(u)[0]; i = i[:len(i) // 2 * 2].reshape(-1, 2); i = i[i[:, 1] - i[:, 0] == 1]
    Pm, mm, vm = r["P"][i].mean(1), np.maximum(mu[i].mean(1), 1e-6), r["var"][i].mean(1) / 2; dev = mm ** 2 / vm * (np.log(mm / Pm) + Pm / mm - 1); xp = x[i].mean(1)
    sd, sm = DF.inp(r, r["P"]), DF.inp(r, mu); q = dict(misfit=float(dev.mean()))
    for lab, a, b in REG:
        kk = u & (x > a) & (x < b); q[lab] = dict(misfit=float(dev[(xp > a) & (xp < b)].mean()), ratio=float(sm[kk].sum() / sd[kk].sum()))
    return q


res = []
for r in R:
    uv = r["drives"][0]; w = Wp.get(round(r["V"], 3)); C = [curve(k, r) if shown(k, ROW[k][uv]) else None for k in range(3)]
    H = heights(r, w, [DF.inp(r, m) if m is not None else None for m in C])
    res.append(dict(label=r["label"], V=r["V"], uV=uv, fitted=uv in FIT, tracked=w is not None, delta=[ROW[k][uv]["delta"] for k in range(3)],
                    shown=[C[k] is not None for k in range(3)], misfit=[ROW[k][uv]["misfit"] if C[k] is not None else None for k in range(3)],
                    misfit_peaks=ROW[1][uv].get("misfit_peaks"), strong=[None if v is None else v / H[0][0] for v in H[0][1:]],
                    weak=[None if v is None else v / H[1][0] for v in H[1][1:]], regions=[regions(r, C[k]) if (C[k] is not None and uv in FIT) else None for k in range(3)]))
json.dump(dict(name=NAME, fits=[f[0] for f in FITS], params=[f[2]["params"] for f in FITS], rows=res), open(os.path.join(OUT, "stoch_peaks_%s.json" % NAME), "w"), indent=1, default=float)
rg = lambda v, f: (f + "--" + f) % (min(v), max(v))
with open(os.path.join(OUT, "stoch_peaks_%s_table.tex" % NAME), "w") as fh:                  # memo table: ranges over the seven fitted slices
    for k, (nm, _, _) in enumerate(FITS):
        Q = [o["regions"][k] for o in res if o["fitted"]]
        fh.write("%s & %s & " % (nm.replace("x10", "$\\times10$"), rg([q["misfit"] for q in Q], "%.1f")) + " & ".join(rg([q[l]["ratio"] for q in Q], "%.2f") for l, _, _ in REG)
                 + " & %s \\\\\n" % rg([o["strong"][k] for o in res if o["fitted"]], "%.2f"))
print("%-10s %22s | %22s | %18s | %18s" % ("slice", "delta st / st10 / JV", "misfit st / st10 / JV", "strong m/d", "weak m/d"))
for o in res:
    f = lambda v, p: ("%" + p) % v if v is not None else "-"
    print("%-10s%s %s | %s | %s | %s" % (o["label"], "*" if o["fitted"] else " ", " / ".join("%5.2f" % d for d in o["delta"]), " / ".join(f(v, "5.1f") for v in o["misfit"]),
                                         " / ".join(f(v, ".2f") for v in o["strong"]), " / ".join(f(v, ".2f") for v in o["weak"])))
pages = np.array_split(np.arange(len(R)), 6)
for pg, idx in enumerate(pages, 1):
    fig, ax = plt.subplots(len(idx), 2, figsize=(15, 2.2 * len(idx)), gridspec_kw=dict(width_ratios=[1.6, 1]), squeeze=False)
    for j, i in enumerate(idx):
        r = R[i]; o = res[i]; y = DF.inp(r, r["P"]); w = Wp.get(round(r["V"], 3)); C = [curve(k, r) if o["shown"][k] else None for k in range(3)]
        for a, (lo, hi) in ((ax[j, 0], (-15, 30)), (ax[j, 1], (-w - 2, 2 * w + 2) if w else (-6, 8))):
            kk = (x > lo) & (x < hi); a.semilogy(x[kk], np.maximum(y[kk], 0.05), color="k", lw=0.6)
            for k, (nm, cl, _) in enumerate(FITS):
                if C[k] is not None:
                    a.semilogy(x[kk], np.where(r["use"], DF.inp(r, C[k]), np.nan)[kk], color=cl, lw=1.0)
            for l0, h0 in IV + [(-0.7, 0.7)]:
                if h0 > lo and l0 < hi:
                    a.axvspan(l0, h0, color="0.9", lw=0, zorder=0)
            for c0 in ((w, -w) if w else ()):
                a.axvspan(c0 - JD.HW, c0 + JD.HW, color="C1", alpha=0.12, lw=0, zorder=0)
            a.set(xlim=(lo, hi), ylim=(0.3, 2 * max(y[kk & ~tw].max(), 3)))
        ax[j, 0].text(0.01, 0.82, "%s%s   $\\delta$ (kHz) %s   misfit %s" % (r["label"], " (fitted)" if o["fitted"] else "", " / ".join(
            ("%.2f" % d) if s else "-" for d, s in zip(o["delta"], o["shown"])), " / ".join(("%.1f" % v) if v is not None else "-" for v in o["misfit"])),
            transform=ax[j, 0].transAxes, fontsize=8.5, fontweight="bold" if o["fitted"] else "normal")
    H = [plt.Line2D([], [], color="k", lw=1, label="data")] + [plt.Line2D([], [], color=cl, lw=1, label=nm + ", $\\delta$ per slice") for nm, cl, _ in FITS]
    fig.legend(handles=H, loc="upper center", bbox_to_anchor=(0.5, 0.975), ncol=4, fontsize=9, frameon=False)
    ax[-1, 0].set_xlabel("offset from drive frequency (kHz)"); ax[-1, 1].set_xlabel("offset (kHz), zoom on the side peaks"); fig.supylabel("signal (fW/Hz)")
    fig.suptitle("#1, %s: every slice; text: delta and misfit per bin for stochastic / stochastic peaks x10 / Jacobi V peaks x10 (bold: fitted; "
                 "orange: peak windows; grey: masked)   [%d/%d]" % (TL, pg, len(pages)), fontsize=10, y=0.995)
    fig.tight_layout(rect=(0, 0, 1, 0.96)); fig.savefig(os.path.join(OUT, "stoch_peaks_%s_p%d.png" % (NAME, pg)), dpi=100); plt.close(fig)
V = np.array([o["V"] for o in res]); fig, ax = plt.subplots(2, 2, figsize=(14, 9)); ax = ax.ravel()
for k, (nm, cl, _) in enumerate(FITS):
    sh = np.array([o["shown"][k] for o in res])
    ax[0].plot(V[sh], [o["delta"][k] for o in np.array(res)[sh]], "o-", color=cl, ms=4, lw=1, label=nm)
    ax[1].plot(V[sh], [o["misfit"][k] for o in np.array(res)[sh]], "o-", color=cl, ms=4, lw=1, label=nm)
    for a, key in ((ax[2], "strong"), (ax[3], "weak")):
        tr = np.array([o["tracked"] and o[key][k] is not None for o in res]); a.plot(V[tr], [o[key][k] for o in np.array(res)[tr]], "o-", color=cl, ms=4, lw=1, label=nm)
for a, t, yl in zip(ax, ("detuning per slice", "misfit per slice", "strong side peak: model / data height", "weak side peak: model / data height"),
                    ("$\\delta$ (kHz)", "misfit per bin (0.5 = noise only)", "model / data", "model / data")):
    a.set(xscale="log", xlabel="drive (mV)", ylabel=yl, title=t); a.grid(alpha=0.3); a.legend(fontsize=8)
ax[1].set_yscale("log"); ax[2].axhline(1, color="0.5", lw=0.8); ax[3].axhline(1, color="0.5", lw=0.8)
fig.suptitle("#1, %s: stochastic fit with the side peaks weighted x10 (%s) against the unweighted fit and the Jacobi V fit x10 (heights: slices with a tracked peak)" % (TL, NAME), fontsize=10)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "stoch_peaks_%s_summary.png" % NAME), dpi=110); plt.close(fig); print("saved")
