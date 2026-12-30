"""#1 (baseline, no readout filter): the attempts to explain the misfit on every slice in one layout. Each slice is one row with one panel per
attempt and the same y-limits in every panel; every panel shows the data and the reference, the stochastic fit with delta per slice
(all_TDflatd.json, grey). Attempts (blue): noise level (all_TDnflatd.json: the shared parameters of the common-delta fit TDnflat7, delta per
slice), core + step (all_TDflatd_step_a.json), tone copies (all_TDflatd_cp_a.json), undriven template + narrow pair
(thermal_shape/template_low_all.json, every slice). Variants (dashed, summary only): common delta (all_TDnflat7, all_TDflat7 = v5),
template without the narrow pair. Misfit per pair of 70.4-Hz bins (d2fit), side-peak heights and regions as copies_plot.py.
Memo: memos/misfit/attempts_compared.
tpl: the measured undriven line inside the stochastic model (dfree_fit.py tmpl, gamma free; all_TDflatd_tp_a.json started at the core + step
values, all_TDflatd_tp_b.json at gamma 0.3 kHz) beside core + step and the template + narrow pair, same layout, the inherited part dotted, delta and core share q per
slice, shared parameters (attempts_table4.tex) -> out_v1/attempts_tpl/. Memo: memos/misfit/template_in_stoch.
usage: python attempts_plot.py [tpl] -> out_v1/attempts/attempts_full_p1-10.png, attempts_zoom_p1-7.png, attempts_summary.png, attempts_delta.png,
       attempts.json, attempts_table1.tex, attempts_table2.tex, attempts_table3.tex"""
import os, sys, json, datetime, numpy as np
TPS = "tpl" in sys.argv[1:]
sys.argv = sys.argv[:1] + ["plot_all"]
import jacobi_dfree as JD
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
DF, FD = JD.DF, JD.FD
assert not FD.FILT, "baseline only"
OUT = os.path.join(FD.OUT, "attempts_tpl" if TPS else "attempts"); os.makedirs(OUT, exist_ok=True)
FIT = [552, 795, 1145, 1648, 2374, 4102, 5907]
REG = [("weak side", -15, -0.7), ("0.7-10", 0.7, 10), ("10-20", 10, 20), ("20-30", 20, 30)]
x, bw, use, tw, R, IV = JD.allrows(); Wp = JD.tracked(); XW = (x > -15.5) & (x < 30.5)
DAY = datetime.datetime.fromtimestamp(FD.ladder()[0]["t_start"]).strftime("%Y-%m-%d")
TL = next("fridge %.0f mK" % (1e3 * float(l.split()[2])) for l in open(os.path.join(FD.HERE, *[".."] * 4, "minmaxtemp_triton2_CD12_B5_F4.txt")) if l.split()[0] == DAY)
ld = lambda n: json.load(open(os.path.join(FD.OUT, n)))
TP = json.load(open(os.path.join(FD.OUT, "thermal_shape", "template_low_all.json"))); TPR = {o["uV"]: o for o in TP["rows"]}
TPC = {o["uV"]: o for o in json.load(open(os.path.join(FD.OUT, "thermal_shape", "template_low_all_clip.json")))["rows"]}   # line clipped at 0 (tables)
CD, CR, CA = "#0b0b0b", "#7f7f7f", "#2a78d6"                     # data, reference, attempt


def stoch(n):
    """signal (fW/Hz, background and floor removed) of a saved stochastic fit per slice, and its stored misfit and delta"""
    F = ld(n); O = {o["uV"]: o for o in F["rows"]}
    f = lambda r: DF.inp(r, DF.mu_of(F["params"], r, np.array(O[r["drives"][0]]["S"]), x))
    f.misfit = lambda r: O[r["drives"][0]]["misfit"]; f.delta = lambda r: O[r["drives"][0]].get("delta", F["params"].get("delta")); f.params = F["params"]
    f.q = (lambda r: O[r["drives"][0]]["q"]) if "q" in F["rows"][0] else None

    def parts(r):                                                    # core q*S and the inherited part, each on the slice's flat level
        o = O[r["drives"][0]]; S, Sc, AT = np.array(o["S"]), o["q"] * np.array(o["S_core"]), F["params"]["A_T"] * 1e3; b = float(np.median(f(r) - AT * S))
        return AT * Sc + b, AT * (S - Sc) + b
    f.parts = parts if f.q else None; return f


def templ(k, T=TPR):
    """template fit k (A: template, B: + narrow pair) per slice, from the stored curves"""
    def f(r):
        s = np.full(len(x), np.nan); s[XW] = T[r["drives"][0]][k]["sig"]; return s
    f.misfit = lambda r: T[r["drives"][0]][k]["misfit"]; f.delta = lambda r: None; f.q = f.parts = None; return f


REF = stoch("all_TDflatd.json")
ATT = [("step", "core + step (analytic edge), $\\delta$ per slice", stoch("all_TDflatd_step_a.json"), None, "core + step"),
       ("tp_a", "core + measured line, start A ($\\gamma_0=0.09$ kHz)", stoch("all_TDflatd_tp_a.json"), None, "core + measured line, start A"),
       ("tp_b", "core + measured line, start B ($\\gamma_0=0.3$ kHz)", stoch("all_TDflatd_tp_b.json"), None, "core + measured line, start B"),
       ("template", "undriven template + narrow pair (no $\\delta$)", templ("B"), ("template alone", templ("A")), "template + narrow pair")] if TPS else [("noise", "noise level $(V/2.37\\,$mV$)^{0.13}$, $\\delta$ per slice", stoch("all_TDnflatd.json"), ("common $\\delta$", stoch("all_TDnflat7.json")), "noise level"),
       ("step", "core + step, $\\delta$ per slice", stoch("all_TDflatd_step_a.json"), None, "core + step"),
       ("copies", "tone copies, $\\delta$ per slice", stoch("all_TDflatd_cp_a.json"), None, "tone copies"),
       ("template", "undriven template + narrow pair (no $\\delta$)", templ("B"), ("template alone", templ("A")), "template + narrow pair")]
V5 = stoch("all_TDflat7.json")
CUR = dict([("ref", REF), ("v5", V5)] + [(k, f) for k, _, f, _, _ in ATT] + [(k + "_var", v[1]) for k, _, _, v, _ in ATT if v] + [("template_clip", templ("B", TPC))])
T2 = dict(noise="noise level $(V/2.37\\,$mV$)^{0.13}$\n$\\delta$ per slice", step="core + step\n$\\delta$ per slice", copies="tone copies\n$\\delta$ per slice",
          template="undriven template + narrow pair\nno $\\delta$", tp_a="core + measured line, start A\n$\\gamma$ from 0.09 kHz, $\\delta$ per slice",
          tp_b="core + measured line, start B\n$\\gamma$ from 0.3 kHz, $\\delta$ per slice")                    # two-line titles of the summary figures
if TPS:
    T2["step"] = "core + step (analytic edge)\n$\\delta$ per slice"


def pdev(r, sig):
    """misfit per pair of bins (d2fit.nll, Whittle part) and the pair indices"""
    mu = r["N"] + r["floor"] + sig; u = r["use"]; i = np.where(u)[0]; i = i[:len(i) // 2 * 2].reshape(-1, 2); i = i[i[:, 1] - i[:, 0] == 1]
    Pm, mm, vm = r["P"][i].mean(1), np.maximum(mu[i].mean(1), 1e-6), r["var"][i].mean(1) / 2
    return mm ** 2 / vm * (np.log(mm / Pm) + Pm / mm - 1), i


def regions(r, sig, w):
    """misfit per pair and model/data signal area by region; misfit in the side-peak windows (a bin within 1 kHz of +-w) and elsewhere"""
    dev, i = pdev(r, sig); xp = x[i].mean(1); sd = DF.inp(r, r["P"]); q = dict(misfit=float(dev.mean()))
    for lab, a, b in REG:
        kk = r["use"] & (x > a) & (x < b); q[lab] = dict(misfit=float(dev[(xp > a) & (xp < b)].mean()), ratio=float(sig[kk].sum() / sd[kk].sum()))
    if w:
        k = ((np.abs(x[i] - w) < 1) | (np.abs(x[i] + w) < 1)).any(1)
        q.update(peaks=float(dev[k].mean()), rest=float(dev[~k].mean()), peaks_sum=float(dev[k].sum()), peaks_n=int(k.sum()), rest_sum=float(dev[~k].sum()), rest_n=int((~k).sum()))
    return q


def heights(r, w, sig):
    """strong / weak side-peak height, model / data: maxima over the unmasked bins within 1 kHz of +-w (data: 3-bin mean), as copies_plot"""
    y = DF.inp(r, r["P"]); u = r["use"]; ys = np.convolve(np.where(u, y, np.nan), np.ones(3) / 3, "same"); out = []
    for lo, hi in ((w - 1, w + 1), (-w - 1, -w + 1)):
        k = (x > lo) & (x < hi) & u; out.append(float(np.max(sig[k]) / np.nanmax(ys[k])))
    return out


res = []
for r in R:
    uv = r["drives"][0]; w = Wp.get(round(r["V"], 3)); o = dict(label=r["label"], V=r["V"], uV=uv, fitted=uv in FIT, w=w, regions={}, strong={}, weak={}, delta={}, **(dict(q={}) if TPS else {}))
    for k, f in CUR.items():
        s = f(r); q = regions(r, s, w); o["regions"][k] = q; o["delta"][k] = f.delta(r); o["q"].update({k: f.q(r)} if f.q else {}) if TPS else None
        assert abs(q["misfit"] - f.misfit(r)) < 1e-6 * max(1, q["misfit"]), (k, uv, q["misfit"], f.misfit(r))   # same misfit as stored
        if w:
            o["strong"][k], o["weak"][k] = heights(r, w, s)
    res.append(o)
FITS = dict(ref="all_TDflatd", v5="all_TDflat7", step="all_TDflatd_step_a", tp_a="all_TDflatd_tp_a", tp_b="all_TDflatd_tp_b") if TPS else \
    dict(ref="all_TDflatd", v5="all_TDflat7", noise="all_TDnflatd", noise_var="all_TDnflat7", step="all_TDflatd_step_a", copies="all_TDflatd_cp_a")
json.dump(dict(fits=dict(FITS, template="template_low_all B", template_var="template_low_all A", template_clip="template_low_all_clip B"), rows=res),
          open(os.path.join(OUT, "attempts.json"), "w"), indent=1, default=float)

# tables: misfit by group of slices; misfit by region; areas and heights (seven fitted slices)
G = [("fit", lambda o: o["fitted"]), ("tracked", lambda o: o["w"] is not None), ("low", lambda o: o["w"] is None), ("all", lambda o: True)]
mean = lambda k, g, key="misfit": float(np.mean([o["regions"][k][key] for o in res if g(o)]))
pool = lambda k, g, key: sum(o["regions"][k][key + "_sum"] for o in res if g(o)) / sum(o["regions"][k][key + "_n"] for o in res if g(o))   # pairs pooled (dfree_fit)
ROWS = [("v5", "v5: stochastic, common $\\delta$", "common", "$\\delta,k_1,\\gamma,c,A_T$", "flat bg"),
        ("ref", "reference: stochastic, $\\delta$ per slice", "per slice", "$k_1,\\gamma,c,A_T$", "$\\delta$, flat bg"),
        ("noise_var", "noise level, common $\\delta$", "common", "$\\delta,k_1,\\gamma,c,A_T,p$", "flat bg"),
        ("noise", "noise level, $\\delta$ per slice", "per slice", "$k_1,\\gamma,c,A_T,p$ (kept)", "$\\delta$, flat bg"),
        ("step", "core + step", "per slice", "$k_1,\\gamma,c,A_T$", "$\\delta,q$, flat bg"),
        ("copies", "tone copies", "per slice", "$k_1,\\gamma,c,A_T,e_{15}$", "$\\delta$, flat bg"),
        ("template_var", "template alone", "none", "none", "$a,b,e,c_0$"),
        ("template", "template + narrow pair", "none", "none", "$a,b,e,c_0,c_\\pm,\\Gamma_n$"),
        ("template_clip", "template + narrow pair, line clipped at 0", "none", "none", "as above")]
if TPS:
    ROWS = ROWS[1:2] + [ROWS[4], ("tp_a", "core + measured line, start A ($\\gamma$ from 0.09\\,kHz)", "per slice", "$k_1,\\gamma,c,A_T$", "$\\delta,q$, flat bg"),
                        ("tp_b", "core + measured line, start B ($\\gamma$ from 0.3\\,kHz)", "per slice", "$k_1,\\gamma,c,A_T$", "$\\delta,q$, flat bg")] + ROWS[6:]
    ROWS[1] = ("step", "core + step (analytic edge)") + ROWS[1][2:]
with open(os.path.join(OUT, "attempts_table1.tex"), "w") as fh:
    for k, nm, d, sh, ps in ROWS:
        fh.write("%s & %s & %s & %s & " % (nm, d, sh, ps) + " & ".join("%.2f" % mean(k, g) for _, g in G) + " \\\\\n")
rg = lambda v, f: (f + "--" + f) % (min(v), max(v))
with open(os.path.join(OUT, "attempts_table2.tex"), "w") as fh:
    for gn, g in G[:2]:
        fh.write("\\midrule\n\\multicolumn{8}{l}{\\emph{%s}}\\\\\n" % ("the seven fitted slices (0.55--5.9\\,mV)" if gn == "fit" else "the 18 slices with a tracked side peak (0.319--8.5\\,mV)"))
        for k, nm, *_ in ROWS:
            fh.write("%s & %.2f & " % (nm, mean(k, g)) + " & ".join("%.2f" % np.mean([o["regions"][k][l]["misfit"] for o in res if g(o)]) for l, _, _ in REG)
                     + " & %.1f & %.2f \\\\\n" % (pool(k, g, "peaks"), pool(k, g, "rest")))
with open(os.path.join(OUT, "attempts_table3.tex"), "w") as fh:
    for k, nm, *_ in ROWS:
        Q = [o for o in res if o["fitted"]]
        fh.write("%s & " % nm + " & ".join(rg([o["regions"][k][l]["ratio"] for o in Q], "%.2f") for l, _, _ in REG)
                 + " & %s & %s \\\\\n" % (rg([o["strong"][k] for o in Q], "%.2f"), rg([o["weak"][k] for o in Q], "%.2f")))
for k, nm, *_ in ROWS:
    print("%-44s misfit fitted %.2f  tracked %.2f  low %.2f  all %.2f" % (nm, *[mean(k, g) for _, g in G]))
if TPS:                                                                                              # shared parameters, core share, misfit (fitted slices)
    with open(os.path.join(OUT, "attempts_table4.tex"), "w") as fh:
        for k, nm, *_ in ROWS[:4]:
            p, Q = CUR[k].params, [o for o in res if o["fitted"]]
            fh.write("%s & %.2f & %.3f & %.3f & %.1f & %s & %.2f \\\\\n" % (nm, p["k1"], p["gamma"], p["c"], p["A_T"],
                     rg([o["q"][k] for o in Q], "%.2f") if k in Q[0]["q"] else "--", mean(k, G[0][1])))
            print("%-44s k1 %.3f gamma %.4f c %.4f A_T %.1f" % (nm, p["k1"], p["gamma"], p["c"], p["A_T"]))


def pages(kind, npg):
    """one row per slice, one column per attempt; kind full: -15...30 kHz, zoom: the side peaks (-w-2...2w+2, else -6...8 kHz)"""
    for pg, idx in enumerate(np.array_split(np.arange(len(R)), npg), 1):
        Hf = (2.05 if kind == "full" else 1.55) * len(idx) + 1.4; fig, ax = plt.subplots(len(idx), 4, figsize=(15, Hf), squeeze=False)
        for j, i in enumerate(idx):
            r, o = R[i], res[i]; y = DF.inp(r, r["P"]); w = o["w"]
            lo, hi = (-15, 30) if kind == "full" else (max(-w - 2, -15), min(2 * w + 2, 30)) if w else (-6, 8)
            kk = (x > lo) & (x < hi); m = lambda v: np.where(r["use"], v, np.nan)[kk]; yl = (0.3, 2 * max(y[kk & ~tw].max(), 3))
            for c, (k, ti, f, _, _) in enumerate(ATT):
                a = ax[j, c]; a.semilogy(x[kk], np.maximum(y[kk], 0.05), color=CD, lw=0.5)
                a.semilogy(x[kk], m(REF(r)), color=CR, lw=1.0); a.semilogy(x[kk], m(f(r)), color=CA, lw=1.1)
                if TPS and f.parts:
                    a.semilogy(x[kk], m(f.parts(r)[1]), color=CA, lw=0.9, ls=":")
                for l0, h0 in IV + [(-0.7, 0.7)]:
                    if h0 > lo and l0 < hi:
                        a.axvspan(l0, h0, color="0.9", lw=0, zorder=0)
                a.set(xlim=(lo, hi), ylim=yl); a.tick_params(labelsize=8); a.xaxis.set_major_locator(plt.MaxNLocator(7, steps=[1, 2, 5, 10], prune="both"))
                d = o["delta"][k]; dr = o["delta"]["ref"]
                if c == 0:
                    a.set_ylabel("%s%s" % (o["label"], ", fitted" if o["fitted"] else ""), fontsize=8.5, fontweight="bold" if o["fitted"] else "normal")
                a.text(0.985, 0.04, "misfit %.1f (ref %.1f)" % (o["regions"][k]["misfit"], o["regions"]["ref"]["misfit"]) + (
                    "\n$\\delta$ %.2f (ref %.2f) kHz" % (d, dr) if d is not None and kind == "full" else "") + (
                    ", q %.2f" % o["q"][k] if k in o.get("q", {}) and kind == "full" else ""), transform=a.transAxes, fontsize=8, ha="right", va="bottom")
                if j == 0:
                    a.set_title(ti, fontsize=9.5)
                if c:
                    a.tick_params(labelleft=False)
        H = [plt.Line2D([], [], color=CD, lw=1, label="data"), plt.Line2D([], [], color=CR, lw=1.2, label="reference: stochastic, $\\delta$ per slice"),
             plt.Line2D([], [], color=CA, lw=1.2, label="the attempt named above the column"), plt.Rectangle((0, 0), 1, 1, color="0.9", label="masked (tone, fixed lines)")]
        H = H[:3] + [plt.Line2D([], [], color=CA, lw=0.9, ls=":", label="its inherited part, (1-q) of the weight")] + H[3:] if TPS else H
        fig.legend(handles=H, loc="upper center", bbox_to_anchor=(0.5, 1 - 0.3 / Hf), ncol=len(H), fontsize=9, frameon=False)
        fig.supxlabel("offset from the drive frequency (kHz)" + ("" if kind == "full" else ", zoom on the side peaks"), fontsize=9.5)
        fig.supylabel("signal (fW/Hz); row: drive of the slice", fontsize=9.5)
        fig.suptitle("#1, %s: every slice, same y-limits in a row; text: misfit per bin of the attempt (of the reference)%s   [%d/%d]" % (
            TL, "" if kind == "full" else " (whole slice)", pg, npg), fontsize=10, y=1 - 0.1 / Hf)
        fig.subplots_adjust(left=0.065, right=0.995, wspace=0.035, hspace=0.3, top=1 - 0.95 / Hf, bottom=0.5 / Hf); fig.savefig(os.path.join(OUT, "attempts_%s_p%d.png" % (kind, pg)), dpi=100); plt.close(fig)


pages("full", 10); pages("zoom", 7)
V = np.array([o["V"] for o in res]); TR = np.array([o["w"] is not None for o in res]); FT = np.array([o["fitted"] for o in res])
fig, ax = plt.subplots(3, 4, figsize=(10.5, 8.8), sharex=True, sharey="row")
for c, (k, ti, f, var, sl) in enumerate(ATT):
    for rw, (key, sel) in enumerate((("misfit", np.ones(len(res), bool)), ("strong", TR), ("weak", TR))):
        a = ax[rw, c]; g = lambda kk: [o["regions"][kk]["misfit"] if key == "misfit" else o[key][kk] for o in np.array(res)[sel]]
        a.axvspan(0.552, 5.907, color="0.94", lw=0, zorder=0)
        a.plot(V[sel], g("ref"), "o-", color=CR, ms=3.5, lw=1.1, label="reference ($\\delta$ per slice)")
        a.plot(V[sel], g(k), "o-", color=CA, ms=3.5, lw=1.2, label=sl + (", $\\delta$ per slice" if k == "noise" else ""))
        if var:
            a.plot(V[sel], g(k + "_var"), "s--", color=CA, ms=3, mfc="white", lw=0.9, label=var[0])
        if k == "noise":
            a.plot(V[sel], g("v5"), "s--", color=CR, ms=3, mfc="white", lw=0.9, label="reference, common $\\delta$ (v5)")
        a.set(xscale="log", yscale="log"); a.grid(alpha=0.3); a.tick_params(labelsize=9)
        if rw:
            tk = [0.1, 0.15, 0.2, 0.3, 0.5, 0.7, 1, 1.5, 2]; a.axhline(1, color="0.4", lw=0.8); a.set_yticks(tk); a.set_yticklabels(["%g" % t for t in tk]); a.minorticks_off()
        if rw == 0:
            a.set_title(T2[k], fontsize=10); a.legend(fontsize=8, loc="lower left" if k == "noise" else "upper left")
for rw, yl in enumerate(("misfit per bin (0.5 = noise only)", "strong side peak: model / data", "weak side peak: model / data")):
    ax[rw, 0].set_ylabel(yl, fontsize=10)
for a in ax[-1]:
    a.set_xlabel("drive (mV)", fontsize=10)
fig.suptitle("#1, %s: misfit per slice (37 slices), side-peak heights (18 tracked slices); shaded: the seven fitted slices" % TL, fontsize=10.5)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "attempts_summary.png"), dpi=110); plt.close(fig)
NR = 2 if TPS else 1; fig, AX = plt.subplots(NR, 3, figsize=(10.5, 3.9 * NR), sharey="row", squeeze=False); ax = AX[0]
for a, (k, ti, f, var, sl) in zip(AX[-1] if TPS else [], ATT[:3]):                                   # tpl: core share q per slice
    a.axvspan(0.552, 5.907, color="0.94", lw=0, zorder=0); a.plot(V, [o["q"][k] for o in res], "o-", color=CA, ms=3.5, lw=1.2, label=sl)
    a.set(xscale="log", ylim=(0, 1.02)); a.set_xlabel("drive (mV)", fontsize=10); a.grid(alpha=0.3); a.legend(fontsize=8); a.tick_params(labelsize=9)
if TPS:
    AX[1, 0].set_ylabel("core share q of the incoherent weight", fontsize=10)
for a, (k, ti, f, var, sl) in zip(ax, ATT[:3]):
    a.axvspan(0.552, 5.907, color="0.94", lw=0, zorder=0)
    a.plot(V, [o["delta"]["ref"] for o in res], "o-", color=CR, ms=3.5, lw=1.1, label="reference")
    a.plot(V, [o["delta"][k] for o in res], "o-", color=CA, ms=3.5, lw=1.2, label=sl)
    if var:
        a.axhline(res[0]["delta"][k + "_var"], color=CA, ls="--", lw=0.9, label="noise level, common $\\delta$")
        a.axhline(res[0]["delta"]["v5"], color=CR, ls="--", lw=0.9, label="reference, common $\\delta$ (v5)")
    a.set(xscale="log", title=T2[k]); a.set_xlabel("drive (mV)", fontsize=10); a.title.set_fontsize(10); a.grid(alpha=0.3); a.legend(fontsize=8); a.tick_params(labelsize=9)
ax[0].set_ylabel("detuning $\\delta$ (kHz)", fontsize=10)
fig.suptitle("#1, %s: detuning per slice of the stochastic fits%s; shaded: the seven fitted slices" % (TL, " and the core share" if TPS else ""), fontsize=10.5)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "attempts_delta.png"), dpi=110); plt.close(fig); print("saved")
