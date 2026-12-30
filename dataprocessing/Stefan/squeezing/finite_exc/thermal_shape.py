"""#1 (baseline): is the undriven thermal line shape carried over to the strong sideband? Template fit per slice (no simulation):
mu = N + floor + c0 + PED + a UL(x - xs) + b UL(-x - xs) [+ c+ L(x - w) + c- L(x + w)], U the measured undriven signal (mean of the rows
10-30 uV, measured minutes before the ladder; alternative: run 1185, 15 h later), PED its broad pedestal (symmetric about the drive, from the
line-free negative side, 41-bin mean; kept in place), UL = U - PED from 3 kHz below U's peak on (the line), xs putting UL's peak on the tracked strong side peak w
(+-0.3 kHz free), b the mirror image for the weak side, L a narrow Lorentzian pair (half width free 0.15-0.8 kHz). Whittle likelihood of
the fits (pairs of 70.4-Hz bins, d2fit), window -15...30 kHz, tone and fixed lines masked; misfit and model/data area by region as
step_plot.py. Test 2: tail shape beyond the strong peak, the signal at w + 5, 10, 20 kHz relative to w + 2 kHz, in the data, in U (from
its peak) and in the plain stochastic fit. HANDOFF_thermal_shape_inherited.md, memo memos/misfit/thermal_shape.
all: every slice; a slice without a tracked peak gets the template position free (+-4.5 kHz about the template's own peak, start from a
weighted least-squares scan), each of the rows 10-30 uV a leave-one-out template (U=low); -> template_<U>_all.json with the model curves, no figures.
clip (with all): the line UL clipped at 0 (U - PED is negative 1.9-3 kHz below the peak, PED containing the line's own edge) -> template_<U>_all_clip.json.
usage: python thermal_shape.py [U=low|1185] [replot: figures from the saved json] [all] -> out_v1/thermal_shape/template_<U>.json, template_<U>_p1-3.png, template_<U>_summary.png"""
import os, sys, json, math, datetime, numpy as np
OPT = dict(a.split("=", 1) for a in sys.argv[1:] if "=" in a); UT = OPT.get("U", "low"); REPLOT, ALLS, CLIP = "replot" in sys.argv, "all" in sys.argv[1:], "clip" in sys.argv[1:]
assert ALLS or not CLIP, "clip only with all"
sys.argv = ["dfree_fit.py", "look"]
import dfree_fit as D
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import minimize
DF, FD, T = D.DF, D.FD, D.T
OD = os.path.join(D.OUT, "thermal_shape"); os.makedirs(OD, exist_ok=True)
REG = [("weak side", -15, -0.7), ("0.7-10", 0.7, 10), ("10-20", 10, 20), ("20-30", 20, 30)]
ctx = T.prepare(); x, bw, use, tw, R, IV = ctx; D.CTX = ctx; XT = D.tracked(R)
DAY = datetime.datetime.fromtimestamp(FD.ladder()[0]["t_start"]).strftime("%Y-%m-%d")
TL = next("fridge %.0f mK" % (1e3 * float(l.split()[2])) for l in open(os.path.join(FD.HERE, *[".."] * 4, "minmaxtemp_triton2_CD12_B5_F4.txt")) if l.split()[0] == DAY)
if UT == "1185":                                   # run 1185 on the ladder's grid (fe_data cache), minus background and its far level
    C1 = np.load(os.path.join(FD.INP, "cache_1.npz")); U0 = C1["und"] - C1["N"]; U0 = U0 - np.median(U0[(np.abs(x) > 90) & (np.abs(x) < 110)])
else:
    U0 = np.mean([DF.inp(r, r["P"]) for r in R if r["drives"][0] <= 30], 0)
cen = np.abs(x) < 0.15
sm = lambda y, n: np.convolve(y, np.ones(n) / n, "same")


def templ(U0):
    """template from a measured undriven signal: peak position XP, smoothed U, pedestal PED (symmetric about the drive, from the line-free
    side), the line alone UL (from 3 kHz below the peak on) and its whole area AL (fW/Hz kHz, the scale of a)"""
    U0 = np.where(cen, np.interp(x, x[~cen], U0[~cen]), U0)
    XP = float(x[np.argmax(np.where(np.abs(x) < 5, sm(U0, 3), -np.inf))])
    U = np.where(np.abs(x - XP) < 2, sm(U0, 3), sm(U0, 9)); U[np.abs(x) > 100] = 0.0
    PED = np.interp(-np.abs(x), x, sm(U0, 41)); PED[np.abs(x) > 100] = 0.0
    UL = np.where(x > XP - 3, U - PED, 0.0); UL[np.abs(x) > 100] = 0.0; UL = np.maximum(UL, 0.0) if CLIP else UL
    return XP, U, PED, UL, float(UL.sum() * bw / 1e3)


TFULL = XP, U, PED, UL, AL = templ(U0)
AP = dict(json.load(open(os.path.join(D.OUT, "all_TDflatd.json")))); RP = {o["uV"]: o for o in AP["rows"]}


def lor(x0, hw):
    return hw / math.pi / ((x - x0) ** 2 + hw ** 2)


def model(r, th, w, narrow):
    ex = lambda v: math.exp(min(max(v, -30.0), 30.0)); a, b, e, c0 = ex(th[0]), ex(th[1]), th[2], th[3]; xs = w - XP + e
    s = a * np.interp(x - xs, x, UL) + b * np.interp(-x - xs, x, UL) + c0 + PED
    if narrow:
        hw = ex(th[6]); s = s + ex(th[4]) * lor(w + e, hw) + ex(th[5]) * lor(-w - e, hw)
    return r["N"] + r["floor"] + s


def whittle(r, mu):
    u = r["use"]; Pm, mm, vm = DF.pairs(r["P"], u), np.maximum(DF.pairs(mu, u), 1e-6), DF.pairs(r["var"], u) / 2
    return float(np.sum(mm ** 2 / vm * (np.log(mm / Pm) + Pm / mm - 1))), len(Pm)


def fit(r, w, narrow, emax=0.3, e0=0.0):
    f = lambda th: whittle(r, model(r, th, w, narrow))[0] + (1e4 * (abs(th[2]) - emax) ** 2 if abs(th[2]) > emax else 0) + \
        (1e4 * ((min(th[6], 5.0) - math.log(0.8)) ** 2 + (max(math.log(0.15) - th[6], 0)) ** 2) if narrow and not math.log(0.15) <= th[6] <= math.log(0.8) else 0)
    best = None
    for a0 in (0.5, 1.0, 2.0):
        th0 = [math.log(a0), math.log(0.05), e0, 0.0] + ([math.log(5.0), math.log(1.0), math.log(0.35)] if narrow else [])
        o = minimize(f, th0, method="Nelder-Mead", options=dict(maxiter=4000, maxfev=8000, xatol=1e-4, fatol=0.05))
        o = minimize(f, o.x, method="Nelder-Mead", options=dict(maxiter=4000, maxfev=8000, xatol=1e-4, fatol=0.01))
        best = o if best is None or o.fun < best.fun else best
    return best.x


def escan(r, w):
    """start shift e for a slice without a tracked peak: weighted least squares of c0 + a UL(x - xs) + b UL(-x - xs) (a, b >= 0) on a
    0.05 kHz grid of e in -4...4 kHz"""
    u = r["use"]; y = (r["P"] - r["N"] - r["floor"] - PED)[u]; sw = 1 / np.sqrt(r["var"][u]); best = (np.inf, 0.0)
    for e in np.arange(-4, 4.001, 0.05):
        xs = w - XP + e; B = np.stack([np.interp(x - xs, x, UL), np.interp(-x - xs, x, UL), np.ones_like(x)], 1)[u]
        c = np.linalg.lstsq(B * sw[:, None], y * sw, rcond=None)[0]
        if c[0] < 0 or c[1] < 0:
            k = [i for i in range(3) if i == 2 or c[i] >= 0]; c = np.zeros(3); c[k] = np.linalg.lstsq(B[:, k] * sw[:, None], y * sw, rcond=None)[0]
        best = min(best, (float(np.sum(((B @ c - y) * sw) ** 2)), float(e)))
    return best[1]


def regions(r, mu):
    u = r["use"]; i = np.where(u)[0]; i = i[:len(i) // 2 * 2].reshape(-1, 2); i = i[i[:, 1] - i[:, 0] == 1]
    Pm, mm, vm = r["P"][i].mean(1), np.maximum(mu[i].mean(1), 1e-6), r["var"][i].mean(1) / 2; dev = mm ** 2 / vm * (np.log(mm / Pm) + Pm / mm - 1)
    xp = x[i].mean(1); sd, smod = DF.inp(r, r["P"]), DF.inp(r, mu); q = dict(misfit=float(dev.mean()))
    for lab, lo, hi in REG:
        k = u & (x > lo) & (x < hi); q[lab] = dict(misfit=float(dev[(xp > lo) & (xp < hi)].mean()), ratio=float(smod[k].sum() / sd[k].sum()))
    return q


XW = (x > -15.5) & (x < 30.5)                                                    # stored model curves (all)
UM = (np.abs(x) >= 0.7) & ~np.any([(x > a_ - 0.5) & (x < b_ + 0.5) for a_, b_ in IV], 0)   # bins >= 0.5 kHz from the tone and fixed lines


def tail(y, w):
    """tail shape beyond the strong peak: y at w + 5, 10, 20 kHz relative to y at w + 2 kHz (medians of the bins UM within +-1 kHz, or +-2 kHz
    if fewer than 5 there)"""
    def lv(c):
        k = (np.abs(x - c) < 1.0) & UM
        return float(np.median(y[k if k.sum() >= 5 else (np.abs(x - c) < 2.0) & UM]))
    b0 = lv(w + 2); return [lv(w + d) / b0 for d in (5, 10, 20)]


plain = lambda r: DF.mu_of(AP["params"], r, np.array(RP[r["drives"][0]]["S"]), x)
pmode = lambda r: AP["params"]["A_T"] * 1e3 * np.array(RP[r["drives"][0]]["S"])          # the stochastic model's mode part (no flat level)
res = dict(template=UT, x_peak=XP, tail_U=tail(UL, XP), area_L=AL, rows=[])
print("template %s: peak at %+.2f kHz, line area %.1f fW/Hz kHz (pedestal %.2f fW/Hz at -5..-10 kHz); tail of the line at +5/10/20 kHz rel. +2: %s" % (
      UT, XP, AL, float(np.mean(PED[(x > -10) & (x < -5)])), " ".join("%.2f" % v for v in res["tail_U"])))
for j, r in enumerate([] if REPLOT else R):
    w = XT.get(j); free = w is None; loo = ALLS and UT == "low" and r["drives"][0] <= 30
    if free and not ALLS:
        continue
    if loo:                                        # leave-one-out template for the rows it is made of
        XP, U, PED, UL, AL = templ(np.mean([DF.inp(q, q["P"]) for q in R if q["drives"][0] <= 30 and q is not r], 0))
    w = XP if free else w; e0 = escan(r, w) if free else 0.0
    o = dict(label=r["label"], V=r["V"], uV=r["drives"][0], fitted=r["drives"][0] in D.FIT, w=w, tail_data=tail(DF.inp(r, r["P"]) - PED, w), tail_plain=tail(pmode(r), w),
             **(dict(tracked=not free, loo=loo, e_scan=e0) if ALLS else {}))
    for nm, nar in (("A", False), ("B", True)):
        th = fit(r, w, nar, emax=4.5 if free else 0.3, e0=e0); mu = model(r, th, w, nar); L, nb = whittle(r, mu)
        o[nm] = dict(th=th.tolist(), a=math.exp(th[0]), b=math.exp(th[1]), e=th[2], misfit=L / nb, regions=regions(r, mu),
                     **(dict(cp=math.exp(th[4]), cm=math.exp(th[5]), hw=math.exp(th[6])) if nar else {}), **(dict(sig=DF.inp(r, mu)[XW].tolist()) if ALLS else {}))
    o["plain"] = dict(misfit=RP[r["drives"][0]]["misfit"], regions=regions(r, plain(r)))
    res["rows"].append(o)
    nf = o["B"]["cp"] / (o["B"]["cp"] + o["B"]["a"] * AL); o["B"]["narrow_frac"] = nf; o["B"]["q"] = o["B"]["cp"] / AL; o["B"]["h"] = o["B"]["a"] + o["B"]["cp"] / AL
    print("%-10s%s w %5.2f | misfit plain %5.1f  template %5.1f  +narrow %5.1f | a %.2f b %.3f | +narrow: a %.2f b %.3f narrow %.1f/%.1f (q %.2f) hw %.2f | tail data %s stoch %s" % (
        r["label"], "*" if o["fitted"] else " ", w, o["plain"]["misfit"], o["A"]["misfit"], o["B"]["misfit"], o["A"]["a"], o["A"]["b"], o["B"]["a"], o["B"]["b"],
        o["B"]["cp"], o["B"]["cm"], o["B"]["q"], o["B"]["hw"], " ".join("%.2f" % v for v in o["tail_data"]), " ".join("%.2f" % v for v in o["tail_plain"])), flush=True)
    if loo:
        XP, U, PED, UL, AL = TFULL
if ALLS:                                           # every slice: json with the model curves on XW, no figures
    json.dump(dict(res, xwin=[-15.5, 30.5]), open(os.path.join(OD, "template_%s_all%s.json" % (UT, "_clip" if CLIP else "")), "w"), default=float); sys.exit()
if REPLOT:                                         # figures from the saved fits; the tail shapes are recomputed
    res = json.load(open(os.path.join(OD, "template_%s.json" % UT))); res["tail_U"] = tail(UL, XP)
    for o in res["rows"]:
        r = next(q for q in R if q["drives"][0] == o["uV"]); o["tail_data"] = tail(DF.inp(r, r["P"]) - PED, o["w"]); o["tail_plain"] = tail(pmode(r), o["w"])
    json.dump(res, open(os.path.join(OD, "template_%s.json" % UT), "w"), indent=1, default=float)
    print("tail of the line (template) %s; data / stochastic per slice:" % " ".join("%.2f" % v for v in res["tail_U"]))
    for o in res["rows"]:
        print("  %.3f  %s / %s" % (o["V"], " ".join("%.2f" % v for v in o["tail_data"]), " ".join("%.2f" % v for v in o["tail_plain"])))
else:
    json.dump(res, open(os.path.join(OD, "template_%s.json" % UT), "w"), indent=1, default=float)
RW = res["rows"]; pages = np.array_split(np.arange(len(RW)), 3)
for pg, idx in enumerate(pages, 1):
    fig, ax = plt.subplots(len(idx), 1, figsize=(13, 2.3 * len(idx)), squeeze=False); ax = ax[:, 0]
    for k, i in enumerate(idx):
        o = RW[i]; r = next(q for q in R if q["drives"][0] == o["uV"]); y = DF.inp(r, r["P"]); kk = (x > -15) & (x < 30); m = lambda v: np.where(r["use"], v, np.nan)[kk]
        ax[k].semilogy(x[kk], np.maximum(y[kk], 0.05), color="k", lw=0.6)
        ax[k].semilogy(x[kk], m(DF.inp(r, plain(r))), color="C3", lw=1.0)
        for nm, cl in (("A", "C0"), ("B", "C2")):
            ax[k].semilogy(x[kk], m(DF.inp(r, model(r, np.array(o[nm]["th"]), o["w"], nm == "B"))), color=cl, lw=1.1)
        for l0, h0 in IV + [(-0.7, 0.7)]:
            if -15 < h0 and l0 < 30:
                ax[k].axvspan(l0, h0, color="0.9", lw=0, zorder=0)
        ax[k].set(xlim=(-15, 30), ylim=(0.3, 2 * max(y[kk & ~tw].max(), 3)))
        ax[k].text(0.01, 0.82, "%s%s   misfit stochastic %.1f / template %.1f / template + narrow pair %.1f" % (o["label"], " (fitted in the stochastic fits)" if o["fitted"] else "",
                   o["plain"]["misfit"], o["A"]["misfit"], o["B"]["misfit"]), transform=ax[k].transAxes, fontsize=8.5, fontweight="bold" if o["fitted"] else "normal")
    H = [plt.Line2D([], [], color=c, lw=1, label=l) for c, l in (("k", "data"), ("C3", "stochastic, $\\delta$ per slice"), ("C0", "undriven line at +-w_j (+ pedestal in place)"),
                                                                 ("C2", "template + narrow Lorentzian pair"))]
    fig.legend(handles=H, loc="upper center", bbox_to_anchor=(0.5, 0.985), ncol=4, fontsize=9, frameon=False)
    ax[-1].set_xlabel("offset from drive frequency (kHz)"); fig.supylabel("signal (fW/Hz)")
    fig.suptitle("#1, %s: template fit, U = %s   [%d/%d]" % (TL, "mean of the rows 10-30 uV" if UT == "low" else "run 1185", pg, len(pages)), fontsize=10, y=0.997)
    fig.tight_layout(rect=(0, 0, 1, 0.965)); fig.savefig(os.path.join(OD, "template_%s_p%d.png" % (UT, pg)), dpi=100); plt.close(fig)
V = np.array([o["V"] for o in RW]); fig, ax = plt.subplots(1, 3, figsize=(18, 5))
for key, cl, lab in (("plain", "C3", "stochastic"), ("A", "C0", "template"), ("B", "C2", "template + narrow pair")):
    ax[0].plot(V, [o[key]["misfit"] for o in RW], "o-", color=cl, ms=4, label=lab)
ax[1].plot(V, [o["A"]["a"] for o in RW], "o-", color="C0", ms=4, label="a (strong, template)"); ax[1].plot(V, [o["A"]["b"] for o in RW], "s-", color="C0", ms=4, mfc="none", label="b (weak, template)")
ax[1].plot(V, [o["B"]["a"] for o in RW], "o-", color="C2", ms=4, label="a (+ narrow pair)"); ax[1].plot(V, [o["B"]["q"] for o in RW], "D-", color="C2", ms=4, mfc="none",
                                                                                         label="narrow pair q = c+ / line area (+ narrow pair)")
for f, mk, nm in ((0, "o", "w+5"), (1, "s", "w+10"), (2, "^", "w+20")):
    ax[2].plot(V, [o["tail_data"][f] for o in RW], mk + "-", color="k", ms=4, label="data, %s kHz" % nm)
    ax[2].plot(V, [o["tail_plain"][f] for o in RW], mk + "--", color="C3", ms=4, mfc="none", label="stochastic, %s kHz" % nm)
    ax[2].axhline(res["tail_U"][f], color="C0", ls=":", lw=1)
for a, t, yl in zip(ax, ("misfit per slice", "template amplitudes", "tail beyond the strong peak (dotted: template)"),
                    ("misfit per bin", "amplitude (x undriven line) / share", "level relative to w + 2 kHz")):
    a.set(xscale="log", xlabel="drive (mV)", ylabel=yl, title=t); a.grid(alpha=0.3); a.legend(fontsize=7)
ax[0].set_yscale("log"); ax[1].set_yscale("log"); ax[1].set_ylim(3e-3, 3)
fig.suptitle("#1, %s: undriven template carried to the side peaks (slices with a tracked peak; U = %s)" % (TL, UT), fontsize=10)
fig.tight_layout(); fig.savefig(os.path.join(OD, "template_%s_summary.png" % UT), dpi=110); plt.close(fig); print("saved")
