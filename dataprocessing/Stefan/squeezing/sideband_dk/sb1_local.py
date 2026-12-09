"""Each sideband fitted on its own, in a local window, with the DK line of the formula memo (Eq. 1.5) on a flat background; variants
with a = 0 (Lorentzian) and with a smoothed step. Coordinate x = s (f - fF) - w0 (kHz, 'outward from the tone', s = +1 upper, -1 lower
sideband, w0 = tracked splitting). Spectra binned to ~70 Hz, fixed spurious lines (excl_kHz) left out.
Usage: python sb1_local.py [N] [plot] [g1] (N = dataset, default 1). Writes sbN_avg.png, sbN_rows.png, sbN_local.json here.
g1: one width G for all rows and both sidebands (joint chi2 minimum of DK + step) -> sbNg_rows.png, sbNg_gamma.png, sbNg_local.json."""
import os, sys, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import sb_dk_fit as SB
N = ([a for a in sys.argv[1:] if a.isdigit()] or ["1"])[0]; LAB, WMAX = [l for l in SB.LABELS if l.split()[0] == N][0], 1.8
G1 = "g1" in sys.argv; TAG = "sb%s%s" % (N, "g" if G1 else "")
x, spec, drives, fF, gt, excl = SB.load70(LAB)
_, db, bg, ids, tid, _, _ = [d for d in SB.KF.DATASETS if d[0] == LAB][0]
x_th, y_th = SB.bin70(*[np.asarray(v) for v in SB.KF.cached(os.path.basename(db)[:-3], db, bg, ids, tid)[3:5]])
dth = (x_th - fF) * 1e3; y_th = y_th * 1e15
hd, rd = SB.rows_csv(LAB)
df = (x - fF) * 1e3
OK = np.ones_like(df, bool)
for a_, b_ in excl:
    OK &= ~((df > a_ - 0.3) & (df < b_ + 0.3))


def model(xx, x0, G, a, A, N0, P):
    z = (xx - x0) / G
    return N0 + P * (0.5 + np.arctan(z) / np.pi) + A / (G * 1e3) * SB.ev(SB.dk(float(a)), z)


VAR = {"L": dict(a=0, P=0), "D": dict(P=0), "LS": dict(a=0), "DS": {}}     # fixed parameters per variant
AG = np.round(np.arange(-1.5, 3.001, 0.05), 3)                                  # skew grid of the chi2 profile


def fit(xx, y, G=None, sk=("D", "DS")):
    G0 = 0.3; h = max(y.max() - np.percentile(y, 10), 1e-3); gf = {} if G is None else dict(G=G)
    p0 = dict(x0=float(np.clip(xx[np.argmax(y)], -0.55, 0.55)), G=G0, a=0.0, A=np.pi * h * G0 * 1e3, N0=np.percentile(y, 10), P=0.0)
    lo = dict(x0=-0.6, G=0.03, a=-3, A=0, N0=-np.inf, P=-np.inf); hi = dict(x0=0.6, G=2.0, a=3, A=np.inf, N0=np.inf, P=np.inf)
    names = list(p0); out = {}
    pl = curve_fit(lambda xx, x0, G, A, N0: model(xx, x0, G, 0, A, N0, 0), xx, y, p0=[p0[n] for n in ("x0", "G", "A", "N0")],
                   bounds=([-0.6, 0.03, 0, -np.inf], [0.6, 2.0, np.inf, np.inf]), maxfev=4000)[0]
    sg = np.maximum(model(xx, pl[0], pl[1], 0, pl[2], pl[3], 0), np.percentile(y, 10))    # noise of an averaged PSD ~ its level
    for v, fix in VAR.items():
        if "a" not in fix:                                                       # skewed variants: from the a scan below
            continue
        fix = {**fix, **gf}; free = [n for n in names if n not in fix]
        f = lambda xx, *q: model(xx, **{**fix, **dict(zip(free, q))})
        best = None
        for a0 in ([0.0] if "a" in fix else [-0.3, 0.0, 0.3]):
            start = [{**p0, "a": a0, **(out["L"]["p"] if "L" in out else {})}[n] for n in free]
            start = [s if n != "a" else a0 for s, n in zip(start, free)]
            try:
                p, cv = curve_fit(f, xx, y, p0=np.clip(start, [lo[n] for n in free], [hi[n] for n in free]), sigma=sg,
                                  bounds=([lo[n] for n in free], [hi[n] for n in free]), maxfev=4000)
            except (RuntimeError, ValueError):
                continue
            chi = float(np.sum(((y - f(xx, *p)) / sg) ** 2))
            if best is None or chi < best["chi2"]:
                e = np.sqrt(np.clip(np.diag(cv), 0, None))
                best = dict(p={**fix, **dict(zip(free, map(float, p)))}, e=dict(zip(free, map(float, e))), chi2=chi)
        out[v] = best
    dof = len(xx) - 5
    for v, ref in [(v, r) for v, r in (("D", "L"), ("DS", "LS")) if v in sk]:   # chi2 profile in a: other parameters refitted
        fix = {**VAR[v], **gf}; free = [n for n in names if n not in fix and n != "a"]; ch, ps = [], []
        for a in AG:
            f = lambda xx, *q: model(xx, a=a, **{**fix, **dict(zip(free, q))})
            try:
                p = curve_fit(f, xx, y, p0=np.clip([out[ref]["p"][n] for n in free], [lo[n] for n in free], [hi[n] for n in free]),
                              sigma=sg, bounds=([lo[n] for n in free], [hi[n] for n in free]), maxfev=4000)[0]
                ch.append(float(np.sum(((y - f(xx, *p)) / sg) ** 2))); ps.append({**fix, "a": float(a), **dict(zip(free, map(float, p)))})
            except (RuntimeError, ValueError):
                ch.append(np.inf); ps.append(None)
        ch = np.array(ch); i = int(np.argmin(ch)); ok = AG[ch <= ch[i] * (1 + 1 / dof)]           # delta chi2 = chi2_min / dof
        out[v] = dict(p=ps[i], e=dict(a=(ok.max() - ok.min()) / 2), a_lo=float(ok.min()), a_hi=float(ok.max()), chi2=float(ch[i]), prof=ch.tolist())
    for v in out:
        out[v]["rchi"] = out[v]["chi2"] / dof
    return out


def peak(p, xx):
    m = model(xx, **{**p, "N0": 0, "P": 0}); return xx[np.argmax(m)], m.max()


JS, PLOT = os.path.join(SB.HERE, "%s_local.json" % TAG), "plot" in sys.argv     # "plot": redraw from the saved fits
win, rows, GC, GX = [], [], None, {}
for q in ([] if PLOT else rd):
    if q["resolved_G"] != "1":
        continue
    k = int(np.where(drives == int(q["drive_uV"]))[0][0]); w0 = float(q["wsat_kHz"]); W = min(0.6 * w0, WMAX)
    if SB.hits_excl(w0, W, excl):
        print("%5.2f mV skipped: window overlaps a fixed spurious line" % (int(q["drive_uV"]) / 1e3)); continue
    y = spec[k] * 1e15; r = dict(V=int(q["drive_uV"]) / 1e3, w0=w0, W=W)
    for s, nm in ((1, "up"), (-1, "lo")):
        xx = s * df - w0; m = (np.abs(xx) < W) & OK; o = np.argsort(xx[m])
        xt = s * dth - w0; lev = lambda a, b: float(np.mean(y_th[(xt > a) & (xt < b)]))
        r[nm] = dict(x=xx[m][o].tolist(), y=y[m][o].tolist(), P_th=lev(0.5, W) - lev(-W, -0.5))   # P_th: undriven outer - inner level
    win.append(r)
XY = lambda r, nm: (np.array(r[nm]["x"]), np.array(r[nm]["y"]))
if G1 and win:                                    # one width: joint chi2 over all windows, DK + step; Lorentzian + step (strong) for sb1_qjitter
    GG, GL = np.round(np.arange(0.10, 0.401, 0.01), 3), np.round(np.arange(0.25, 0.451, 0.005), 3)
    CH = np.array([print("G %.2f" % G, flush=True) or [[fit(*XY(r, nm), G, ("DS",))["DS"]["chi2"] for nm in ("up", "lo")] for r in win] for G in GG])
    CL = np.array([[fit(*XY(r, "up"), G, ())["LS"]["chi2"] for r in win] for G in GL])
    GC = float(GG[np.argmin(CH.sum((1, 2)))]); GX = dict(Gc=GC, GG=GG, CH=CH, GL=GL, CL=CL, GLc=float(GL[np.argmin(CL.sum(1))]))
    print("one width: DK + step %.3f kHz (strong only %.3f, weak only %.3f); Lorentzian + step, strong %.3f kHz" % (
        GC, GG[np.argmin(CH[:, :, 0].sum(1))], GG[np.argmin(CH[:, :, 1].sum(1))], GX["GLc"]), flush=True)
for r in win:
    try:
        for nm in ("up", "lo"):
            r[nm]["fits"] = fit(*XY(r, nm), GC)
    except (RuntimeError, ValueError, TypeError) as e:
        print("%5.2f mV skipped: %s" % (r["V"], e), flush=True); continue
    rows.append(r); w0, W = r["w0"], r["W"]
    print("%5.2f mV w0 %5.2f W %.2f | " % (r["V"], w0, W) + " | ".join(
        "%s a %+.3f+-%.3f G %.3f D/L %.3f LS/L %.3f DS: a %+.3f P/h %+.3f" % (
            nm, r[nm]["fits"]["D"]["p"]["a"], r[nm]["fits"]["D"]["e"]["a"], r[nm]["fits"]["D"]["p"]["G"],
            r[nm]["fits"]["D"]["chi2"] / r[nm]["fits"]["L"]["chi2"], r[nm]["fits"]["LS"]["chi2"] / r[nm]["fits"]["L"]["chi2"],
            r[nm]["fits"]["DS"]["p"]["a"], r[nm]["fits"]["DS"]["p"]["P"] / peak(r[nm]["fits"]["L"]["p"], np.array(r[nm]["x"]))[1])
        for nm in ("up", "lo")), flush=True)

# ---- average over rows with the full window: shift each row to its Lorentzian centre, divide by its Lorentzian peak height ----
XG = np.linspace(-WMAX + 0.3, WMAX - 0.3, 121)
AV = {}
for nm in (() if PLOT or G1 else ("up", "lo")):
    st = []
    for r in rows:
        if r["W"] < WMAX:
            continue
        p = r[nm]["fits"]["LS"]["p"]; xx = np.array(r[nm]["x"]) - p["x0"]; h = peak(p, xx)[1]
        st.append(np.interp(XG, xx, np.array(r[nm]["y"]) / h, left=np.nan, right=np.nan))
    yav = np.nanmean(st, 0); AV[nm] = dict(y=yav.tolist(), n=len(st), fits=fit(XG, yav))
    print("average %s (%d rows): " % (nm, len(st)) + " ".join("%s a %+.3f+-%.3f chi/L %.3f" % (v, AV[nm]["fits"][v]["p"]["a"], AV[nm]["fits"][v]["e"].get("a", 0),
          AV[nm]["fits"][v]["chi2"] / AV[nm]["fits"]["L"]["chi2"]) for v in VAR))

if PLOT:
    D = json.load(open(JS)); rows, AV, XG = [r for r in D["rows"] if not SB.hits_excl(r["w0"], r["W"], excl)], D["avg"], np.array(D["xg"])
    GX = {k_: np.array(v_) if isinstance(v_, list) else v_ for k_, v_ in D.get("gx", {}).items()}; GC = GX.get("Gc")
T = "#%s, T = %s" % (LAB, SB.TMK[N])
if GX:
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 3.6)); CH = GX["CH"]; Fr = json.load(open(os.path.join(SB.HERE, "sb%s_local.json" % N)))["rows"]
    for nm, mk, c, lab in (("up", "o", "C3", "strong (upper)"), ("lo", "s", "C0", "weak (lower)")):
        ax[0].plot([r["V"] for r in Fr], [r[nm]["fits"]["DS"]["p"]["G"] * 1e3 for r in Fr], mk, color=c, mfc=c if nm == "up" else "none", label="free width, " + lab)
    ax[0].axhline(GC * 1e3, color="k", lw=1.2, label="one width for all")
    ax[0].set(xscale="log", xlabel="drive (mV)", ylabel=r"DK + step: width parameter $\Gamma$ (Hz)", ylim=(0, None), title=T); ax[0].legend(fontsize=7)
    for c, ls, lab in ((CH.sum((1, 2)), "k-", "DK + step, both sidebands"), (CH[:, :, 0].sum(1), "C3--", "strong sideband only"),
                       (CH[:, :, 1].sum(1), "C0--", "weak sideband only")):
        ax[1].plot(GX["GG"] * 1e3, c / c.min(), ls, lw=1.2, label=lab)
    ax[1].plot(GX["GL"] * 1e3, GX["CL"].sum(1) / GX["CL"].sum(1).min(), "C2:", lw=1.2, label="Lorentzian + step, strong")
    ax[1].axvline(GC * 1e3, color="0.5", lw=0.8); ax[1].axhline(1, color="0.8", lw=0.6, zorder=0)
    ax[1].set(xlabel=r"common $\Gamma$ (Hz)", ylabel="total misfit / its minimum", ylim=(0.95, 1.6), title=r"one width: $\Gamma=%.0f$ Hz" % (GC * 1e3))
    ax[1].legend(fontsize=7); fig.tight_layout(); fig.savefig(os.path.join(SB.HERE, "%s_gamma.png" % TAG), dpi=130); plt.close(fig)
fig, ax = plt.subplots(1, 2, figsize=(13, 4.2))
for a, nm, tt in (zip(ax, ("up", "lo"), ("upper (strong) sideband", "lower (weak) sideband")) if AV else ()):
    F = AV[nm]["fits"]
    a.plot(XG, AV[nm]["y"], color="0.4", lw=1.5, label="data, mean of %d rows" % AV[nm]["n"])
    a.plot(XG, model(XG, **F["L"]["p"]), ":", color="C0", lw=1.5, label="Lorentzian, flat background")
    a.plot(XG, model(XG, **F["D"]["p"]), "--", color="C1", lw=1.2, label="DK, flat background: $a=%+.2f$" % F["D"]["p"]["a"])
    a.plot(XG, model(XG, **F["LS"]["p"]), ":", color="C2", lw=1.5, label="Lorentzian + step: $P=%+.2f$" % F["LS"]["p"]["P"])
    a.plot(XG, model(XG, **F["DS"]["p"]), "-", color="C3", lw=1.3, label="DK + step: $a=%+.2f$, $P=%+.2f$" % (F["DS"]["p"]["a"], F["DS"]["p"]["P"]))
    a.plot(XG, model(XG, **{**F["DS"]["p"], "A": 0}), "-.", color="0.3", lw=1, label=r"its background $N_0+P\,s(x)$ (the step)")
    a.set(xlabel=r"outward from the tone, $x=s(f-f_F)-\omega_j$ (kHz)", ylabel="PSD / peak height", title="%s: %s" % (T, tt))
    a.legend(fontsize=8)
if AV:
    fig.tight_layout(); fig.savefig(os.path.join(SB.HERE, "sb%s_avg.png" % N), dpi=130)
plt.close(fig)

n = len(rows); fig, ax = plt.subplots((n + 1) // 2, 4, figsize=(15, 2.0 * ((n + 1) // 2)))
for i, r in enumerate(rows):
    for j, nm in enumerate(("up", "lo")):
        a = ax[i // 2, 2 * (i % 2) + j]; F = r[nm]["fits"]; xx = np.array(r[nm]["x"]); h = peak(F["DS" if GC else "LS"]["p"], xx)[1]
        a.plot(xx, np.array(r[nm]["y"]) / h, color="0.55", lw=0.8)
        a.plot(xx, model(xx, **F["D"]["p"]) / h, "--", color="C1", lw=1.0)
        a.plot(xx, model(xx, **F["DS"]["p"]) / h, color="C3", lw=1.1)
        a.set_title("%.2f mV %s: $a=%+.2f\\pm%.2f$, $P=%.1f$ fW/Hz" % (r["V"], "upper" if nm == "up" else "lower", F["DS"]["p"]["a"], F["DS"]["e"]["a"], F["DS"]["p"]["P"]), fontsize=8)
        a.tick_params(labelsize=7)
for a in ax.flat[2 * n:]:
    a.axis("off")
fig.suptitle("%s: each sideband fitted alone%s; grey data, red DK + step, orange dashed DK on a flat background; x outward from the tone (kHz), y / fitted peak height" % (
    T, r", one $\Gamma=%.0f$ Hz for all" % (GC * 1e3) if GC else ""), fontsize=9)
fig.tight_layout(); fig.savefig(os.path.join(SB.HERE, "%s_rows.png" % TAG), dpi=120); plt.close(fig)
if not PLOT:
    json.dump(dict(rows=rows, avg=AV, xg=XG.tolist(), gx={k_: np.asarray(v_).tolist() for k_, v_ in GX.items()}), open(JS, "w"), default=float)
