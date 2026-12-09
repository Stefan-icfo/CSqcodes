"""B-D ladders from LOCAL fits: each sideband alone in |f - fF -+ w| < W, W = min(0.6 w, 5 max(G, 0.3 kHz)), Lorentzian on its own
flat background, no tone model (the tone core never enters the windows). Rows: those fitted in sb_dk_<label>.json; kept when both
sidebands are found at >= 3 sigma. Ratio R and areas -> Duffing tests and theta, as in bd_summary.py.
Usage: python bd_local.py 10  ->  bdl_fits_10.png, bdl_summary_10.png, bdl_10.json
       python bd_local.py 10 g1  ->  one half width for all rows and both sidebands (joint chi2 profile over the regular rows,
       weights from the free fits): bdlg_*.png, bdlg_gamma_10.png, bdlg_10.json"""
import os, sys, csv, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import sb_dk_fit as SB
n = sys.argv[1]; LAB = [l for l in SB.LABELS if l.split()[0] == n][0]
TT = {r["label"]: (float(r["T_lo_mK"]), float(r["T_hi_mK"])) for r in csv.DictReader(open(os.path.join(SB.SQ, "kerr_summary.csv")))}
GRP = {"7": "B", "8": "C", "9": "C", "10": "D"}; IRR = {"10": 29.6}
REV = {"10"}                                                                     # revised memos: no global fit, no Duffing R at dw_th
G1 = "g1" in sys.argv; TAG = "bdlg" if G1 else "bdl"
DG = np.arange(-60, 60.001, 0.01)
x, spec, drives, fF, gt, excl = SB.load(LAB); df = (x - fF) * 1e3
hd, rd = SB.rows_csv(LAB); tone = {int(q["drive_uV"]): float(q["area_tone_fW"]) for q in rd}
GJ = json.load(open(os.path.join(SB.HERE, "sb_dk_%s.json" % LAB.replace(" ", "_"))))
u_of = lambda w, d: (2 * d + np.sqrt(d * d + 3 * w * w)) / 3
d_of = lambda w, R: w * ((np.sqrt(R) + 1) / (np.sqrt(R) - 1) - 3 / ((np.sqrt(R) + 1) / (np.sqrt(R) - 1))) / 2


def R_duff(w, d):
    r = (3 * u_of(w, d) - d) / (u_of(w, d) - d)
    return ((np.sqrt(r) + 1) / (np.sqrt(r) - 1)) ** 2


def lor(xx, x0, G, A, N0):
    return N0 + A / (np.pi * G * 1e3) / (1 + ((xx - x0) / G) ** 2)


def fit(xx, y, G=None, sg=None):
    """half width free, or fixed at G; weights sg, default from an unweighted pre-fit (noise of an averaged PSD ~ its level)"""
    k = [0, 1, 2, 3] if G is None else [0, 2, 3]; fn = lor if G is None else (lambda xx, x0, A, N0: lor(xx, x0, G, A, N0))
    p0 = np.array([xx[np.argmax(y)], 0.5, np.pi * 0.5e3 * (y.max() - np.median(y)), np.percentile(y, 10)])[k]
    lo, hi = np.array([-0.6, 0.03, 0, -np.inf])[k], np.array([0.6, 5, np.inf, np.inf])[k]
    if sg is None:
        p0 = curve_fit(fn, xx, y, p0=np.clip(p0, lo, hi), bounds=(lo, hi), maxfev=8000)[0]; sg = np.maximum(fn(xx, *p0), np.percentile(y, 10))
    p, cv = curve_fit(fn, xx, y, p0=np.clip(p0, lo, hi), sigma=sg, bounds=(lo, hi), maxfev=8000)
    e = np.sqrt(np.clip(np.diag(cv), 0, None)); chi = float(np.sum(((y - fn(xx, *p)) / sg) ** 2))
    return (p, e, sg, chi) if G is None else (np.insert(p, 1, G), np.insert(e, 1, 0.0), sg, chi)


def windows(q):
    w0, G0 = q["fits"]["lor"]["p"][:2]; W = min(0.6 * w0, 5 * max(G0, 0.3)); y = spec[q["k"]] * 1e15
    return w0, W, [(s, nm, s * df - w0, y) for s, nm in ((1, "up"), (-1, "lo"))]


GC = None
if G1:                                                                           # one half width: joint chi2 over the regular rows
    win = []
    for q in GJ["rows"]:
        if q["drive"] / 1e3 > IRR.get(n, np.inf):
            continue
        w0, W, ws = windows(q)
        for s, nm, xx, y in ws:
            m = (np.abs(xx) < W) & np.isfinite(y)
            try:
                p, e, sg, _ = fit(xx[m], y[m]); win.append((xx[m], y[m], sg, q["drive"] / 1e3, p[1], nm))
            except (RuntimeError, ValueError):
                pass
    GG = np.round(np.arange(0.3, 1.501, 0.01), 3)
    CG = np.array([sum(fit(xx, y, G, sg)[3] for xx, y, sg, *_ in win) for G in GG]); GC = float(GG[np.argmin(CG)])
    print("one Gamma: %.2f kHz from %d windows (free widths %.2f-%.2f kHz, undriven %.2f)" % (GC, len(win), min(w[4] for w in win),
                                                                                         max(w[4] for w in win), hd["Gamma"]))
rows = []
for q in GJ["rows"]:
    w0, W, ws = windows(q); y = ws[0][3]; f = {}
    for s, nm, xx, _ in ws:
        m = (np.abs(xx) < W) & np.isfinite(y)
        try:
            p, e = fit(xx[m], y[m], GC)[:2]
        except (RuntimeError, ValueError):
            p, e = [np.nan] * 4, [np.inf] * 4
        f[nm] = dict(p=list(map(float, p)), e=list(map(float, e)))
    Au, Al = f["up"]["p"][2], f["lo"]["p"][2]; eu, el = f["up"]["e"][2], f["lo"]["e"][2]
    if not (Au / eu >= 3 and Al / el >= 3):
        continue
    R = Au / Al; c = abs((R + 1) / (R - 1)); V = q["drive"] / 1e3
    rows.append(dict(V=V, k=q["k"], W=W, w0=w0, w=w0 + 0.5 * (f["up"]["p"][0] + f["lo"]["p"][0]), G=0.5 * (f["up"]["p"][1] + f["lo"]["p"][1]),
                     R=R, sR=R * np.hypot(eu / Au, el / Al), snr=min(Au / eu, Al / el), c=c, tone=tone[q["drive"]], tA=tone[q["drive"]] / hd["Area_th"],
                     th=(Au + Al) * (fF / hd["f0"]) ** 2 / (c * c * hd["Area_th"]) if abs(np.log(R)) > 0.1 else np.nan,
                     R_glob=q["fits"]["lor"]["R"], fits=f))
w, R, tn = (np.array([r[k] for r in rows]) for k in ("w", "R", "tone")); sl = np.hypot(np.array([r["sR"] for r in rows]) / R, 0.1)
ok = (R > 1.001) & (np.array([r["V"] for r in rows]) < IRR.get(n, np.inf))        # R-based fits: regular rows only
chi = lambda d: np.sum(((np.log(R) - np.log(R_duff(w, d))) / sl)[ok] ** 2) / max(ok.sum() - 1, 1)
cv = np.array([chi(d) for d in DG]); ib = int(np.argmin(cv)); db = DG[ib]; dbr = DG[cv <= cv[ib] * (1 + 1 / max(ok.sum() - 1, 1))]
with np.errstate(invalid="ignore", divide="ignore"):
    U = u_of(w[None, :], DG[:, None]); L = np.log(np.where(U > 0, U, np.nan)) - np.log(tn)[None, :]
    sp = np.nan_to_num(L.std(1), nan=np.inf); it = int(np.argmin(sp)); dt = DG[it]
    dt = dt if abs(dt) < DG[-1] - 0.1 and np.isfinite(sp[it]) and sp[it] < 0.3 else np.nan
    rng = np.random.default_rng(0)
    bs = [DG[np.argmin(np.nan_to_num(L[:, i].std(1), nan=np.inf))] for i in (rng.integers(0, len(w), len(w)) for _ in range(300))]
dlo, dhi = (np.percentile(bs, [16, 84]) if np.isfinite(dt) else (np.nan, np.nan))
dref = dt if np.isfinite(dt) else hd["dw"]
for r in rows:
    r["R_ref"] = R_duff(r["w"], dref); r["R_b"] = R_duff(r["w"], db); r["R_th"] = R_duff(r["w"], hd["dw"]); r["D"] = r["R"] / r["R_ref"]
    r["dR"] = d_of(r["w"], r["R"]) if r["R"] > 1.001 else np.nan; RD = r["R_ref"]; r["thD"] = r["th"] * r["c"] ** 2 / ((RD + 1) / (RD - 1)) ** 2
S = dict(label=LAB, n_fit=len(GJ["rows"]), n=len(rows), dw=hd["dw"], dt=dt, dt_lo=dlo, dt_hi=dhi, sp_tone=float(sp[it]), dref=dref, db=db,
         db_lo=dbr.min(), db_hi=dbr.max(), chi_th=chi(hd["dw"]), chi_tone=chi(dt) if np.isfinite(dt) else np.nan, chi_b=cv[ib],
         rows=[{k: v for k, v in r.items() if k != "fits"} for r in rows], Gc=GC,
         prof=dict(G=GG.tolist(), chi=CG.tolist(), free=[w[3:] for w in win]) if G1 else None)
print("%s: fitted %d kept %d | dw_th %+.2f chi %.1f | dw_tone %+.2f [%+.2f, %+.2f] spread %.2f chi %.1f | best %+.2f [%+.2f, %+.2f] chi %.1f" % (
    LAB, S["n_fit"], S["n"], hd["dw"], S["chi_th"], dt, dlo, dhi, S["sp_tone"], S["chi_tone"], db, dbr.min(), dbr.max(), cv[ib]))
for r in rows:
    print("  %6.2f mV w %6.2f G %5.2f snr %5.1f R %7.2f+-%6.2f (glob %7.2f) R_ref %7.2f R_b %7.2f D %5.2f (%4.1f sig) dR %+7.2f th %5.2f thD %5.2f tA %5.2f" % (
        r["V"], r["w"], r["G"], r["snr"], r["R"], r["sR"], r["R_glob"], r["R_ref"], r["R_b"], r["D"], abs(np.log(r["D"])) / np.hypot(r["sR"] / r["R"], 1e-9),
        r["dR"], r["th"], r["thD"], r["tA"]))
json.dump(S, open(os.path.join(SB.HERE, "%s_%s.json" % (TAG, n)), "w"), indent=1, default=float)
tl = "#%s (%s), %.0f-%.0f mK" % (n, GRP[n], *TT[LAB]) + (r", one $\Gamma_{\rm sb}$=%.2f kHz" % GC if G1 else "")
if G1:                                                                           # the choice of the one half width
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.6))
    for nm, mk in (("up", "o"), ("lo", "s")):
        fw = [w for w in win if w[5] == nm]
        ax[0].plot([w[3] for w in fw], [w[4] for w in fw], mk, color="C3", mfc="C3" if nm == "up" else "none", ms=5,
                   label="free fit, %s sideband" % ("upper" if nm == "up" else "lower"))
    ax[0].axhline(GC, color="k", lw=1.2, label=r"one $\Gamma_{\rm sb}$ = %.2f kHz" % GC)
    ax[0].axhline(hd["Gamma"], color="C0", ls="--", lw=1, label=r"undriven line, $\Gamma$ = %.2f kHz" % hd["Gamma"])
    ax[0].set(xscale="log", xlabel="drive (mV)", ylabel=r"$\Gamma_{\rm sb}$ (kHz)", title=tl); ax[0].legend(fontsize=7); ax[0].title.set_fontsize(9)
    ax[1].plot(GG, CG / CG.min(), color="k"); ax[1].axvline(GC, color="k", lw=0.8, ls=":"); ax[1].axvline(hd["Gamma"], color="C0", ls="--", lw=1)
    ax[1].set(xlabel=r"$\Gamma_{\rm sb}$ (kHz)", ylabel=r"misfit / minimum, windows $\leq$ %.1f mV" % IRR.get(n, np.inf), ylim=(0.98, 1.6))
    fig.tight_layout(); fig.savefig(os.path.join(SB.HERE, "%s_gamma_%s.png" % (TAG, n)), dpi=130); plt.close(fig)
# ---- example rows: data with the two local fits ----
sel = np.unique(np.linspace(0, len(rows) - 1, min(8, len(rows))).round().astype(int))
fig, ax = plt.subplots(2, 4, figsize=(15, 6.2))
for a, i in zip(ax.flat, sel):
    r = rows[i]; y = spec[r["k"]] * 1e15; m = np.abs(df) < 2 * r["w0"] + 3 * max(r["G"], 0.3)
    a.plot(df[m], y[m], color="0.6", lw=0.6)
    for s, nm in ((1, "up"), (-1, "lo")):
        xx = np.linspace(-r["W"], r["W"], 300); a.plot(s * (xx + r["w0"]), lor(xx, *r["fits"][nm]["p"]), color="C3", lw=1.3)
        a.axvspan(s * r["w0"] - r["W"], s * r["w0"] + r["W"], color="C0", alpha=0.08, lw=0)
    a.set(yscale="log", title="%s%.2f mV: $\\omega_j$=%.1f kHz, $R$=%.2g" % (tl + "  " if i == sel[0] else "#%s  " % n, r["V"], r["w"], r["R"]))
    a.title.set_fontsize(8)
for a in ax.flat[len(sel):]:
    a.axis("off")
for a in ax[1]:
    a.set_xlabel(r"$f-f_F$ (kHz)")
for a in ax[:, 0]:
    a.set_ylabel("PSD (fW/Hz)")
fig.tight_layout(); fig.savefig(os.path.join(SB.HERE, "%s_fits_%s.png" % (TAG, n)), dpi=130); plt.close(fig)
# ---- tests ----
V = np.array([r["V"] for r in rows]); sR = np.array([r["sR"] for r in rows]); Rt = np.array([r["R_ref"] for r in rows]); Rb = np.array([r["R_b"] for r in rows])
fig, ax = plt.subplots(2, 2, figsize=(13, 8.4)); ax = ax.flat
for a in ax:
    a.set_xlim(V.min() / 1.25, V.max() * 1.25); a.set_xscale("log"); a.set_xlabel("drive (mV)")
    if n in IRR:
        a.axvspan(IRR[n], V.max() * 1.25, color="0.92", lw=0)
a = ax[0]
if n not in REV:
    a.plot(V, [r["R_glob"] for r in rows], ".", color="0.6", ms=5, label="global fit (for comparison)")
a.errorbar(V, R, sR, fmt="o", color="C3", ms=4, label="measured $R$ (local fits)")
if n not in REV:
    a.plot(V, [r["R_th"] for r in rows], "s", color="0.5", mfc="none", ms=5, label=r"Duffing, $\delta\omega_{\rm th}$=%+.1f kHz" % hd["dw"])
lab_ref = r"$\delta\omega_{\rm tone}$" if np.isfinite(dt) else r"$\delta\omega_{\rm th}$"
a.fill_between(V, np.minimum(Rt, Rb), np.maximum(Rt, Rb), color="C0", alpha=0.2, lw=0, label=r"Duffing, $\delta\omega$ from %+.2f to %+.2f kHz" % (dref, db))
if np.isfinite(dt):
    a.plot(V, Rt, "-", color="C0", lw=1.4, label=r"Duffing, $\delta\omega_{\rm tone}$=%+.2f kHz" % dt)
a.plot(V, Rb, "--", color="k", lw=1, label=r"Duffing, best single $\delta\omega$=%+.2f kHz" % db)
a.axhline(13.93, color="0.6", ls=":", lw=1); a.set(yscale="log", ylabel="$R=A_+/A_-$", title=tl); a.legend(fontsize=6.5)
a = ax[1]
a.axhspan(1 / 1.2, 1.2, color="C0", alpha=0.12, lw=0, label=r"$\pm20\,\%$")
a.fill_between(V, np.minimum(1, Rb / Rt), np.maximum(1, Rb / Rt), color="C0", alpha=0.2, lw=0, label=r"$\delta\omega$ from %+.2f to %+.2f kHz" % (dref, db))
a.errorbar(V, R / Rt, sR / Rt, fmt="o", color="C3", ms=4, label=r"$R/R_{\rm Duffing}$ at %s" % lab_ref)
a.axhline(1, color="0.4", lw=1)
tA = np.array([r["tA"] for r in rows]); k = np.where((tA[:-1] < 1) & (tA[1:] >= 1))[0]
if len(k):
    a.axvline(np.exp(np.interp(0, np.log(tA[k[0]:k[0] + 2]), np.log(V[k[0]:k[0] + 2]))), color="k", ls=":", lw=1, label="tone area = undriven line area")
a.set(yscale="log", ylabel=r"$D=R/R_{\rm Duffing}$"); a.legend(fontsize=6.5)
a = ax[2]
a.plot(V, [r["dR"] for r in rows], "o", color="C3", ms=4, label=r"$\delta\omega_R$ (from $R$, $\omega_j$)")
a.axhline(hd["dw"], color="0.5", ls="--", lw=1, label=r"$\delta\omega_{\rm th}$ (undriven $f_0$)")
if np.isfinite(dt):
    a.axhline(dt, color="C0", ls="-.", lw=1.2, label=r"$\delta\omega_{\rm tone}$ ($\omega_j$ vs tone power)")
a.axhline(db, color="k", ls="--", lw=1, label=r"best single $\delta\omega$ (from $R$)")
dRv = np.array([r["dR"] for r in rows]); fin = np.isfinite(dRv)
if fin.any() and np.nanmax(np.abs(dRv)) > 60:
    a.set_ylim(-60, 60); a.text(0.03, 0.03, "rows off scale", transform=a.transAxes, fontsize=7)
a.set(ylabel=r"$\delta\omega$ (kHz)"); a.legend(fontsize=6.5)
a = ax[3]
th = np.array([r["th"] for r in rows])
a.plot(V, th, "o", color="C3", ms=4, label=r"$\theta$")
a.plot(V, [r["thD"] for r in rows], "s", color="C0", mfc="none", ms=5, label=r"$\theta_{\rm D}$ ($c$ from the Duffing $R$ at %s)" % lab_ref)
a.axhline(1, color="0.6", ls=":", lw=1)
a.set(ylabel=r"$\theta=(A_++A_-)/(c^2A_{\rm th})$", ylim=(0, max(2.5, 1.1 * np.nanmax(th)) if np.isfinite(th).any() else 2.5)); a.legend(fontsize=6.5)
fig.tight_layout(); fig.savefig(os.path.join(SB.HERE, "%s_summary_%s.png" % (TAG, n)), dpi=130); plt.close(fig)
# ---- K = u / n_d per row: u from w_j at a detuning, n_d = (P_tone / A_th)(nbar + 1/2) at the fridge temperature (as kerr_fit) ----
Tm = np.mean(TT[LAB]) * 1e-3; nd = np.array([r["tA"] for r in rows]) * (1 / np.expm1(SB.h * hd["f0"] * 1e6 / (SB.kB * Tm)) + 0.5)
reg = V < IRR.get(n, np.inf); KK = {}
fig, a = plt.subplots(figsize=(7.5, 3.8))
for nm, d, kw in (("tone", dt, dict(color="C0", marker="o", ls="-", lw=1, ms=4)), ("best", db, dict(color="k", marker="s", mfc="none", ls="--", lw=1, ms=5)),
                  ("row", dRv, dict(color="C3", marker="o", ls="none", ms=4))):
    KK[nm] = u_of(w, d) * 1e3 / nd
    lab = {"tone": r"$\delta\omega_{\rm tone}$=%+.2f kHz", "best": r"best single $\delta\omega$=%+.2f kHz"}.get(nm, r"each row's $\delta\omega_R$%s")
    a.plot(V, KK[nm], label=lab % (d if nm != "row" else ""), **kw)
if n in IRR:
    a.axvspan(IRR[n], V.max() * 1.25, color="0.92", lw=0)
a.set(xscale="log", xlim=(V.min() / 1.25, V.max() * 1.25), ylim=(0, None), xlabel="drive (mV)", ylabel=r"$K=u/n_d$ (Hz per phonon)",
      title=tl + r", $n_d$ at %.0f mK" % (Tm * 1e3)); a.title.set_fontsize(9); a.legend(fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(SB.HERE, "%s_K_%s.png" % (TAG, n)), dpi=130); plt.close(fig)
for nm in KK:
    k = KK[nm][reg & np.isfinite(KK[nm])]
    print("K at %s: %.0f Hz (median), %.0f-%.0f, std %.0f%% (rows <= %.1f mV)" % (nm, np.median(k), k.min(), k.max(), 100 * np.std(k) / np.mean(k), IRR.get(n, np.inf)))
kth = u_of(w, hd["dw"]) * 1e3 / nd; mm = (V > 9.8) & (V < 29.6)
print("K at dw_th over 9.9-29.5 mV: %.0f Hz (median), %.0f-%.0f" % (np.median(kth[mm]), kth[mm].min(), kth[mm].max()))
