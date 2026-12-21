"""Group-A ladder (#1, #3) without any fit: sideband areas, theta and K from sums over the spectrum (memo sideband_A/sideband_N_mf).
Each spectrum (bg-subtracted, fixed spurious lines bridged linearly) minus its far level (median at 90-110 kHz from the tone) is summed
within B = 90 kHz of the tone (FE_FILTER, #1: 40 kHz). Tone + skirts (|f - fF| < TB = 0.7 kHz) bridged on each side by the median of the next 0.3 kHz; what the
bridge removes is the tone power. A+ = all above the tone, A- = all below; R = A+/A-, c = (R+1)/(R-1), theta = (A+ + A-)/(c^2 A_th),
A_th = undriven run summed the same way. w_j = strong-sideband peak (5-bin running mean); Duffing tests and K = u/n_d as bd_local.py,
n_d = (tone / A_th)(nbar + 1/2) at TREF = 60 mK (group-A mode temperature).
Usage: python sb_mf.py 1 -> mf_ridge_1, mf_undriven_1, mf_rows_1, mf_summary_1, mf_K_1 (.png), mf_1.json"""
import os, sys, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sb_dk_fit as SB
KF, n = SB.KF, ([a for a in sys.argv[1:] if a.isdigit()] or ["1"])[0]; LAB = [l for l in SB.LABELS if l.split()[0] == n][0]
TREF, B, TB, DG = 0.060, (SB.SUMW if n == "1" else None) or 90, 0.7, np.arange(-60, 60.001, 0.01)   # B: +-40 kHz for #1 in filter mode
_, db, bg, ids, tid, _, _ = [d for d in KF.DATASETS if d[0] == LAB][0]
x0, sp0, drives, x_th, y_th, _ = KF.cached(os.path.basename(db)[:-3], db, bg, ids, tid)
fF, gt = KF.find_tone(x0, sp0); hd, rd = SB.rows_csv(LAB); ex = SB.excl_of(LAB); ATH = hd["Area_th"]
KF.FIGS = SB.HERE                                            # heatmap of the main text (tracked rows)
KF.plot_ridge(LAB, x0, sp0, drives, fF, {int(np.where(drives == int(q["drive_uV"]))[0][0]): [float(q[k]) for k in ("wsat_kHz", "Gsat_kHz", "I_minus_fW", "I_plus_fW")]
              + [0, 0, 0, int(q["n_sidebands"])] for q in rd})
os.replace(os.path.join(SB.HERE, "ridge_%s.png" % LAB.replace(" ", "_")), os.path.join(SB.HERE, "mf_ridge_%s.png" % n))
x, sp = SB.bin70(x0, sp0 * 1e15); yth = SB.bin70(x0, np.interp(x0, x_th, y_th) * 1e15)[1]
df, bw = (x - fF) * 1e3, np.median(np.diff(x)) * 1e6
bad = np.zeros_like(df, bool)
for a_, b_ in ex:
    bad |= (df > a_ - 0.3) & (df < b_ + 0.3)
fix = lambda y: np.where(bad, np.interp(df, df[~bad], y[~bad]), y)
sp, yth = np.array([fix(y) for y in sp]), fix(yth)


def prep(y, TB=TB):                                          # -> spectrum with the tone bridged, minus the far level; tone power
    y = y.copy(); Pt = 0.0
    for s in ((1, -1) if TB else ()):
        m = (s * df >= 0) & (s * df < TB); lv = np.median(y[(s * df > TB) & (s * df < TB + 0.3)]); Pt += (y[m] - lv).sum() * bw; y[m] = lv
    return y - np.median(y[(np.abs(df) > 90) & (np.abs(df) < 110)]), Pt


AB = lambda y, B=B: (y[(np.abs(df) < B) & (df > 0)].sum() * bw, y[(np.abs(df) < B) & (df < 0)].sum() * bw)
cc = lambda R: (R + 1) / (R - 1)
u_of = lambda w, d: (2 * d + np.sqrt(d * d + 3 * w * w)) / 3
d_of = lambda w, R: w * ((np.sqrt(R) + 1) / (np.sqrt(R) - 1) - 3 / ((np.sqrt(R) + 1) / (np.sqrt(R) - 1))) / 2
R_duff = lambda w, d: ((np.sqrt((3 * u_of(w, d) - d) / (u_of(w, d) - d)) + 1) / (np.sqrt((3 * u_of(w, d) - d) / (u_of(w, d) - d)) - 1)) ** 2
yt = prep(yth, 0)[0]; T0 = AB(yt); A0 = sum(T0); R0 = T0[0] / T0[1]; BC = [b for b in (5, 10, 20, 40, 60, 90) if b <= B]; CU = [sum(AB(yt, b)) for b in BC]
print("%s undriven: summed within %d kHz %.0f fW = %.2f x fit Area_th %.0f (" % (LAB, B, A0, A0 / ATH, ATH) + ", ".join("%d kHz %.2f" % (b, c / ATH) for b, c in zip(BC, CU))
      + "); split at the tone: R %.2f -> theta %.2f" % (R0, 1 / cc(R0) ** 2))
FJ = [f for f in (os.path.join(SB.HERE, "sb%s%s_local.json" % (n, g)) for g in ("g", "")) if os.path.exists(f)]
if FJ:                                                       # earlier fits: local fits of the sideband_N_local memos (#1, #3) ...
    FG = {r["V"]: [r[nm]["fits"]["DS"]["p"]["A"] for nm in ("up", "lo")] for r in json.load(open(FJ[0]))["rows"]}
else:                                                        # ... else the Eq. (2.1) fits of the formula memo (sb_dk_fit.py, 'free'), A+ + A- = p3 (1 + p4)
    FJ = [os.path.join(SB.HERE, "sb_dk_%s.json" % LAB.replace(" ", "_"))]
    FG = {q["drive"] / 1e3: [S_ * R_ / (R_ + 1), S_ / (R_ + 1)] for q in json.load(open(FJ[0]))["rows"]
          for S_, R_ in [(q["fits"]["free"]["p"][3] * (1 + q["fits"]["free"]["p"][4]), q["fits"]["free"]["R"])]}
NR = 1 / np.expm1(SB.h * hd["f0"] * 1e6 / (SB.kB * TREF)) + 0.5
rows = []
for q in rd:
    V, wt = int(q["drive_uV"]) / 1e3, float(q["wsat_kHz"])
    if q["resolved_G"] != "1" or SB.hits_excl(wt, 1.0, ex):
        continue
    k = int(np.where(drives == int(q["drive_uV"]))[0][0]); y, Pt = prep(sp[k]); Ap, Am = AB(y); R = Ap / Am
    ys = np.convolve(sp[k], np.ones(5) / 5, "same"); w = float(df[df > TB][np.argmax(ys[df > TB])])
    if abs(w - wt) > 2:
        print("%.2f mV skipped: strongest peak above the tone at %.1f kHz, tracked sideband at %.1f kHz" % (V, w, wt)); continue
    Af = FG.get(V)
    rows.append(dict(V=V, k=k, w=w, w_trk=wt, Ap=Ap, Am=Am, R=R, c=cc(R), th=(Ap + Am) / (cc(R) ** 2 * A0), tot=(Ap + Am) / A0, Pt=Pt, tA=Pt / A0,
                     th40=(lambda a: sum(a) / (cc(a[0] / a[1]) ** 2 * sum(AB(yt, 40))))(AB(y, 40)),
                     th25=(lambda a: sum(a) / (cc(a[0] / a[1]) ** 2 * A0))(AB(prep(sp[k], 0.25)[0])),
                     th_fit=sum(Af) / (cc(Af[0] / Af[1]) ** 2 * ATH) if Af else np.nan, R_fit=Af[0] / Af[1] if Af else np.nan))
V, w, R, Pt = (np.array([r[k] for r in rows]) for k in ("V", "w", "R", "Pt"))
with np.errstate(invalid="ignore", divide="ignore"):
    L = np.log(u_of(w[None, :], DG[:, None])) - np.log(Pt)[None, :]; spd = np.nan_to_num(L.std(1), nan=np.inf); dt = DG[np.argmin(spd)]
    rng = np.random.default_rng(0); bs = [DG[np.argmin(np.nan_to_num(L[:, i].std(1), nan=np.inf))] for i in (rng.integers(0, len(w), len(w)) for _ in range(300))]
    cv = np.array([np.mean((np.log(R) - np.log(R_duff(w, d))) ** 2) for d in DG]); dbst = DG[np.nanargmin(cv)]
dlo, dhi = np.percentile(bs, [16, 84])
for r in rows:
    r.update(R_ref=R_duff(r["w"], dt), R_b=R_duff(r["w"], dbst), dR=d_of(r["w"], r["R"]))
    r.update(D=r["R"] / r["R_ref"], thD=r["th"] * r["c"] ** 2 / cc(r["R_ref"]) ** 2, K=u_of(r["w"], dt) / (r["tA"] * NR), Kb=u_of(r["w"], dbst) / (r["tA"] * NR),
             KR=u_of(r["w"], r["dR"]) / (r["tA"] * NR))
print("dw_th %+.2f | dw_tone %+.2f [%+.2f, %+.2f] (spread of ln u/P %.3f) | best dw from R %+.2f (rms ln R %.2f)" % (hd["dw"], dt, dlo, dhi, spd.min(), dbst, np.sqrt(np.nanmin(cv))))
print("  V mV  w (trk)       A+      A-     R  R_Duff    D   dw_R | theta  thD  (B40 TB.25) fit | tot/A0  tone/A0  K kHz (best, own)")
for r in rows:
    print("  %4.2f %5.2f (%5.2f) %7.0f %7.0f %5.2f %6.2f %5.2f %6.2f | %5.2f %5.2f (%5.2f %5.2f) %5.2f | %5.2f  %5.2f  %5.2f (%5.2f %5.2f)" % (
        r["V"], r["w"], r["w_trk"], r["Ap"], r["Am"], r["R"], r["R_ref"], r["D"], r["dR"], r["th"], r["thD"], r["th40"], r["th25"], r["th_fit"], r["tot"], r["tA"], r["K"], r["Kb"], r["KR"]))
K = np.array([r["K"] for r in rows]); print("K at dw_tone: median %.2f kHz, %.2f-%.2f, std %.0f %% (%.0f mK reference)" % (np.median(K), K.min(), K.max(), 100 * K.std() / K.mean(), TREF * 1e3))
json.dump(dict(label=LAB, fits=os.path.basename(FJ[0]), A0=A0, ATH=ATH, R0=R0, th0=1 / cc(R0) ** 2, cum=dict(B=BC, A=CU), dw_th=hd["dw"], dt=dt, dt_lo=dlo, dt_hi=dhi, db=dbst, Tref=TREF, B=B, TB=TB,
               rows=rows), open(os.path.join(SB.HERE, "mf_%s.json" % n), "w"), indent=1, default=float)
tl = "#%s (%s), fridge %s" % (n, LAB.split(" ", 1)[1], SB.TMK[n])
# ---- undriven reference: spectrum and the sum against the summation range ----
fig, ax = plt.subplots(1, 2, figsize=(12, 3.8))
a = ax[0]; m = np.abs(df) < B; a.plot(df, np.maximum(yt, 1e-4), color="0.4", lw=0.7)
a.fill_between(df[m & (df > 0)], 1e-4, np.maximum(yt[m & (df > 0)], 1e-4), color="C3", alpha=0.3, lw=0, label="above the tone: %.0fk fW" % (T0[0] / 1e3))
a.fill_between(df[m & (df < 0)], 1e-4, np.maximum(yt[m & (df < 0)], 1e-4), color="C0", alpha=0.3, lw=0, label="below: %.0fk fW" % (T0[1] / 1e3))
a.set(yscale="log", ylim=(3e-3, None), xlim=(-110, 110), xlabel=r"$f-f_F$ (kHz)", ylabel="PSD minus far level (fW/Hz)", title=tl + ": undriven reference run")
a.legend(fontsize=7); a.title.set_fontsize(9)
a = ax[1]; Bg = np.arange(1, B + 1); a.plot(Bg, [sum(AB(yt, b)) / 1e3 for b in Bg], color="k", label=r"sum within $\pm B$ of the tone")
a.axhline(ATH / 1e3, color="C0", ls="--", label=r"fit $A_{\rm th}$ = %.0fk fW" % (ATH / 1e3)); a.axvline(B, color="0.6", ls=":")
a.set(xlabel="$B$ (kHz)", ylabel="area (k fW)", ylim=(0, None), title=r"sum at $B$ = %d kHz: %.0fk fW = %.2f $\times$ fit" % (B, A0 / 1e3, A0 / ATH)); a.legend(fontsize=7)
a.title.set_fontsize(9); fig.tight_layout(); fig.savefig(os.path.join(SB.HERE, "mf_undriven_%s.png" % n), dpi=130); plt.close(fig)
# ---- example rows ----
sel = np.unique(np.linspace(0, len(rows) - 1, min(8, len(rows))).round().astype(int))
fig, ax = plt.subplots(2, 4, figsize=(15, 6.2))
for a, i in zip(ax.flat, sel):
    r = rows[i]; y = prep(sp[r["k"]])[0]; m = np.abs(df) < 40
    a.plot(df[m], np.maximum(sp[r["k"]][m] - np.median(sp[r["k"]][(np.abs(df) > 90) & (np.abs(df) < 110)]), 1e-3), color="0.75", lw=0.5)
    a.fill_between(df[m & (df > 0)], 1e-3, np.maximum(y[m & (df > 0)], 1e-3), color="C3", alpha=0.35, lw=0)
    a.fill_between(df[m & (df < 0)], 1e-3, np.maximum(y[m & (df < 0)], 1e-3), color="C0", alpha=0.35, lw=0)
    a.plot(df[m], np.maximum(yt[m], 1e-3), "k--", lw=0.7)
    a.set(yscale="log", ylim=(1e-2, None), title="%s%.2f mV: $\\omega_j$=%.1f kHz, $R$=%.2f" % (tl + "  " if i == sel[0] else "#%s  " % n, r["V"], r["w"], r["R"]))
    a.title.set_fontsize(8)
for a in ax.flat[len(sel):]:
    a.axis("off")
for a in ax[1]:
    a.set_xlabel(r"$f-f_F$ (kHz)")
for a in ax[:, 0]:
    a.set_ylabel("PSD minus far level (fW/Hz)")
fig.tight_layout(); fig.savefig(os.path.join(SB.HERE, "mf_rows_%s.png" % n), dpi=130); plt.close(fig)
# ---- tests, as bd_local ----
Rt, Rb = (np.array([r[k] for r in rows]) for k in ("R_ref", "R_b"))
fig, ax = plt.subplots(2, 2, figsize=(13, 8.4)); ax = ax.flat
for a in ax:
    a.set_xlim(V.min() / 1.25, V.max() * 1.25); a.set_xscale("log"); a.set_xlabel("drive (mV)")
a = ax[0]
a.plot(V, R, "o", color="C3", ms=4, label="$R$ from the sums")
a.plot(V, [r["R_fit"] for r in rows], "x", color="0.5", ms=5, label="$R$ of the earlier fits (for comparison)")
a.fill_between(V, np.minimum(Rt, Rb), np.maximum(Rt, Rb), color="C0", alpha=0.2, lw=0, label=r"Duffing, $\delta\omega$ from %+.2f to %+.2f kHz" % (dt, dbst))
a.plot(V, Rt, "-", color="C0", lw=1.4, label=r"Duffing, $\delta\omega_{\rm tone}$=%+.2f kHz" % dt)
a.plot(V, Rb, "--", color="k", lw=1, label=r"Duffing, best single $\delta\omega$=%+.2f kHz" % dbst)
a.axhline(R0, color="C3", ls=":", lw=1, label="undriven run, split at the tone: %.1f" % R0)
a.axhline(13.93, color="0.6", ls=":", lw=1); a.set(yscale="log", ylabel="$R=A_+/A_-$", title=tl); a.legend(fontsize=6.5)
a = ax[1]
a.axhspan(1 / 1.2, 1.2, color="C0", alpha=0.12, lw=0, label=r"$\pm20\,\%$")
a.plot(V, R / Rt, "o", color="C3", ms=4, label=r"$R/R_{\rm Duffing}$ at $\delta\omega_{\rm tone}$"); a.axhline(1, color="0.4", lw=1)
a.set(yscale="log", ylabel=r"$D=R/R_{\rm Duffing}$"); a.legend(fontsize=6.5)
a = ax[2]
a.plot(V, [r["dR"] for r in rows], "o", color="C3", ms=4, label=r"$\delta\omega_R$ (from $R$, $\omega_j$)")
a.axhline(hd["dw"], color="0.5", ls="--", lw=1, label=r"$\delta\omega_{\rm th}$ (undriven $f_0$)")
a.axhline(dt, color="C0", ls="-.", lw=1.2, label=r"$\delta\omega_{\rm tone}$ ($\omega_j$ vs tone power)")
a.axhline(dbst, color="k", ls="--", lw=1, label=r"best single $\delta\omega$ (from $R$)"); a.set(ylabel=r"$\delta\omega$ (kHz)"); a.legend(fontsize=6.5)
a = ax[3]
th = np.array([r["th"] for r in rows])
a.plot(V, th, "o", color="C3", ms=4, label=r"$\theta$ (sums)")
a.plot(V, [r["thD"] for r in rows], "s", color="C0", mfc="none", ms=5, label=r"$\theta_{\rm D}$ (sums, $c$ from the Duffing $R$ at $\delta\omega_{\rm tone}$)")
a.plot(V, [r["th_fit"] for r in rows], "x", color="0.5", ms=5, label=r"$\theta$ of the earlier fits")
a.plot(V, [r["tot"] for r in rows], "^", color="k", mfc="none", ms=5, label=r"$(A_++A_-)/A_{\rm th}$ (no $R$)")
a.axhline(1 / cc(R0) ** 2, color="C3", ls=":", lw=1, label=r"undriven run split at the tone: $1/c^2$ = %.2f" % (1 / cc(R0) ** 2))
a.axhline(1, color="0.6", ls=":", lw=1); a.set(ylabel=r"$\theta=(A_++A_-)/(c^2A_{\rm th})$", ylim=(0, max(2.0, 1.1 * np.nanmax([r["tot"] for r in rows])))); a.legend(fontsize=6.5)
fig.tight_layout(); fig.savefig(os.path.join(SB.HERE, "mf_summary_%s.png" % n), dpi=130); plt.close(fig)
# ---- K = u / n_d ----
fig, a = plt.subplots(figsize=(7.5, 3.8))
a.plot(V, K, "o-", color="C0", lw=1, ms=4, label=r"$\delta\omega_{\rm tone}$=%+.2f kHz" % dt)
a.plot(V, [r["Kb"] for r in rows], "s--", color="k", mfc="none", lw=1, ms=5, label=r"best single $\delta\omega$=%+.2f kHz" % dbst)
a.plot(V, [r["KR"] for r in rows], "o", color="C3", ms=4, label=r"each row's $\delta\omega_R$")
a.set(xscale="log", xlim=(V.min() / 1.25, V.max() * 1.25), ylim=(0, None), xlabel="drive (mV)", ylabel=r"$K=u/n_d$ (kHz per phonon)",
      title=tl + r", $n_d$ from the sums, reference at %.0f mK" % (TREF * 1e3)); a.title.set_fontsize(9); a.legend(fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(SB.HERE, "mf_K_%s.png" % n), dpi=130); plt.close(fig)
