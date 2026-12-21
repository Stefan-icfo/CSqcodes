"""Group A: sideband ratio from windows where the weak sideband stands above the background (memo sideband_A/sideband_N_win).
Signal S = PSD minus background run minus far level (as sb_mf.py); background B = the background run (FE_FILTER, #1: divided by h, so S/B stays (P-N)/N). Weak-sideband window: contiguous
bins around its peak with S/B > THR (3-bin running mean), in the outward coordinate x = s(f - fF) - w_j; the strong sideband gets the
same x-range (mirror). A-, A+ = sums of S over the windows, R = A+/A-; Duffing tests as sb_mf.py; theta with c from this R and the
full sums of sb_mf.py (A+ + A-, A_th). Usage: python sb_win.py 1 [thr] -> win_rows_1.png, win_summary_1.png, win_1.json"""
import os, sys, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sb_dk_fit as SB
KF, n = SB.KF, ([a for a in sys.argv[1:] if a.isdigit()] or ["1"])[0]; LAB = [l for l in SB.LABELS if l.split()[0] == n][0]
THR = float(([a for a in sys.argv[1:] if "." in a] or ["1.0"])[0]); DG = np.arange(-60, 60.001, 0.01)
_, db, bg, ids, tid, _, _ = [d for d in KF.DATASETS if d[0] == LAB][0]
x0, sp0, drives = KF.cached(os.path.basename(db)[:-3], db, bg, ids, tid)[:3]; fF = KF.find_tone(x0, sp0)[0]
KF.qc.initialise_or_create_database_at(db); yb = KF.load_psd(bg)[1][:len(x0)]; yb = yb[::-1] if LAB in KF.MIRROR else yb
x, sp = SB.bin70(x0, sp0 * 1e15); yb = SB.bin70(x0, yb * 1e15)[1]; df, bw = (x - fF) * 1e3, np.median(np.diff(x)) * 1e6
if SB.FILT and n == "1":                                     # filter mode: S = (P - N)/h, so the S/B reference is yb/h
    z = np.load(os.path.join(SB.SQ, "finite_exc", "out_filter", SB.FILT, "h_%s.npz" % SB.FILT)); yb = yb / np.interp(x * 1e6, z["fs_Hz"], z["h"])
bad = np.zeros_like(df, bool)
for a_, b_ in SB.excl_of(LAB):
    bad |= (df > a_ - 0.3) & (df < b_ + 0.3)
fix = lambda y: np.where(bad, np.interp(df, df[~bad], y[~bad]), y)
M = json.load(open(os.path.join(SB.HERE, "mf_%s.json" % n))); hd = SB.rows_csv(LAB)[0]
cc = lambda R: (R + 1) / (R - 1)
u_of = lambda w, d: (2 * d + np.sqrt(d * d + 3 * w * w)) / 3
d_of = lambda w, R: w * ((np.sqrt(R) + 1) / (np.sqrt(R) - 1) - 3 / ((np.sqrt(R) + 1) / (np.sqrt(R) - 1))) / 2
R_duff = lambda w, d: ((np.sqrt((3 * u_of(w, d) - d) / (u_of(w, d) - d)) + 1) / (np.sqrt((3 * u_of(w, d) - d) / (u_of(w, d) - d)) - 1)) ** 2


def window(S, w, thr):                                       # x-range (outward coordinate) of the weak sideband above thr; >= 3 bins,
    sb = np.convolve(S, np.ones(3) / 3, "same") / yb; xo = -df - w; m = np.abs(xo) < 1.5   # not reaching beyond 2 kHz (else merged)
    i0 = j0 = j1 = np.where(m)[0][np.argmax(sb[m])]
    while j0 > 0 and sb[j0 - 1] > thr and df[j0 - 1] < -0.7:
        j0 -= 1
    while j1 < len(sb) - 1 and sb[j1 + 1] > thr and df[j1 + 1] < -0.7:
        j1 += 1
    ok = sb[i0] > thr and j1 - j0 >= 2 and max(abs(xo[j0]), abs(xo[j1])) < 2
    return (sorted((xo[j0], xo[j1])) if ok else (np.nan, np.nan)), sb[i0]


def sums(S, w, xa, xb):                                      # same x-range on both sides, bins matched to half a bin
    h = 0.5 * bw / 1e3
    return S[(df - w > xa - h) & (df - w < xb + h)].sum() * bw, S[(-df - w > xa - h) & (-df - w < xb + h)].sum() * bw


rows = []
for r in M["rows"]:
    S = fix(sp[r["k"]]); S = S - np.median(S[(np.abs(df) > 90) & (np.abs(df) < 110)]); (xa, xb), pk = window(S, r["w"], THR)
    Ap, Am = sums(S, r["w"], xa, xb) if np.isfinite(xa) else (np.nan, np.nan)
    Rw = {t: (lambda q: q[0] / q[1] if np.isfinite(q[0]) else np.nan)(sums(S, r["w"], *window(S, r["w"], t * THR)[0])) for t in (0.75, 1.25)}
    rows.append(dict(V=r["V"], k=r["k"], w=r["w"], xa=xa, xb=xb, pk=pk, Ap=Ap, Am=Am, R=Ap / Am, R75=Rw[0.75], R125=Rw[1.25], R_full=r["R"],
                     R_fit=r["R_fit"], th=(r["Ap"] + r["Am"]) / (cc(Ap / Am) ** 2 * M["A0"]), th_full=r["th"], thD=r["thD"], th_fit=r["th_fit"], tot=r["tot"],
                     R_ref=R_duff(r["w"], M["dt"]), dR=d_of(r["w"], Ap / Am), tA=r["tA"]))
V, w, R = (np.array([r[k] for r in rows]) for k in ("V", "w", "R"))
with np.errstate(invalid="ignore"):
    cv = np.array([np.nanmean((np.log(R) - np.log(R_duff(w, d))) ** 2) for d in DG]); dbst = DG[np.nanargmin(cv)]   # rows without window left out
for r in rows:
    r.update(D=r["R"] / r["R_ref"], R_b=R_duff(r["w"], dbst))
print("%s: S/B > %.2f | dw_tone %+.2f (sb_mf) | best single dw from windowed R %+.2f (rms ln R %.2f)" % (LAB, THR, M["dt"], dbst, np.sqrt(np.nanmin(cv))))
print("  V mV  w     window (kHz)  peak S/B |  A+ fW   A- fW      R  (thr x0.75, x1.25) | R_full R_fit R_Duff    D   dw_R | theta (c win) th_full thD")
for r in rows:
    print("  %4.2f %5.2f  [%+.2f, %+.2f]  %4.2f | %7.0f %6.0f %6.1f (%5.1f %5.1f) | %5.2f %5.1f %6.2f %5.2f %5.2f | %5.2f  %5.2f %5.2f" % (
        r["V"], r["w"], r["xa"], r["xb"], r["pk"], r["Ap"], r["Am"], r["R"], r["R75"], r["R125"], r["R_full"], r["R_fit"], r["R_ref"], r["D"], r["dR"],
        r["th"], r["th_full"], r["thD"]))
json.dump(dict(label=LAB, thr=THR, dt=M["dt"], db=dbst, dw_th=hd["dw"], rows=rows), open(os.path.join(SB.HERE, "win_%s.json" % n), "w"), indent=1, default=float)
tl = "#%s (%s), fridge %s" % (n, LAB.split(" ", 1)[1], SB.TMK[n])
# ---- example rows: both sidebands against the outward coordinate, window shaded ----
sel = np.unique(np.linspace(0, len(rows) - 1, min(8, len(rows))).round().astype(int))
fig, ax = plt.subplots(2, 4, figsize=(15, 6.2))
for a, i in zip(ax.flat, sel):
    r = rows[i]; S = fix(sp[r["k"]]); S = S - np.median(S[(np.abs(df) > 90) & (np.abs(df) < 110)])
    for s, c, lab in ((1, "C3", "upper (strong)"), (-1, "C0", "lower (weak)")):
        m = (s * df - r["w"] > -min(2, r["w"] - 0.7)) & (s * df - r["w"] < 3); o = np.argsort(s * df[m])
        a.plot((s * df - r["w"])[m][o], np.maximum(S[m][o], 1e-2), color=c, lw=0.9, label=lab)
    m = (-df - r["w"] > -min(2, r["w"] - 0.7)) & (-df - r["w"] < 3); o = np.argsort(-df[m])
    a.plot((-df - r["w"])[m][o], THR * yb[m][o], "k--", lw=0.8, label="background run" + (" x %.2g" % THR if THR != 1 else ""))
    a.axvspan(r["xa"], r["xb"], color="0.5", alpha=0.25, lw=0)
    a.set(yscale="log", ylim=(0.1, None), title="%s%.2f mV: window %+.2f to %+.2f kHz, $R$=%.1f" % (tl + "\n" if i == sel[0] else "#%s  " % n, r["V"], r["xa"], r["xb"], r["R"]))
    a.title.set_fontsize(8)
ax.flat[0].legend(fontsize=6.5)
for a in ax.flat[len(sel):]:
    a.axis("off")
for a in ax[1]:
    a.set_xlabel(r"outward from the sideband, $x=s(f-f_F)-\omega_j$ (kHz)")
for a in ax[:, 0]:
    a.set_ylabel("PSD minus background (fW/Hz)")
fig.tight_layout(); fig.savefig(os.path.join(SB.HERE, "win_rows_%s.png" % n), dpi=130); plt.close(fig)
# ---- tests ----
Rt, Rb = (np.array([r[k] for r in rows]) for k in ("R_ref", "R_b"))
fig, ax = plt.subplots(2, 2, figsize=(13, 8.4)); ax = ax.flat
for a in ax:
    a.set_xlim(V.min() / 1.25, V.max() * 1.25); a.set_xscale("log"); a.set_xlabel("drive (mV)")
a = ax[0]
a.plot(V, R, "o", color="C3", ms=5, label="$R$ in the windows (S/B > %.2g)" % THR)
a.plot(V, [r["R_full"] for r in rows], "o", color="C3", mfc="none", ms=4, label="$R$ of the full sums (sideband_%s_mf)" % n)
a.plot(V, [r["R_fit"] for r in rows], "x", color="0.5", ms=5, label="$R$ of the earlier fits")
a.fill_between(V, np.minimum(Rt, Rb), np.maximum(Rt, Rb), color="C0", alpha=0.2, lw=0, label=r"Duffing, $\delta\omega$ from %+.2f to %+.2f kHz" % (M["dt"], dbst))
a.plot(V, Rt, "-", color="C0", lw=1.4, label=r"Duffing, $\delta\omega_{\rm tone}$=%+.2f kHz" % M["dt"])
a.plot(V, Rb, "--", color="k", lw=1, label=r"Duffing, best single $\delta\omega$=%+.2f kHz" % dbst)
a.axhline(13.93, color="0.6", ls=":", lw=1); a.set(yscale="log", ylabel="$R=A_+/A_-$", title=tl); a.legend(fontsize=6.5)
a = ax[1]
a.axhspan(1 / 1.2, 1.2, color="C0", alpha=0.12, lw=0, label=r"$\pm20\,\%$")
a.plot(V, R / Rt, "o", color="C3", ms=5, label=r"windows: $R/R_{\rm Duffing}$ at $\delta\omega_{\rm tone}$")
a.plot(V, [r["R_full"] / r["R_ref"] for r in rows], "o", color="C3", mfc="none", ms=4, label="full sums")
a.axhline(1, color="0.4", lw=1); a.set(yscale="log", ylabel=r"$D=R/R_{\rm Duffing}$"); a.legend(fontsize=6.5)
a = ax[2]
a.plot(V, [r["dR"] for r in rows], "o", color="C3", ms=5, label=r"$\delta\omega_R$ (windowed $R$, $\omega_j$)")
a.axhline(hd["dw"], color="0.5", ls="--", lw=1, label=r"$\delta\omega_{\rm th}$ (undriven $f_0$)")
a.axhline(M["dt"], color="C0", ls="-.", lw=1.2, label=r"$\delta\omega_{\rm tone}$ ($\omega_j$ vs tone power)")
a.axhline(dbst, color="k", ls="--", lw=1, label=r"best single $\delta\omega$ (windowed $R$)"); a.set(ylabel=r"$\delta\omega$ (kHz)"); a.legend(fontsize=6.5)
a = ax[3]
a.plot(V, [r["th"] for r in rows], "o", color="C3", ms=5, label=r"$\theta$: full sums, $c$ from the windowed $R$")
a.plot(V, [r["thD"] for r in rows], "s", color="C0", mfc="none", ms=5, label=r"$\theta_{\rm D}$: full sums, $c$ from the Duffing $R$ at $\delta\omega_{\rm tone}$")
a.plot(V, [r["th_full"] for r in rows], "o", color="C3", mfc="none", ms=4, label=r"$\theta$: full sums, $c$ from their own $R$")
a.plot(V, [r["th_fit"] for r in rows], "x", color="0.5", ms=5, label=r"$\theta$ of the earlier fits")
a.axhline(1, color="0.6", ls=":", lw=1); a.set(ylabel=r"$\theta=(A_++A_-)/(c^2A_{\rm th})$", ylim=(0, max(2.0, 1.1 * max(r["th"] for r in rows)))); a.legend(fontsize=6.5)
fig.tight_layout(); fig.savefig(os.path.join(SB.HERE, "win_summary_%s.png" % n), dpi=130); plt.close(fig)
