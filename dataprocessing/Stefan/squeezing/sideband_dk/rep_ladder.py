"""#1 ladder (v2 950-1025) vs its repeat (v2 1032-1183, 'drive..u_rep1/rep2', 9 min = 700 bursts each, started 20 min after #1; same
gates, bg 1187, undriven 1185): ladder maps, and R, theta, n_d, K per run and per 140-burst segment (= one #1 slice), with the definitions
of sb_mf.py / sb_win.py (sums within 90 kHz, tone bridged +-0.7 kHz, R in the window S/B > 1, theta = (A+ + A-)/(c^2 A_th),
K = u(w_j, dw_tone of #1)/n_d, n_d = (tone/A_th)(nbar + 1/2) at 60 mK). Errors: jackknife over 10-burst blocks (w_j and window fixed).
3.42 mV excluded. Read-only sqlite. usage: python rep_ladder.py [plot: figures from rep_ladder.json] -> rep_maps.png, rep_stats.png, rep_ladder.json"""
import os, sys, re, json, datetime, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import burst_view as BV, sb_dk_fit as SB
M1, W1 = (json.load(open(os.path.join(BV.HERE, f))) for f in ("mf_1.json", "win_1.json"))
hd = SB.rows_csv("1 v2 951")[0]; NR = 1 / np.expm1(SB.h * hd["f0"] * 1e6 / (SB.kB * M1["Tref"])) + 0.5; A0, DT, TB, Q = M1["A0"], M1["dt"], 0.7, ("R", "th", "nd", "K")
VS = [round(r["V"], 3) for r in M1["rows"] if abs(r["V"] - 3.418) > 0.005]
cc = lambda R: (R + 1) / (R - 1)
u_of = lambda w, d: (2 * d + np.sqrt(d * d + 3 * w * w)) / 3


def runs(lo, hi, rep):
    out = {}
    for rid, nm in BV.q("SELECT r.run_id, e.name FROM runs r JOIN experiments e ON r.exp_id=e.exp_id WHERE r.run_id BETWEEN ? AND ?", lo, hi):
        m = re.match(r"Spectrum_0\.035_drive(\d+)u%s(_1D)?cs" % rep, nm)
        if m:
            out.setdefault(int(m.group(1)), {})["1D" if m.group(2) else "2D"] = rid
    return dict(sorted(out.items()))


L = {"#1": runs(950, 1025, ""), "rep1": runs(1032, 1183, "_rep1"), "rep2": runs(1032, 1183, "_rep2")}
fs = BV.load(L["#1"][10]["1D"])[0]; S1 = {k: np.array([BV.load(r["1D"])[1] - BV.B for r in v.values()]) for k, v in L.items()}
FT = {k: fs[np.argmax(s.mean(0))] for k, s in S1.items()}; print("tone bin (Hz from #1):", {k: f - FT["#1"] for k, f in FT.items()})
df, bw = (fs - FT["#1"]) / 1e3, np.median(np.diff(fs)); FAR = (np.abs(df) > 90) & (np.abs(df) < 110); yb = BV.B; SUMW = SB.SUMW or 90
if BV.FILT:                                                  # readout filter: sums within 40 kHz, S/B with B/h so it stays (P-N)/N
    z = np.load(os.path.join(SB.SQ, "finite_exc", "out_filter", BV.FILT, "h_%s.npz" % BV.FILT)); yb = BV.B / np.interp(fs, z["fs_Hz"], z["h"])


def prep(y):                                                 # sb_mf.prep: tone bridged, far level removed; tone power
    y = y.copy(); Pt = 0.0
    for s in (1, -1):
        m = (s * df >= 0) & (s * df < TB); lv = np.median(y[(s * df > TB) & (s * df < TB + 0.3)]); Pt += (y[m] - lv).sum() * bw; y[m] = lv
    return y - np.median(y[FAR]), Pt


def window(S, w, thr=1.0):                                   # sb_win.window
    sb = np.convolve(S, np.ones(3) / 3, "same") / yb; xo = -df - w; m = np.abs(xo) < 1.5
    i0 = j0 = j1 = np.where(m)[0][np.argmax(sb[m])]
    while j0 > 0 and sb[j0 - 1] > thr and df[j0 - 1] < -0.7:
        j0 -= 1
    while j1 < len(sb) - 1 and sb[j1 + 1] > thr and df[j1 + 1] < -0.7:
        j1 += 1
    return tuple(sorted((xo[j0], xo[j1]))) if sb[i0] > thr and j1 - j0 >= 2 and max(abs(xo[j0]), abs(xo[j1])) < 2 else (np.nan, np.nan)


def row(S, w=None, win=None):
    y, Pt = prep(S); Ap, Am = y[(np.abs(df) < SUMW) & (df > 0)].sum() * bw, y[(np.abs(df) < SUMW) & (df < 0)].sum() * bw; Sw = S - np.median(S[FAR])
    w = float(df[df > TB][np.argmax(np.convolve(S, np.ones(5) / 5, "same")[df > TB])]) if w is None else w
    win = window(Sw, w) if win is None else win; h = 0.5 * bw / 1e3
    R = Sw[(df - w > win[0] - h) & (df - w < win[1] + h)].sum() / Sw[(-df - w > win[0] - h) & (-df - w < win[1] + h)].sum() if np.isfinite(win[0]) else np.nan
    nd = Pt / A0 * NR
    return dict(w=w, win=win, R=float(R), th=float((Ap + Am) / (cc(R) ** 2 * A0)), nd=float(nd), K=float(u_of(w, DT) / nd))


def jk(B, b):                                                # jackknife over the blocks B of a spectrum, w_j and window of row b
    N = len(B); v = np.array([[row((B.sum(0) - x) / (N - 1), b["w"], b["win"])[k] for k in Q] for x in B])
    return {k: float(np.sqrt((N - 1) / N * ((v[:, i] - v[:, i].mean()) ** 2).sum())) for i, k in enumerate(Q)}


PLOT = "plot" in sys.argv; out = json.load(open(os.path.join(BV.HERE, "rep_ladder.json")))["rows"] if PLOT else {}
for lad, rr in ({} if PLOT else L).items():
    out[lad] = []
    for j, (drv, r) in enumerate(rr.items()):
        if round(drv / 1e3, 3) not in VS:
            continue
        fs2, S = BV.load(r["2D"]); assert np.allclose(fs2, fs); Sg = S - BV.B; Bk = Sg[:len(Sg) // 10 * 10].reshape(-1, 10, len(fs)).mean(1)
        o = row(S1[lad][j]); o.update(V=drv / 1e3, rid=r["1D"], nb=len(Sg), dev=float(np.abs(Sg.mean(0) - S1[lad][j])[np.abs(df) < 15].max() / S1[lad][j][np.abs(df) < 15].max()),
                                       err=jk(Bk, o), seg=[])
        for i in range(0, len(Bk) - 13, 14) if len(Bk) > 14 else ():
            s = row(Bk[i:i + 14].mean(0)); s["err"] = jk(Bk[i:i + 14], s); o["seg"].append(s)
        out[lad].append(o)
        print("%-4s %.2f mV run %d (%d bursts, 1D vs burst mean %.1e): w %.2f R %.1f+-%.1f th %.3f+-%.3f nd %.1f+-%.1f K %.2f+-%.2f | segments K %s" % (
            lad, o["V"], o["rid"], o["nb"], o["dev"], o["w"], o["R"], o["err"]["R"], o["th"], o["err"]["th"], o["nd"], o["err"]["nd"], o["K"], o["err"]["K"],
            " ".join("%.2f" % s["K"] for s in o["seg"])), flush=True)
ck = {round(r["V"], 3): r for r in W1["rows"]}; km = {round(r["V"], 3): r for r in M1["rows"]}
print("check #1 vs win_1/mf_1: max |dR/R| %.1e, |dth| %.1e, |dK/K| %.1e" % tuple(max(abs(f(o)) for o in out["#1"]) for f in (
    lambda o: o["R"] / ck[round(o["V"], 3)]["R"] - 1, lambda o: o["th"] - ck[round(o["V"], 3)]["th"], lambda o: o["K"] / km[round(o["V"], 3)]["K"] - 1)))
summ = {}
for k in Q:
    g = lambda lad: np.array([o[k] for o in out[lad]]); e = lambda lad: np.array([o["err"][k] for o in out[lad]])
    m12 = (g("rep1") + g("rep2")) / 2; s12 = np.hypot(e("rep1"), e("rep2")) / 2
    sg = [(np.array([s[k] for s in o["seg"]]), np.array([s["err"][k] for s in o["seg"]])) for lad in ("rep1", "rep2") for o in out[lad]]
    summ[k] = dict(z12=float(np.sqrt(np.mean(((g("rep1") - g("rep2")) / np.hypot(e("rep1"), e("rep2"))) ** 2))),
                   p12=float(100 * np.sqrt(np.mean(np.log(g("rep1") / g("rep2")) ** 2))),
                   z1r=float(np.sqrt(np.mean(((g("#1") - m12) / np.hypot(e("#1"), s12)) ** 2))), p1r=float(100 * np.sqrt(np.mean(np.log(g("#1") / m12) ** 2))),
                   chi_seg=float(np.mean([np.mean(((a - a.mean()) / b) ** 2) * len(a) / (len(a) - 1) for a, b in sg])),
                   p_seg=float(100 * np.sqrt(np.mean([np.var(np.log(a), ddof=1) for a, b in sg]))),
                   p_err=float(100 * np.median([np.median(b / a) for a, b in sg])), med={lad: float(np.median(g(lad))) for lad in out})
    print("%-3s rep1 vs rep2: z rms %.1f, %.0f %% | #1 vs reps: z rms %.1f, %.0f %% | 97-s segments in a run: chi2/dof %.1f, scatter %.0f %% (noise %.0f %%) | medians %s" % (
        k, summ[k]["z12"], summ[k]["p12"], summ[k]["z1r"], summ[k]["p1r"], summ[k]["chi_seg"], summ[k]["p_seg"], summ[k]["p_err"],
        ", ".join("%s %.3g" % kv for kv in summ[k]["med"].items())))
if not PLOT:
    json.dump(dict(runs=L, dt=DT, A0=A0, NR=NR, rows=out, summary=summ), open(os.path.join(BV.HERE, "rep_ladder.json"), "w"), indent=1, default=float)

# ---- ladder maps: #1, rep1, rep2 and the difference (mean of the repeats minus #1) ----
X = (df > -25) & (df < 40); dv = np.array(list(L["#1"])); assert all(np.array_equal(dv, list(L[k])) for k in L)
lv = np.log10(dv); xe = np.append(df[X] - bw / 2e3, df[X][-1] + bw / 2e3); ed = np.r_[lv[0] - (lv[1] - lv[0]) / 2, (lv[1:] + lv[:-1]) / 2, lv[-1] + (lv[-1] - lv[-2]) / 2]
tm = lambda k: "-".join(datetime.datetime.fromtimestamp(BV.q("SELECT run_timestamp FROM runs WHERE run_id=?", L[k][d]["1D"])[0][0]).strftime("%H:%M") for d in (dv[0], dv[-1]))
Z = {k: s[:, X] - np.median(s[:, FAR], 1)[:, None] for k, s in S1.items()}; vmax = np.percentile(Z["#1"], 99.5)
fig, ax = plt.subplots(2, 2, figsize=(14, 10.5), sharex=True, sharey=True)
for a, (k, ttl) in zip(ax.flat, (("#1", "#1 ladder (v2 951-1025, 97 s per drive, %s)"), ("rep1", "repeat ladder, rep1 (v2 1033-1181, 9 min per drive, %s)"),
                                  ("rep2", "repeat ladder, rep2 (v2 1035-1183, right after each rep1, %s)"))):
    pc = a.pcolormesh(xe, ed, Z[k], cmap="plasma", vmin=0, vmax=vmax); a.set_title(ttl % tm(k), fontsize=9)
fig.colorbar(pc, ax=ax[0, :], pad=0.01, extend="max", label="PSD minus background (fW/Hz)")
d = (Z["rep1"] + Z["rep2"]) / 2 - Z["#1"]; a = ax[1, 1]; lim = np.percentile(np.abs(d), 99)
pc = a.pcolormesh(xe, ed, d, cmap="RdBu_r", vmin=-lim, vmax=lim); fig.colorbar(pc, ax=ax[1, :], pad=0.01, extend="both", label="difference (fW/Hz)")
a.set_title("mean of the two repeats minus #1", fontsize=9)
for a in ax.flat:
    for v in (min(VS), max(VS)):
        a.axhline(np.log10(v * 1e3), color="w" if a is not ax[1, 1] else "k", lw=0.6, ls=":")
for a in ax[1]:
    a.set_xlabel(r"$f-f_F$ (kHz)")
for a in ax[:, 0]:
    a.set_ylabel(r"log$_{10}$(drive / $\mu$V)")
fig.suptitle("#1 and its repeat ladder, same gates, 2-3 Aug 2025 (fridge 33.6-34.1 mK; dotted: drive range of the statistics, 0.55-5.9 mV)", fontsize=10)
fig.savefig(os.path.join(BV.HERE, "rep_maps.png"), dpi=110, bbox_inches="tight"); plt.close(fig)

# ---- R, theta, n_d, K against drive ----
fig, ax = plt.subplots(2, 2, figsize=(12, 8), sharex=True)
for a, k, lab in zip(ax.flat, Q, (r"$R$ (windows S/B > 1)", r"$\theta=(A_++A_-)/(c^2A_{\rm th})$", r"$n_d$ (tone, 60 mK reference)",
                                  r"$K=u/n_d$ (kHz), $\delta\omega_{\rm tone}$=%+.2f kHz" % DT)):
    for lad, c, f, mk, nm in (("#1", "k", 1 / 1.04, "o", "#1 ladder (140 bursts)"), ("rep1", "C0", 1.0, "s", "rep1 (700 bursts)"), ("rep2", "C3", 1.04, "s", "rep2 (700 bursts)")):
        rows = [o for o in out[lad] if np.isfinite(o["R"])]; V = np.array([o["V"] for o in rows])     # only where the window exists (as R, theta)
        for o in out[lad]:
            sg = [s for s in o["seg"] if np.isfinite(s["R"])]
            if sg:
                a.plot(o["V"] * f * np.ones(len(sg)), [s[k] for s in sg], ".", color=c, ms=3, alpha=0.6)
        a.errorbar(V * f, [o[k] for o in rows], [o["err"][k] for o in rows], fmt=mk, color=c, mfc="none" if lad != "#1" else c, ms=5,
                   label=nm + ("; dots: 140-burst segments" if lad == "rep2" else ""))
    a.set(xscale="log", ylabel=lab); a.set_yscale("log" if k in ("R", "nd") else "linear")
    if k in ("th", "K"):
        a.set_ylim(0, None)
ax[0, 0].legend(fontsize=7); ax[0, 0].set_title("#1 and its repeat ladder, fridge 34 mK; errors: jackknife over 10-burst blocks", fontsize=9)
for a in ax[1]:
    a.set_xlabel("drive (mV)")
fig.tight_layout(); fig.savefig(os.path.join(BV.HERE, "rep_stats.png"), dpi=110); plt.close(fig)
