"""#1 (v2 951, fridge 34 mK): theta = (A+ + A-)/(c^2 A0) of memo sideband_1_win (full sums of sb_mf.py, c from the windowed R of
sb_win.py) applied to the stochastic Duffing fits' own spectra: the no-heating reference (model noise level = reference at every drive).
Synthetic measurement of a row = data with P replaced by mu: N + floor + fitted per-slice background (d2fit.mu_of) + A_T S, plus the tone
A_T coh in the f_F bin; same stored 70.4 Hz bins, index-aligned (model x = f - f_F(zurich), estimator df = f - f_F(find_tone), 10 Hz
apart; S = 0 beyond +-62.8 kHz, so the far level holds no model power). A0_model = 10-30 uV rows, each summed like run 1185, averaged.
The estimator functions reproduce mf_1.json / win_1.json on the measured spectra (printed). Model windows: 'own' = sb_win's S/B > 1
window on the model spectrum (often none), main columns = the data's window x-range at the model's own w_j. v5 = all_TDflat7 (flat bg:
removed by the far level, i.e. mode only), v4 = all_TD_bg7 (5 Gaussians), v4m = v4 without its background. 3.418 mV dropped (rule).
usage: python theta_model.py -> out_v1/theta_model.csv, theta_model.png
FE_FILTER=emp: fits from and outputs to fe_data.OUT (out_filter/emp/v1), v5 only (TD_bg7 not refitted); mf/win json from sb_dk_fit.HERE;
sums within +-40 kHz; model P - N divided by h (mu_of holds h), yb/h in the S/B window."""
import os, sys, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); SBD = os.path.join(os.path.dirname(HERE), "sideband_dk")
sys.path.insert(0, SBD)
import sb_dk_fit as SB, fe_data as FD
KF, LAB, OUT = SB.KF, "1 v2 951", FD.OUT                                                # OUT: out_v1, or out_filter/<FE_FILTER>/v1
_, db, bg, ids, tid, _, opt = [d for d in KF.DATASETS if d[0] == LAB][0]; assert not opt.get("excl_kHz")      # no fixed lines to bridge in #1
x0, sp0, drives, x_th, y_th, _ = KF.cached(os.path.basename(db)[:-3], db, bg, ids, tid); fF = KF.find_tone(x0, sp0)[0]
x, sp = SB.bin70(x0, sp0 * 1e15); yth = SB.bin70(x0, np.interp(x0, x_th, y_th) * 1e15)[1]
df, bw = (x - fF) * 1e3, np.median(np.diff(x)) * 1e6; FAR = (np.abs(df) > 90) & (np.abs(df) < 110)
M, W = (json.load(open(os.path.join(SB.HERE, f))) for f in ("mf_1.json", "win_1.json"))       # SB.HERE: sideband_dk (filter mode: its out_filter/<FILT>)
E = {k: json.load(open(os.path.join(OUT, "all_%s.json" % k))) for k in ("TDflat7",) + (() if SB.FILT else ("TD_bg7",))}   # TD_bg7 not refitted with the filter
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "..", "..", "simulations")))
sys.argv = ["thermal_duffing_fit.py", "x", "rows=" + ",".join(str(o["uV"]) for o in E["TDflat7"]["rows"]), "bg=flat"]
import thermal_duffing_fit as T                                                     # data preparation and mu_of only, no simulation
xf, _, _, _, RR, _ = T.prepare(); yb = RR[0]["N"]; it = int(np.argmin(np.abs(xf)))  # yb: background run 1187 (sb_win)
yb = yb if RR[0].get("h") is None else yb / RR[0]["h"]                              # filter mode: S/B against yb/h (as sb_win)
assert len(xf) == len(df) and np.ptp(xf - df) < 1e-6 and df[it] == 0


def prep(y, TB=0.7):                                          # sb_mf.prep: tone bridged on each side, minus the far level
    y = y.copy()
    for s in ((1, -1) if TB else ()):
        m = (s * df >= 0) & (s * df < TB); y[m] = np.median(y[(s * df > TB) & (s * df < TB + 0.3)])
    return y - np.median(y[FAR])


AB = lambda y, B=SB.SUMW or 90: (y[(np.abs(df) < B) & (df > 0)].sum() * bw, y[(np.abs(df) < B) & (df < 0)].sum() * bw)   # filter mode: +-40 kHz
A0of = lambda y: sum(AB(prep(y, 0)))
cc = lambda R: (R + 1) / (R - 1)


def window(S, w, thr=1.0):                                    # sb_win.window
    sb = np.convolve(S, np.ones(3) / 3, "same") / yb; xo = -df - w; m = np.abs(xo) < 1.5
    i0 = j0 = j1 = np.where(m)[0][np.argmax(sb[m])]
    while j0 > 0 and sb[j0 - 1] > thr and df[j0 - 1] < -0.7:
        j0 -= 1
    while j1 < len(sb) - 1 and sb[j1 + 1] > thr and df[j1 + 1] < -0.7:
        j1 += 1
    return sorted((xo[j0], xo[j1])) if sb[i0] > thr and j1 - j0 >= 2 and max(abs(xo[j0]), abs(xo[j1])) < 2 else (np.nan, np.nan)


def est(y, A0, win=None):                                     # w, full sums as sb_mf; window (own or given), windowed R, theta as sb_win
    ys = np.convolve(y, np.ones(5) / 5, "same"); w = float(df[df > 0.7][np.argmax(ys[df > 0.7])])
    Ap, Am = AB(prep(y)); S = y - np.median(y[FAR]); xa, xb = win or window(S, w); h = 0.5 * bw / 1e3
    ap, am = (S[(s * df - w > xa - h) & (s * df - w < xb + h)].sum() * bw for s in (1, -1))
    R = ap / am if np.isfinite(xa) else np.nan
    return dict(w=w, Ap=Ap, Am=Am, xa=xa, xb=xb, ap=ap, am=am, R=R, c2=cc(R) ** 2, tot=(Ap + Am) / A0, th=(Ap + Am) / (cc(R) ** 2 * A0))


A0 = A0of(yth); dev = [abs(A0 / M["A0"] - 1)]                 # ---- validation on the measured spectra ----
for r, q in zip(M["rows"], W["rows"]):
    e = est(sp[r["k"]], A0)
    dev += [abs(e[k] / r[k] - 1) for k in ("w", "Ap", "Am")] + [abs(e[k] / q[k] - 1) for k in ("xa", "xb", "R", "th")] + [abs(e["ap"] / q["Ap"] - 1), abs(e["am"] / q["Am"] - 1)]
LOW = [10, 12, 14, 17, 21, 25, 30]; a0d = [A0of(sp[list(drives).index(u)]) for u in LOW]
print("validation (%d rows, w, A+, A-, A0, window, windowed sums, R, theta): max relative deviation %.1e" % (len(M["rows"]), max(dev)))
print("data A0: run 1185 %.0f fW; 10-30 uV rows summed the same way %.0f +- %.0f fW (x %.3f)" % (A0, np.mean(a0d), np.std(a0d), np.mean(a0d) / A0))


def synth(name, r, o, bg=True):                               # P - N of the synthetic measurement
    p = E[name]["params"]; S = np.array(o["S"]); T.DF.BGN = "flat" if "flat" in name else 5
    y = (T.DF.mu_of(p, r, S, xf) if bg else r["N"] + r["floor"] + p["A_T"] * 1e3 * S) - r["N"]
    y = y / r["h"] if bg and r.get("h") is not None else y; y[it] += p["A_T"] * 1e3 * o["coh"] / bw   # filter mode: mu_of holds h -> input-referred
    return y


rows = [q for q in W["rows"] if np.isfinite(q["th"]) and round(q["V"] * 1e3) != 3418]
MOD = [m for m in [("v5", "TDflat7", True), ("v4", "TD_bg7", True), ("v4m", "TD_bg7", False)] if m[1] in E]; res = {}
for tag, name, bg in MOD:
    assert all(r["drives"][0] == o["uV"] for r, o in zip(RR, E[name]["rows"]))
    Y = {o["uV"]: synth(name, r, o, bg) for r, o in zip(RR, E[name]["rows"])}; a0 = [A0of(Y[u]) for u in LOW]; u_ = lambda q: round(q["V"] * 1e3)
    res[tag] = [(est(Y[u_(q)], np.mean(a0), (q["xa"], q["xb"])), est(Y[u_(q)], np.mean(a0))) for q in rows]
    print("%-3s %s%s: A0_model %.0f +- %.0f fW over the 7 rows (A_T %.1f k fW)" % (tag, name, "" if bg else " without its background", np.mean(a0), np.std(a0), E[name]["params"]["A_T"]))
C = ["V_mV", "data_w", "data_th", "data_R", "data_c2", "data_tot"] + ["%s_%s" % (t, k) for t, _, _ in MOD for k in ("w", "th", "R", "c2", "tot", "th_own", "R_own")]
D = [[q["V"], q["w"], q["th"], q["R"], cc(q["R"]) ** 2, q["tot"]] + sum(([a["w"], a["th"], a["R"], a["c2"], a["tot"], b["th"], b["R"]] for t, _, _ in MOD
                                                                       for a, b in [res[t][i]]), []) for i, q in enumerate(rows)]
np.savetxt(os.path.join(OUT, "theta_model.csv"), D, delimiter=",", header=",".join(C), comments="", fmt="%.5g")
print("  V mV | data: th    R     c2   tot  | " + " | ".join("%s: th    R     c2   tot  (own: th   R)" % t for t, _, _ in MOD))
for d in D:
    print("  %5.3f | %5.3f %5.2f %5.3f %5.3f | " % tuple(d[:1] + d[2:6]) + " | ".join("%5.3f %5.2f %5.3f %5.3f  (%5.3f %5.2f)" % tuple(d[7 + 7 * j:13 + 7 * j]) for j in range(len(MOD))))
# ---- figure ----
V = np.array([q["V"] for q in rows]); col = {c: j for j, c in enumerate(C)}; D = np.array(D)
ST = {"v5": dict(color="C0", ls="-", marker="s", label="model v5 (TDflat7; flat bg cancels: mode only)"),
      "v4": dict(color="k", ls="--", marker="D", label="model v4 (TD_bg7) + its fitted per-slice background"),
      "v4m": dict(color="0.55", ls=":", marker="^", label="model v4, mode only (background left out)")}
fig, ax = plt.subplots(1, 3, figsize=(16, 5.4))
for a, k, yl in zip(ax, ("th", "tot", "c2"), (r"$\theta=(A_++A_-)/(c^2A_0)$", r"$(A_++A_-)/A_0$ (full sums)", r"$c^2=((R+1)/(R-1))^2$, windowed $R$")):
    for t in res:
        a.plot(V, D[:, col["%s_%s" % (t, k)]], ms=5, lw=1.3, **ST[t])
        if k != "tot" and np.isfinite(D[:, col["%s_th_own" % t]]).any():
            yo = D[:, col["%s_th_own" % t]] if k == "th" else cc(D[:, col["%s_R_own" % t]]) ** 2
            a.plot(V, yo, ls="none", marker=ST[t]["marker"], color=ST[t]["color"], mfc="none", ms=11, mew=1.2,
                   label="large open: same model, its own S/B > 1 window (where one exists)" if t == "v4" or len(res) == 1 else None)
    a.plot(V, D[:, col["data_" + k]], "o", color="C3", ms=7, label=r"data #1 (sideband_1_win; $A_0$ = run 1185)", zorder=5)
    if k != "tot":
        a.axhline(1, color="0.6", lw=0.8, ls=":")
    a.set(xscale="log", xlabel="drive (mV)", ylabel=yl, xlim=(0.45, 7.2)); a.set_xticks([0.5, 1, 2, 5]); a.set_xticklabels(["0.5", "1", "2", "5"])
ax[0].set_ylim(*((None, None) if SB.FILT else (0.45, 1.2))); fig.legend(*ax[0].get_legend_handles_labels(), loc="lower center", ncol=3, fontsize=8.5, frameon=False)
ax[0].set_title("(a) sideband temperature; models: windowed R over the data's window x-range", fontsize=9)
ax[1].set_title("(b) full sums: model $A_0$ = its 10-30 uV rows summed like run 1185", fontsize=9); ax[2].set_title("(c) the divisor $c^2$", fontsize=9)
fig.suptitle("#1 (v2 951), fridge 34 mK%s: the theta estimator applied to the stochastic Duffing fits' own spectra (noise level fixed: no heating)"
             % (", readout filter divided out" if SB.FILT else ""), fontsize=11)
fig.tight_layout(rect=(0, 0.1, 1, 1)); fig.savefig(os.path.join(OUT, "theta_model.png"), dpi=130); plt.close(fig)
