"""#1, orbit-ensemble (Jacobi) fit with the detuning free per slice (the mode may drift between slices, as in delta_free_fit_v2), shared k1, gamma,
c and gain, flat background, seven slices; optionally the strong and weak side peaks weighted W_PEAK times in the Whittle term (pairs of bins
within HW kHz of the peaks tracked in the data, stageA_1.json). Orbits and line shapes: jacobi_fit.row with weights B (local T0) or V (flux
balance). Every slice kept monostable (delta below the bifurcation value for its drive). Search on 4000 orbits, final evaluation on 8000.
usage: python jacobi_dfree.py fit B|V [peaks]   -> out_jacobi/fit_JBd_<B|V>[_peaks].json
       python jacobi_dfree.py plot               -> out_jacobi/jacobi_dfree_<B|V>.png, jacobi_dfree_delta.png"""
import os, sys, json, math, time, datetime, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ARGS = sys.argv[1:]; sys.argv = ["jacobi_fit.py", "fit"]                    # jacobi_fit: thermal_duffing_fit with the seven rows, flat background
import jacobi_fit as J
T, DF, FD = J.T, J.DF, J.FD
OUT, JOUT = FD.OUT, FD.JOUT                     # out_v1 / out_jacobi, or out_filter/<FE_FILTER>/...
W_PEAK, HW, MARG = 10.0, 1.0, 0.99               # MARG: every slice kept below MARG x its bifurcation detuning (all steps)
dmax = lambda k1, c, V: (1.5 * math.sqrt(3) * c * V * math.sqrt(k1)) ** (2 / 3)   # delta at the bifurcation, e = c V


def peakw(x, R):
    Wp = {round(o["drive_mV"], 3): o["main"]["x0"] for o in json.load(open(os.path.join(FD.INP, "stageA_1.json")))["rows"] if o.get("main")}
    return [np.where((abs(x - Wp[round(r["V"], 3)]) < HW) | (abs(x + Wp[round(r["V"], 3)]) < HW), W_PEAK, 1.0) for r in R], Wp


def rowL(p, r, s, x, bw, tw, pw, emph):
    """one slice as d2fit.nll (Whittle on pairs of bins + 3% tone term); Whittle weighted by the peak weights if emph"""
    S, coh, n2 = s; mu = DF.mu_of(p, r, S, x); u = r["use"]
    Pm, mm, vm = DF.pairs(r["P"], u), DF.pairs(mu, u), DF.pairs(r["var"], u) / 2
    d = mm ** 2 / vm * (np.log(np.maximum(mm, 1e-6) / Pm) + Pm / np.maximum(mm, 1e-6) - 1); wp = DF.pairs(pw, u); pk = wp > 1
    mt = p["A_T"] * 1e3 * (coh + np.sum(S[tw]) * bw); Lt = 0.5 * ((mt - r["tone"]) / (0.03 * max(abs(r["tone"]), 1e3))) ** 2
    return float(np.sum((wp if emph else 1.0) * d)) + Lt, dict(label=r["label"], whittle=float(d.sum()), nbins=int(len(d)), peak=float(d[pk].sum()),
                                                            npeak=int(pk.sum()), tone=Lt, tone_ratio=mt / r["tone"])


def fit(wt, emph):
    from scipy.optimize import minimize, minimize_scalar
    x, bw, use, tw, R, IV = T.prepare(); win = (x > DF.XLO - 1) & (x < DF.XHI + 1); PW = peakw(x, R)[0]
    st = next((a.split("=", 1)[1] for a in ARGS if a.startswith("start=")), None); NR = 15 if st else 5   # continue from a saved fit
    hist, t0 = [], time.time()
    if st:
        S0 = json.load(open(os.path.join(JOUT, st))); sh = {k: S0["params"][k] for k in ("k1", "gamma", "c")}; AT = S0["params"]["A_T"]
        dl = np.array([min(d, 0.995 * MARG * dmax(sh["k1"], sh["c"], r["V"])) for d, r in zip(S0["delta"], R)])
        hist = [] if FD.FILT else S0.get("history", [])           # filter mode: a new objective, so a fresh history
    else:
        J0 = json.load(open(os.path.join(JOUT, "fit_JB_flat7.json")))["params"]; sh = {k: J0[k] for k in ("k1", "gamma", "c")}; AT = J0["A_T"]
        dl = np.array([min(J0["delta"], 0.999 * dmax(sh["k1"], sh["c"], r["V"])) for r in R])
    def spec(sh, d, r, nn=4000, nc=500):
        S = np.zeros(len(x)); s, coh, n2, dg = J.row(d, sh["k1"], sh["gamma"], sh["c"] * r["V"], x[win], bw, n=nn, nc=nc, wt=wt); S[win] = s
        return (S, coh, n2), dg
    def total(sh, dl, nn=4000, nc=500):
        if any(d >= MARG * dmax(sh["k1"], sh["c"], r["V"]) for d, r in zip(dl, R)):
            return 1e12, None, None
        ss = [spec(sh, d, r, nn, nc) for d, r in zip(dl, R)]
        f = lambda la: sum(rowL(dict(sh, A_T=math.exp(la)), r, s[0], x, bw, tw, pw, emph)[0] for r, s, pw in zip(R, ss, PW))
        q = minimize_scalar(f, bounds=(0.0, 8.0), method="bounded", options=dict(xatol=1e-5)); return float(q.fun), math.exp(q.x), ss
    L, AT, _ = total(sh, dl); best = (L, dict(sh), dl.copy(), AT); quiet, conv = 0, False
    for rd in range(NR):
        d_before = dl.copy()
        for i, r in enumerate(R):        # delta of each slice (shared parameters and gain fixed): grid +-1.5 kHz incl. the current value, then
            p = dict(sh, A_T=AT); hi = 0.9999 * MARG * dmax(sh["k1"], sh["c"], r["V"])   # refinement; accepted only if it lowers this slice's term
            g = lambda d: rowL(p, r, spec(sh, d, r)[0], x, bw, tw, PW[i], emph)[0]; g0 = g(dl[i])
            grid = np.unique(np.r_[np.clip(dl[i] + np.arange(-1.5, 1.501, 0.1), -1.0, hi), dl[i]]); v = np.array([g(d) for d in grid]); k = int(v.argmin())
            q = minimize_scalar(g, bounds=(grid[max(k - 1, 0)], grid[min(k + 1, len(grid) - 1)]), method="bounded", options=dict(xatol=2e-4))
            cand = min([(g0, dl[i]), (v[k], grid[k]), (q.fun, q.x)]); dl[i] = cand[1]
        def f(z):                        # shared parameters plus a common shift s of all deltas (moves along the correlated valley)
            s2 = dict(k1=math.exp(z[0]), gamma=math.exp(z[1]), c=math.exp(z[2])); v, A, _ = total(s2, dl + z[3]); hist.append(dict(s2, A_T=A, L=v, s=z[3], round=rd)); return v
        z0 = np.r_[np.log([sh["k1"], sh["gamma"], sh["c"]]), 0.0]
        q = minimize(f, z0, method="Nelder-Mead", options=dict(maxiter=200, xatol=1e-4, fatol=0.05,
                                                               initial_simplex=np.vstack([z0] + [z0 + st_ * e for st_, e in zip((0.1, 0.1, 0.1, 0.3), np.eye(4))])))
        sh = dict(k1=math.exp(q.x[0]), gamma=math.exp(q.x[1]), c=math.exp(q.x[2])); dl = dl + q.x[3]; L, AT, _ = total(sh, dl)
        print("round %d  %.0f s  L %.1f  A_T %.1f  %s  shift %+.3f  delta %s" % (rd, time.time() - t0, L, AT, {k: round(v, 4) for k, v in sh.items()}, q.x[3],
              np.round(dl, 3).tolist()), flush=True)
        gain = best[0] - L
        if L < best[0]:
            best = (L, dict(sh), dl.copy(), AT)
        quiet = quiet + 1 if (gain < max(2.0, 3e-5 * L) and abs(q.x[3]) < 2e-3 and np.max(abs(dl - d_before)) < 5e-3) else 0
        if quiet >= 2:                                              # converged: two quiet rounds in a row
            conv = True; break
    L, sh, dl, AT = best; L4 = L
    L, AT, ss = total(sh, dl, nn=8000, nc=1000); p = dict(sh, A_T=AT); parts = [rowL(p, r, s[0], x, bw, tw, pw, emph)[1] for r, s, pw in zip(R, ss, PW)]
    nb = sum(q["nbins"] for q in parts); npk = sum(q["npeak"] for q in parts)
    out = dict(name="JBd_%s%s" % (wt, "_peaks" if emph else ""), weights=wt, peaks=dict(W=W_PEAK, hw_kHz=HW) if emph else None, params=p,
               delta=dl.tolist(), dmax=[dmax(sh["k1"], sh["c"], r["V"]) for r in R], L=L, parts=parts, misfit=sum(q["whittle"] for q in parts) / nb,
               misfit_peaks=sum(q["peak"] for q in parts) / npk, misfit_rest=(sum(q["whittle"] - q["peak"] for q in parts)) / (nb - npk),
               rows=[dict(label=r["label"], V=r["V"]) for r in R], model=[dict(label=r["label"], S=s[0][0].tolist(), coh=s[0][1], n2=s[0][2]) for r, s in zip(R, ss)],
               diag=[s[1] for s in ss], history=hist[::3], seconds=time.time() - t0, converged=conv, L_search_4000=L4, margin=MARG)
    json.dump(out, open(os.path.join(JOUT, "fit_%s.json" % out["name"]), "w"), default=float)
    print("%s: misfit %.2f per bin (peaks %.2f, rest %.2f), L %.1f (4000 orbits %.1f), converged %s, %s, delta %s, delta/delta_b %s" % (
        out["name"], out["misfit"], out["misfit_peaks"], out["misfit_rest"], L, L4, conv, {k: round(v, 4) for k, v in p.items()}, np.round(dl, 3).tolist(),
        np.round(dl / np.array(out["dmax"]), 3).tolist()))
    for q in parts:
        print("  %-9s misfit %.2f  peaks %.2f  tone %.2f" % (q["label"], q["whittle"] / q["nbins"], q["peak"] / max(q["npeak"], 1), q["tone_ratio"]))


def plot():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    x, bw, use, tw, R, IV = T.prepare(); PW, Wp = peakw(x, R); V5 = J.V5; w = (x > -15) & (x < 30)
    DAY = datetime.datetime.fromtimestamp(FD.ladder()[0]["t_start"]).strftime("%Y-%m-%d")
    TL = next("fridge %.0f mK" % (1e3 * float(l.split()[2])) for l in open(os.path.join(FD.HERE, *[".."] * 4, "minmaxtemp_triton2_CD12_B5_F4.txt")) if l.split()[0] == DAY) + (", readout filter divided out" if FD.FILT else "")
    F = {k: json.load(open(os.path.join(JOUT, "fit_JBd_%s.json" % k))) for k in ("B", "B_peaks", "V", "V_peaks")}
    for wt in ("B", "V"):
        fig, ax = plt.subplots(7, 2, figsize=(15, 15), gridspec_kw=dict(width_ratios=[1.6, 1]))
        for i, r in enumerate(R):
            y = DF.inp(r, r["P"]); wv = Wp[round(r["V"], 3)]; cur = [("stochastic fit v5 (common $\\delta$)", "C3", V5["params"], V5["model"][i]["S"])]
            cur += [(lb, cl, F[k]["params"], F[k]["model"][i]["S"]) for k, lb, cl in ((wt, "orbits %s, $\\delta$ per slice" % wt, "C0"),
                                                                                       (wt + "_peaks", "orbits %s, $\\delta$ per slice, peaks x%g" % (wt, W_PEAK), "C2"))]
            for a, lo, hi in ((ax[i, 0], -15, 30), (ax[i, 1], -wv - 2, 2 * wv + 2)):
                k = (x > lo) & (x < hi)
                a.semilogy(x[k], np.maximum(y[k], 0.05), color="k", lw=0.6, label="data")
                for lb, cl, p, S in cur:
                    m = DF.inp(r, DF.mu_of(p, r, np.array(S), x)); a.semilogy(x[k], np.where(r["use"], m, np.nan)[k], color=cl, lw=1.0, label=lb)
                for l0, h0 in IV + [(-0.7, 0.7)]:
                    if h0 > lo and l0 < hi:
                        a.axvspan(l0, h0, color="0.9", lw=0, zorder=0)
                for c0 in (wv, -wv):
                    a.axvspan(c0 - HW, c0 + HW, color="C1", alpha=0.12, lw=0, zorder=0)
                a.set(xlim=(lo, hi), ylim=(0.3, 2 * max(y[k & ~tw].max(), 3)))
            q, qp = F[wt]["parts"][i], F[wt + "_peaks"]["parts"][i]
            ax[i, 0].text(0.01, 0.83, "%s   $\\delta$ = %.2f / %.2f kHz   misfit %.1f / %.1f (peaks %.0f / %.0f) per bin" % (
                r["label"], F[wt]["delta"][i], F[wt + "_peaks"]["delta"][i], q["whittle"] / q["nbins"], qp["whittle"] / qp["nbins"],
                q["peak"] / q["npeak"], qp["peak"] / qp["npeak"]), transform=ax[i, 0].transAxes, fontsize=8.5)
        ax[0, 0].legend(loc="upper right", fontsize=7.5); ax[-1, 0].set_xlabel("offset from drive frequency (kHz)"); ax[-1, 1].set_xlabel("offset (kHz), zoom on the side peaks")
        fig.supylabel("signal (fW/Hz)")
        fig.suptitle("#1, %s: orbit ensemble (%s weights) with the detuning free per slice, without and with the side peaks weighted %gx (orange: +-%g kHz); "
                     "grey: masked; text: blue / green" % (TL, wt, W_PEAK, HW), fontsize=10)
        fig.tight_layout(); fig.savefig(os.path.join(JOUT, "jacobi_dfree_%s.png" % wt), dpi=105); plt.close(fig)
    A = json.load(open(os.path.join(OUT, "all_TDflatd.json"))); Vv = np.array([r["V"] for r in R])
    fig, a = plt.subplots(figsize=(10, 4.2))
    a.plot(Vv, [o["delta"] for o in A["rows"] if o["uV"] in [int(round(v * 1e3)) for v in Vv]], "ks-", label="stochastic, $\\delta$ per slice (%s)" % ("with $h$" if FD.FILT else "delta_free_fit_v2"))
    for k, cl, mk in (("B", "C0", "o-"), ("B_peaks", "C0", "o--"), ("V", "C2", "^-"), ("V_peaks", "C2", "^--")):
        d, dm = np.array(F[k]["delta"]), np.array(F[k]["dmax"]); a.plot(Vv, d, mk, color=cl, mfc="none" if "peaks" in k else cl, label="orbits " + k.replace("_peaks", ", peaks x%g" % W_PEAK))
        a.plot(Vv[d > 0.985 * dm], d[d > 0.985 * dm], "x", color="r", ms=9)
    a.set(xscale="log", xlabel="drive (mV)", ylabel="$\\delta$ (kHz)", title="#1, %s:%sfitted detuning per slice (red x: at the 0.99 bifurcation margin)" % (TL, "\n" if FD.FILT else " ")); a.grid(alpha=0.3)
    a.legend(fontsize=7.5, loc="center left", bbox_to_anchor=(1.01, 0.5)); fig.tight_layout(); fig.savefig(os.path.join(JOUT, "jacobi_dfree_delta.png"), dpi=120); plt.close(fig)


def allrows():
    T.ROWS = [r["drive_uV"] for r in FD.ladder() if r["drive_uV"] != 3418]; return T.prepare()   # every slice as its own driven row


def tracked():
    return {round(o["drive_mV"], 3): o["main"]["x0"] for o in json.load(open(os.path.join(FD.INP, "stageA_1.json")))["rows"] if o.get("main")}


def allslices(k):
    """orbit fit fit_JBd_<k>.json on every slice: the seven fitted slices keep their delta, every other slice gets its own (shared parameters and
    gain fixed, below MARG x its bifurcation detuning; 0.1-kHz grid from -1 kHz, then refinement; peak weights only where a peak is tracked)
    -> out_jacobi/all_JBd_<k>.json"""
    from scipy.optimize import minimize_scalar
    x, bw, use, tw, R, IV = allrows(); win = (x > DF.XLO - 1) & (x < DF.XHI + 1); Wp = tracked(); t0 = time.time()
    F = json.load(open(os.path.join(JOUT, "fit_JBd_%s.json" % k))); p, wt, emph = F["params"], F["weights"], F["peaks"] is not None
    fitted = {round(r["V"], 3): d for r, d in zip(F["rows"], F["delta"])}; out = []
    for r in R:
        V = round(r["V"], 3); w = Wp.get(V); pw = np.where((abs(x - w) < HW) | (abs(x + w) < HW), W_PEAK, 1.0) if w else np.ones(len(x))
        def g(d, nn=4000, nc=500):
            s, coh, n2, dg = J.row(d, p["k1"], p["gamma"], p["c"] * r["V"], x[win], bw, n=nn, nc=nc, wt=wt); S = np.zeros(len(x)); S[win] = s
            return rowL(p, r, (S, coh, n2), x, bw, tw, pw, emph and w is not None) + ((S, coh, n2),)
        db = dmax(p["k1"], p["c"], r["V"]); hi = 0.9999 * MARG * db
        if V in fitted:
            d = fitted[V]
        else:
            grid = np.r_[np.arange(-1.0, hi, 0.1), hi]; v = [g(q)[0] for q in grid]; i = int(np.argmin(v))
            q = minimize_scalar(lambda d: g(d)[0], bounds=(grid[max(i - 1, 0)], grid[min(i + 1, len(grid) - 1)]), method="bounded", options=dict(xatol=2e-4))
            d = q.x if q.fun < v[i] else grid[i]
        L, part, s = g(d, 8000, 1000)
        out.append(dict(label=r["label"], V=r["V"], uV=r["drives"][0], fitted=V in fitted, delta=float(d), dmax=float(db), at_margin=bool(d > 0.995 * MARG * db),
                        S=s[0].tolist(), coh=s[1], n2=s[2], misfit=part["whittle"] / part["nbins"], peak=part["peak"] / part["npeak"] if part["npeak"] else None,
                        tone=part["tone_ratio"]))
        print("%-9s delta %.3f (bound %.3f)%s  misfit %.2f" % (r["label"], d, MARG * db, "  AT MARGIN" if out[-1]["at_margin"] else "", out[-1]["misfit"]), flush=True)
    json.dump(dict(name=k, params=p, weights=wt, peaks=F["peaks"], rows=out, seconds=time.time() - t0), open(os.path.join(JOUT, "all_JBd_%s.json" % k), "w"), default=float)


def plot_all():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    x, bw, use, tw, R, IV = allrows(); Wp = tracked()
    S5 = dict(J.V5["params"], **(json.load(open(os.path.join(OUT, "all_TDflatd.json")))["params"] if FD.FILT else {}))   # filter mode: the delta-per-slice fit's own shared parameters
    DAY = datetime.datetime.fromtimestamp(FD.ladder()[0]["t_start"]).strftime("%Y-%m-%d")
    TL = next("fridge %.0f mK" % (1e3 * float(l.split()[2])) for l in open(os.path.join(FD.HERE, *[".."] * 4, "minmaxtemp_triton2_CD12_B5_F4.txt")) if l.split()[0] == DAY) + (", readout filter divided out" if FD.FILT else "")
    A = {o["uV"]: o for o in json.load(open(os.path.join(OUT, "all_TDflatd.json")))["rows"]}; DS = {k: json.load(open(os.path.join(JOUT, "all_JBd_%s.json" % k))) for k in ("V", "V_peaks")}
    O = {k: {o["uV"]: o for o in v["rows"]} for k, v in DS.items()}; P = {k: v["params"] for k, v in DS.items()}
    Vb = lambda d, k1, c: 2 * d ** 1.5 / (3 * c * math.sqrt(3 * k1)) if d > 0 else 0.0
    ok = lambda o: o["fitted"] or not (o["at_margin"] or o["delta"] < -0.95 or o["delta"] > 0.97 * MARG * o["dmax"])   # inside the search range, off the bound
    pages = np.array_split(np.arange(len(R)), 6)
    for pg, idx in enumerate(pages, 1):
        fig, ax = plt.subplots(len(idx), 2, figsize=(15, 2.2 * len(idx)), gridspec_kw=dict(width_ratios=[1.6, 1]), squeeze=False)
        for j, i in enumerate(idx):
            r = R[i]; uv = r["drives"][0]; y = DF.inp(r, r["P"]); w = Wp.get(round(r["V"], 3)); st = A[uv]
            cur = [("stochastic, $\\delta$ per slice", "C3", S5, st["S"], True)] + [(lb, cl, P[k], O[k][uv]["S"], ok(O[k][uv])) for k, cl, lb in (
                ("V", "C0", "orbits V, $\\delta$ per slice"), ("V_peaks", "C2", "orbits V, $\\delta$ per slice, peaks x%g" % W_PEAK))]
            for a, (lo, hi) in ((ax[j, 0], (-15, 30)), (ax[j, 1], (-w - 2, 2 * w + 2) if w else (-6, 8))):
                kk = (x > lo) & (x < hi); a.semilogy(x[kk], np.maximum(y[kk], 0.05), color="k", lw=0.6, label="data")
                for lb, cl, p, S, show in cur:
                    if show:
                        m = DF.inp(r, DF.mu_of(p, r, np.array(S), x)); a.semilogy(x[kk], np.where(r["use"], m, np.nan)[kk], color=cl, lw=1.0, label=lb)
                for l0, h0 in IV + [(-0.7, 0.7)]:
                    if h0 > lo and l0 < hi:
                        a.axvspan(l0, h0, color="0.9", lw=0, zorder=0)
                for c0 in ((w, -w) if w else ()):
                    a.axvspan(c0 - HW, c0 + HW, color="C1", alpha=0.12, lw=0, zorder=0)
                a.set(xlim=(lo, hi), ylim=(0.3, 2 * max(y[kk & ~tw].max(), 3)))
            fmt = lambda o: ("%.2f" % o["delta"]) if ok(o) else ("at $\\delta_b$" if o["delta"] > 0 else "at limit -1")
            bi = " (bistable)" if r["V"] < Vb(st["delta"], S5["k1"], S5["c"]) else ""
            ax[j, 0].text(0.01, 0.82, "%s%s   $\\delta$ (kHz): stoch. %.2f%s / V %s / V peaks %s   misfit %.1f / %s / %s" % (
                r["label"], " (fitted)" if O["V"][uv]["fitted"] else "", st["delta"], bi, fmt(O["V"][uv]), fmt(O["V_peaks"][uv]), st["misfit"],
                *[("%.1f" % O[k][uv]["misfit"]) if ok(O[k][uv]) else "-" for k in ("V", "V_peaks")]), transform=ax[j, 0].transAxes, fontsize=8.5,
                fontweight="bold" if O["V"][uv]["fitted"] else "normal")
        H = [plt.Line2D([], [], color=cl, lw=1, label=lb) for lb, cl in (("data", "k"), ("stochastic, $\\delta$ per slice", "C3"), ("orbits V, $\\delta$ per slice", "C0"),
             ("orbits V, $\\delta$ per slice, side peaks weighted x%g" % W_PEAK, "C2"))]
        fig.legend(handles=H, loc="upper center", bbox_to_anchor=(0.5, 0.975), ncol=4, fontsize=9, frameon=False); ax[-1, 0].set_xlabel("offset from drive frequency (kHz)"); ax[-1, 1].set_xlabel("offset (kHz), zoom")
        fig.supylabel("signal (fW/Hz)")
        fig.suptitle("#1, %s: every slice; stochastic and orbit (V) fits with the detuning per slice (bold: the seven fitted slices; orange: peak windows; "
                     "grey: masked)   [%d/%d]" % (TL, pg, len(pages)), fontsize=10, y=0.995)
        fig.tight_layout(rect=(0, 0, 1, 0.96)); fig.savefig(os.path.join(JOUT, "jacobi_all_p%d.png" % pg), dpi=100); plt.close(fig)
    Vv = np.array([r["V"] for r in R]); Vg = np.logspace(-2.1, 1.0, 300); db = lambda k1, c: (6.75 * k1 * (c * Vg) ** 2) ** (1 / 3)
    fig, ax = plt.subplots(1, 2, figsize=(15, 6.4))
    ax[0].fill_between(Vg, db(S5["k1"], S5["c"]), 6, color="C1", alpha=0.15, lw=0, label="bistable (stochastic and orbit-V parameters)")
    dv = math.ceil(100 * np.max(np.abs(db(P["V"]["k1"], P["V"]["c"]) / db(S5["k1"], S5["c"]) - 1)))
    ax[0].plot(Vg, db(S5["k1"], S5["c"]), "k--", lw=1, label="$\\delta_b(V)$, stochastic ($k_1$ %.2f, $c$ %.2f); orbit V the same within %d %%" % (S5["k1"], S5["c"], max(dv, 1)))
    ax[0].plot(Vg, db(P["V_peaks"]["k1"], P["V_peaks"]["c"]), ":", color="C2", lw=1.2, label="$\\delta_b(V)$, orbit V peaks x%g" % W_PEAK)
    ax[0].plot(Vv, [A[r["drives"][0]]["delta"] for r in R], "ks-", ms=4, lw=1, label="stochastic, $\\delta$ per slice")
    for k, cl, mk, lb in (("V", "C0", "o-", "orbits V"), ("V_peaks", "C2", "^--", "orbits V, peaks x%g" % W_PEAK)):
        o = [O[k][r["drives"][0]] for r in R]; m = np.array([ok(q) for q in o]); d = np.array([q["delta"] for q in o])
        ax[0].plot(Vv, np.where(m, d, np.nan), mk, color=cl, ms=4, lw=1, label=lb); ax[0].plot(Vv[~m], d[~m], "x", color=cl, ms=6, label=lb + ": at the bound or search limit (not shown)")
    ax[0].set(xscale="log", ylim=(-1.2, 5.0), xlim=(0.008, 10), xlabel="drive (mV)", ylabel="$\\delta$ (kHz)", title="detuning per slice and the bistable region")
    ax[0].grid(alpha=0.3); ax[0].legend(fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2)
    ax[1].plot(Vv, [A[r["drives"][0]]["misfit"] for r in R], "ks-", ms=4, lw=1, label="stochastic, $\\delta$ per slice")
    for k, cl, mk, lb in (("V", "C0", "o-", "orbits V"), ("V_peaks", "C2", "^--", "orbits V, peaks x%g" % W_PEAK)):
        o = [O[k][r["drives"][0]] for r in R]; m = np.array([ok(q) for q in o]); ax[1].plot(Vv, np.where(m, [q["misfit"] for q in o], np.nan), mk, color=cl, ms=4, lw=1, label=lb)
    ax[1].set(xscale="log", yscale="log", xlim=(0.008, 10), xlabel="drive (mV)", ylabel="misfit per bin (0.5 = noise only)", title="misfit per slice")
    ax[1].grid(alpha=0.3, which="both"); ax[1].legend(fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=3); fig.suptitle("#1, %s" % TL, fontsize=10)
    fig.tight_layout(); fig.savefig(os.path.join(JOUT, "jacobi_all_delta.png"), dpi=115); plt.close(fig)


if __name__ == "__main__" and ARGS[0] == "fit":
    fit(ARGS[1], "peaks" in ARGS)
if __name__ == "__main__" and ARGS[0] == "plot":
    plot()
if __name__ == "__main__" and ARGS[0] == "all":
    allslices(ARGS[1])
if __name__ == "__main__" and ARGS[0] == "plot_all":
    plot_all()
