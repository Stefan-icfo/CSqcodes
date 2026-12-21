"""#1: the stochastic simulation (thermal_duffing_fit, all trajectories kept) at the parameters of the peak-weighted orbit fit (fit_JBd_V_peaks:
k1, c and its delta per slice from all_JBd_V_peaks), on the slices where that fit applies (0.154-7.088 mV). Does the stochastic model show
the side peaks at these parameters, or do they need the orbit picture? The orbit gamma is a line width, not a damping, so the damping is
scanned (0.075 = v5, 0.15, 0.229 = orbit line width), gain A_T profiled on the seven fitted slices with the side peaks weighted x10 (the
orbit fit's objective). At the best damping, delta of each slice re-scanned with the same objective (+-0.4 kHz grid in 0.1 steps,
re-centred while the best value is at an edge); final 4000 trajectories.
Control (ctrl): the stochastic model at the same damping (0.075 kHz) for k1 3.68 (c 1.52) and k1 6.07 (c 1.23, v5; c sqrt(k1) within 4 %),
delta of every slice from the same wide grid (-1 to 4.4 kHz in 0.3, then +-0.2 in 0.1) under the side-peak objective, gain profiled alike.
Side peaks (sidepk): the highest interior local maximum near the tracked position that drops by at least 5 % (data: 3 sigma) on both sides.
usage: python stoch_peakpar.py run [resume] -> out_jacobi/stoch_peakpar.json  (resume: keep the damping scan and deltas of the last run)
       python stoch_peakpar.py ctrl         -> out_jacobi/stoch_peakpar_ctrl.json
       python stoch_peakpar.py table        (side-peak heights and dips, per slice and by drive group)
       python stoch_peakpar.py plot         -> out_jacobi/stoch_peakpar_p1-3.png, stoch_peakpar_summary.png"""
import os, sys, json, math, time, datetime, numpy as np
MODE, RESUME = (sys.argv[1] if len(sys.argv) > 1 else ""), "resume" in sys.argv     # read before jacobi_dfree replaces sys.argv
import jacobi_dfree as JD
T, DF, FD = JD.T, JD.DF, JD.FD
T.HIGH = False                                                       # keep all trajectories (flag both of the stochastic delta-per-slice fit)
PP = json.load(open(os.path.join(JD.JOUT, "fit_JBd_V_peaks.json")))["params"]
PK = {o["uV"]: o for o in json.load(open(os.path.join(JD.JOUT, "all_JBd_V_peaks.json")))["rows"]}
ok = lambda o: o["fitted"] or not (o["at_margin"] or o["delta"] < -0.95 or o["delta"] > 0.97 * JD.MARG * o["dmax"])   # as plot_all
T.ROWS = [u for u in sorted(PK) if ok(PK[u])]; FIT = [552, 795, 1145, 1648, 2374, 4102, 5907]; GAM = [0.075, 0.15, PP["gamma"]]
OUTF = os.path.join(JD.JOUT, "stoch_peakpar.json")


def run(pool, ctx, items, ntraj, ch, seed0):
    """items (row index, params) -> (S on the data bins, |<b>|^2, <|b|^2>); seeds fixed per row (common random numbers)"""
    x, bw, R = ctx[0], ctx[1], ctx[4]
    o = pool.map(T.task, [(p, R[j]["V"], seed0 + 1000 * j + k, ntraj // ch, T.DT, x, bw, "td", 1.0) for j, p in items for k in range(ch)])
    return [(sum(q[0] for q in o[n * ch:(n + 1) * ch]) / ch, abs(sum(q[1] for q in o[n * ch:(n + 1) * ch]) / ch) ** 2,
             float(sum(q[2] for q in o[n * ch:(n + 1) * ch]) / ch)) for n in range(len(items))]


def heights(x, r, w, curves):
    """strong / weak side-peak height: max of the data (3-bin mean) and of each model curve over the unmasked bins of the side-peak window
    (tracked position +-1 kHz, else 0.8-3 kHz above / below the tone), as in jacobi_dfree_all"""
    y = DF.inp(r, r["P"]); u = r["use"]; ys = np.convolve(np.where(u, y, np.nan), np.ones(3) / 3, "same"); out = []
    for lo, hi in (((w - 1, w + 1), (-w - 1, -w + 1)) if w else ((0.8, 3.0), (-3.0, -0.8))):
        k = (x > lo) & (x < hi) & u; out.append([float(np.nanmax(ys[k]))] + [float(np.max(m[k])) for m in curves])
    return out


if __name__ == "__main__" and MODE == "run":
    from multiprocessing import Pool
    from scipy.optimize import minimize_scalar
    ctx = T.prepare(); x, bw, use, tw, R, IV = ctx; Wp = JD.tracked(); t0 = time.time(); n = len(R)
    W = [Wp.get(round(r["V"], 3)) for r in R]
    PW = [np.where((abs(x - w) < JD.HW) | (abs(x + w) < JD.HW), JD.W_PEAK, 1.0) if w else np.ones(len(x)) for w in W]
    Lrow = lambda p, i, s: JD.rowL(p, R[i], s, x, bw, tw, PW[i], W[i] is not None)
    d0 = np.array([PK[r["drives"][0]]["delta"] for r in R]); fi = [i for i, r in enumerate(R) if r["drives"][0] in FIT]; sh = dict(k1=PP["k1"], c=PP["c"])
    prof = lambda g, S: math.exp(minimize_scalar(lambda la: sum(Lrow(dict(sh, gamma=g, A_T=math.exp(la)), i, S[i])[0] for i in fi), bounds=(0.0, 8.0),
                                                 method="bounded", options=dict(xatol=1e-5)).x)
    prev = json.load(open(OUTF)) if RESUME else None    # resume: keep the damping scan and the first delta scan of a previous run
    scan, grid = {}, np.round(np.arange(-0.4, 0.401, 0.1), 3)
    with Pool(12) as pool:
        if prev:
            scan = {float(g): v for g, v in prev["gamma_scan"].items()}; d = np.array([o["delta"] for o in prev["rows"]])
            todo = [i for i in range(n) if abs(abs(d[i] - d0[i]) - 0.4) < 1e-6]            # rows at the edge of the first scan
        else:
            for g in GAM:                                            # damping scan at the orbit fit's deltas
                S = run(pool, ctx, [(i, dict(sh, gamma=g, delta=d0[i])) for i in range(n)], 2000, 6, 9011); A = prof(g, S)
                P = [Lrow(dict(sh, gamma=g, A_T=A), i, S[i]) for i in range(n)]
                scan[g] = dict(A_T=A, L7=sum(P[i][0] for i in fi), misfit=[q[1]["whittle"] / q[1]["nbins"] for q in P])
                print("gamma %.3f  A_T %.1f  L7 (peaks x10) %.1f  misfit %s  %.0f s" % (g, A, scan[g]["L7"], " ".join("%.1f" % v for v in scan[g]["misfit"]), time.time() - t0), flush=True)
            d, todo = d0.copy(), list(range(n))
        gb = min(scan, key=lambda g: scan[g]["L7"]); A = scan[gb]["A_T"]
        for it in range(5):                                          # delta per slice: +-0.4 kHz grid, re-centred while the best value is at an edge
            if not todo:
                break
            S = run(pool, ctx, [(i, dict(sh, gamma=gb, delta=d[i] + q)) for i in todo for q in grid], 1000, 4, 11); edge = []
            for m, i in enumerate(todo):
                k = int(np.argmin([Lrow(dict(sh, gamma=gb, A_T=A), i, S[m * len(grid) + q])[0] for q in range(len(grid))])); d[i] += grid[k]
                if k in (0, len(grid) - 1):
                    edge.append(i)
            todo = edge
            print("delta scan %d (gamma %.3f): shifts from the orbit delta %s; still at an edge: %s  %.0f s" % (
                it + 1, gb, " ".join("%+.1f" % v for v in d - d0), [R[i]["label"] for i in todo], time.time() - t0), flush=True)
        Sf = run(pool, ctx, [(i, dict(sh, gamma=gb, delta=d[i])) for i in range(n)], 4000, 8, 7011)
    Af = prof(gb, Sf); p = dict(sh, gamma=gb, A_T=Af); P = [Lrow(p, i, Sf[i]) for i in range(n)]
    ST = {o["uV"]: o for o in json.load(open(os.path.join(JD.OUT, "all_TDflatd.json")))["rows"]}; S5 = JD.J.V5["params"]
    rows = []
    for i, r in enumerate(R):
        u = r["drives"][0]; cur = [DF.mu_of(p, r, Sf[i][0], x), DF.mu_of(PP, r, np.array(PK[u]["S"]), x), DF.mu_of(S5, r, np.array(ST[u]["S"]), x)]
        hs, hw = heights(x, r, W[i], [DF.inp(r, m) for m in cur])
        rows.append(dict(label=r["label"], V=r["V"], uV=u, fitted=u in FIT, tracked=W[i], delta_orbit=float(d0[i]), delta=float(d[i]), S=Sf[i][0].tolist(),
                         coh=Sf[i][1], n2=Sf[i][2], misfit=P[i][1]["whittle"] / P[i][1]["nbins"], peak=P[i][1]["peak"] / P[i][1]["npeak"] if P[i][1]["npeak"] else None,
                         tone=P[i][1]["tone_ratio"], misfit_orbit=PK[u]["misfit"], misfit_stoch_v5=ST[u]["misfit"], delta_stoch_v5=ST[u]["delta"],
                         h_strong=hs, h_weak=hw))
        print("%-9s delta %.2f (orbit %.2f)  misfit %.1f (orbit %.1f, stoch v5 %.1f)  strong m/d %.2f (orbit %.2f, v5 %.2f)  weak m/d %.2f (orbit %.2f, v5 %.2f)" % (
            r["label"], d[i], d0[i], rows[-1]["misfit"], PK[u]["misfit"], ST[u]["misfit"], hs[1] / hs[0], hs[2] / hs[0], hs[3] / hs[0], hw[1] / hw[0], hw[2] / hw[0], hw[3] / hw[0]), flush=True)
    json.dump(dict(params=p, gamma_scan={str(g): v for g, v in scan.items()}, rows=rows, edge=[R[i]["label"] for i in todo], seconds=time.time() - t0),
              open(OUTF, "w"), default=float)

CTRL = os.path.join(JD.JOUT, "stoch_peakpar_ctrl.json")


def sidepk(x, u, yv, w, s, var=None):
    """side peak of one curve yv (minus N and floor): 3-bin mean over the unmasked bins, the highest interior local maximum in s w +- 1 kHz
    (s = +1 strong, -1 weak; untracked: 0.8-2.5 kHz from the tone) that drops by at least thr on both sides: away from the tone (minimum over
    the next 1.5 kHz) and towards it (minimum before the curve exceeds the peak again, reaches a masked bin, or 1.5 kHz). thr = 5 %; for the
    data (var: variance per bin) at least 3 sigma of the 3-bin mean. Returns (position, height, drop away from the tone) or None (no peak)"""
    ys = np.convolve(np.where(u, yv, np.nan), np.ones(3) / 3, "same"); lo, hi = sorted((s * (w - 1), s * (w + 1)) if w else (s * 0.8, s * 2.5)); best = None
    for k in np.where((x > lo) & (x < hi))[0][1:-1]:
        if not (np.isfinite(ys[k - 1:k + 2]).all() and ys[k] > ys[k - 1] and ys[k] >= ys[k + 1]):
            continue
        thr = max(0.05, 3 * math.sqrt(np.mean(var[k - 1:k + 2]) / 3) / ys[k]) if var is not None else 0.05
        far = (s * (x - x[k]) > 0) & (s * (x - x[k]) <= 1.5); dout = 1 - np.nanmin(ys[far]) / ys[k]
        m, j = ys[k], k - s                                          # walk towards the tone
        while 0 <= j < len(x) and abs(x[j] - x[k]) <= 1.5 and np.isfinite(ys[j]) and ys[j] <= ys[k]:
            m, j = min(m, ys[j]), j - s
        if dout >= thr and 1 - m / ys[k] >= thr and (best is None or ys[k] > best[1]):
            best = (float(x[k]), float(ys[k]), float(dout))
    return best


def sidepeaks(x, r, w, curves):
    """strong (s = +1) and weak (s = -1) side peak of the data and of each model curve (mu - N - floor); masked: a masked bin within 0.25 kHz
    of the tracked position (untracked: of the data peak), i.e. the peak top is hidden for every curve"""
    u = r["use"]; out = []
    for s in (1, -1):
        dp = sidepk(x, u, DF.inp(r, r["P"]), w, s, r["var"] / (1.0 if r.get("h") is None else r["h"]) ** 2); c0 = s * w if w else (dp[0] if dp else None)
        out.append(dict(masked=bool(c0 is not None and (~u[abs(x - c0) < 0.25]).any()), data=dp, models=[sidepk(x, u, m, w, s) for m in curves]))
    return out


if __name__ == "__main__" and MODE == "ctrl":                        # k1 3.68 against 6.07 at the same damping, delta grid and objective
    from multiprocessing import Pool
    from scipy.optimize import minimize_scalar
    ctx = T.prepare(); x, bw, use, tw, R, IV = ctx; Wp = JD.tracked(); t0 = time.time(); n = len(R)
    W = [Wp.get(round(r["V"], 3)) for r in R]
    PW = [np.where((abs(x - w) < JD.HW) | (abs(x + w) < JD.HW), JD.W_PEAK, 1.0) if w else np.ones(len(x)) for w in W]
    Lrow = lambda p, i, s: JD.rowL(p, R[i], s, x, bw, tw, PW[i], W[i] is not None); fi = [i for i, r in enumerate(R) if r["drives"][0] in FIT]
    prof = lambda sh, S: math.exp(minimize_scalar(lambda la: sum(Lrow(dict(sh, A_T=math.exp(la)), i, S[i])[0] for i in fi), bounds=(0.0, 8.0),
                                                  method="bounded", options=dict(xatol=1e-5)).x)
    S5 = JD.J.V5["params"]; ST = {o["uV"]: o for o in json.load(open(os.path.join(JD.OUT, "all_TDflatd.json")))["rows"]}
    A5 = prof(dict(S5), [(np.array(ST[r["drives"][0]]["S"]), ST[r["drives"][0]]["coh"], ST[r["drives"][0]]["n2"]) for r in R])   # v5 gain, peak-weighted
    cases = [("k1 3.68", dict(k1=PP["k1"], c=PP["c"], gamma=0.075), json.load(open(OUTF))["gamma_scan"]["0.075"]["A_T"]),
             ("k1 6.07", dict(k1=S5["k1"], c=S5["c"], gamma=0.075), A5)]
    G1, G2 = np.round(np.arange(-1.0, 4.41, 0.3), 3), np.round(np.arange(-0.2, 0.21, 0.1), 3); out = {}
    with Pool(12) as pool:
        for nm, sh, A in cases:
            p = dict(sh, A_T=A); S = run(pool, ctx, [(i, dict(p, delta=g)) for i in range(n) for g in G1], 1000, 4, 11)
            k = [int(np.argmin([Lrow(p, i, S[i * len(G1) + j])[0] for j in range(len(G1))])) for i in range(n)]; d = G1[k]
            S = run(pool, ctx, [(i, dict(p, delta=d[i] + g)) for i in range(n) for g in G2], 1000, 4, 11)
            d = d + np.array([G2[int(np.argmin([Lrow(p, i, S[i * len(G2) + j])[0] for j in range(len(G2))]))] for i in range(n)])
            Sf = run(pool, ctx, [(i, dict(p, delta=d[i])) for i in range(n)], 4000, 8, 7011); pf = dict(sh, A_T=prof(sh, Sf)); P = [Lrow(pf, i, Sf[i]) for i in range(n)]
            out[nm] = dict(params=pf, A_T_start=A, L7=sum(P[i][0] for i in fi), edge=[R[i]["label"] for i in range(n) if k[i] in (0, len(G1) - 1)],
                           rows=[dict(label=r["label"], V=r["V"], uV=r["drives"][0], delta=float(d[i]), S=Sf[i][0].tolist(), coh=Sf[i][1], n2=Sf[i][2],
                                      misfit=P[i][1]["whittle"] / P[i][1]["nbins"], tone=P[i][1]["tone_ratio"]) for i, r in enumerate(R)])
            print("%s: A_T %.1f -> %.1f  L7 %.1f  edge %s  delta %s  misfit %s  %.0f s" % (nm, A, pf["A_T"], out[nm]["L7"], out[nm]["edge"],
                  " ".join("%.2f" % v for v in d), " ".join("%.1f" % o["misfit"] for o in out[nm]["rows"]), time.time() - t0), flush=True)
    json.dump(dict(gamma=0.075, A_T_v5_peakweighted=A5, cases=out), open(CTRL, "w"), default=float)

if __name__ == "__main__" and MODE in ("plot", "table"):
    E = json.load(open(CTRL))["cases"]; x, bw, use, tw, R, IV = T.prepare(); Wp = JD.tracked(); S5 = JD.J.V5["params"]
    ST = {o["uV"]: o for o in json.load(open(os.path.join(JD.OUT, "all_TDflatd.json")))["rows"]}
    PV = json.load(open(os.path.join(JD.JOUT, "fit_JBd_V.json")))["params"]; VV = {o["uV"]: o for o in json.load(open(os.path.join(JD.JOUT, "all_JBd_V.json")))["rows"]}
    Q = {nm: {o["uV"]: o for o in c["rows"]} for nm, c in E.items()}
    M = [("stochastic v5 ($k_1$ %.2f, $\\delta$ unweighted)" % S5["k1"], "C3", lambda u: (S5, ST[u])), ("orbits V, side peaks x10 ($k_1$ %.2f)" % PP["k1"], "C2", lambda u: (PP, PK[u])),
         ("stochastic, $k_1$ %.2f, side peaks x10" % PP["k1"], "C4", lambda u: (E["k1 3.68"]["params"], Q["k1 3.68"][u])),
         ("stochastic, $k_1$ %.2f, side peaks x10" % S5["k1"], "C5", lambda u: (E["k1 6.07"]["params"], Q["k1 6.07"][u])),
         ("orbits V, plain", "C0", lambda u: (PV, VV[u]))]                # last one: table only (jacobi_dfree_all_v2)
    rows = []
    for r in R:
        u = r["drives"][0]; w = Wp.get(round(r["V"], 3)); cur = [DF.mu_of(p, r, np.array(o["S"]), x) for p, o in (f(u) for _, _, f in M)]
        rows.append(dict(r=r, u=u, w=w, cur=cur, sp=sidepeaks(x, r, w, [DF.inp(r, m) for m in cur]), plain_ok=ok(VV[u]) and not VV[u]["at_margin"]))
    nm = ["v5", "orbV10", "st%.2f" % PP["k1"], "st%.2f" % S5["k1"], "orbV"]
    f1 = lambda q, d: "-" if q is None else "%.2f@%.2f d%.0f%%" % (q[1] / d[1], q[0], 100 * q[2]) if d else "%.1f@%.2f" % (q[1], q[0])
    for o in rows:
        for s, sp in zip(("strong", "weak"), o["sp"]):
            d = sp["data"]
            print("%-9s %-6s%s data %s | %s" % (o["r"]["label"], s, " MASKED" if sp["masked"] else "", "none" if d is None else "%.2f@%.2f d%.0f%%" % (d[1], d[0], 100 * d[2]),
                  "  ".join("%s %s" % (a, f1(q, d)) for a, q in zip(nm, sp["models"]))))
    if MODE == "table":                                               # ranges of model/data peak height (unmasked, both peaks present) by drive group
        G = [("0.15-0.22", 0.15, 0.23), ("0.27-0.32", 0.26, 0.33), ("0.38-0.80", 0.37, 0.80), ("0.95-2.85", 0.9, 2.9), ("4.1-5.9", 4.0, 6.0), ("7.1", 7.0, 7.2),
             ("jacobi_dfree_all: 0.15-2.4", 0.15, 2.4)]
        for g, lo, hi in G:
            for si, s in enumerate(("strong", "weak")):
                line = []
                for mi, a in enumerate(nm):
                    rr = [o for o in rows if lo < o["r"]["V"] < hi and not o["sp"][si]["masked"] and o["sp"][si]["data"] and (mi < 4 or o["plain_ok"])]
                    v = [o["sp"][si]["models"][mi][1] / o["sp"][si]["data"][1] for o in rr if o["sp"][si]["models"][mi]]
                    line.append("%s %s (no peak %d/%d)" % (a, ("%.2f-%.2f" % (min(v), max(v))) if v else "-", len(rr) - len(v), len(rr)))
                print("%-26s %-6s %s" % (g, s, " | ".join(line)))
        print("masked:", [(o["r"]["label"], [sp["masked"] for sp in o["sp"]]) for o in rows if any(sp["masked"] for sp in o["sp"])])

if __name__ == "__main__" and MODE == "plot":
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    DAY = datetime.datetime.fromtimestamp(FD.ladder()[0]["t_start"]).strftime("%Y-%m-%d")
    TL = next("fridge %.0f mK" % (1e3 * float(l.split()[2])) for l in open(os.path.join(FD.HERE, *[".."] * 4, "minmaxtemp_triton2_CD12_B5_F4.txt")) if l.split()[0] == DAY) + (", readout filter divided out" if FD.FILT else "")
    pages = np.array_split(np.arange(len(rows)), 3); C = M[:4]
    for pg, idx in enumerate(pages, 1):
        fig, ax = plt.subplots(len(idx), 2, figsize=(15, 2.2 * len(idx)), gridspec_kw=dict(width_ratios=[1.6, 1]), squeeze=False)
        for j, i in enumerate(idx):
            o = rows[i]; r, w, u = o["r"], o["w"], o["u"]; y = DF.inp(r, r["P"])
            for a, (lo, hi) in ((ax[j, 0], (-15, 30)), (ax[j, 1], (-w - 2, 2 * w + 2) if w else (-6, 8))):
                kk = (x > lo) & (x < hi); a.semilogy(x[kk], np.maximum(y[kk], 0.05), color="k", lw=0.6)
                for m, (lb, cl, _) in zip(o["cur"], C):
                    a.semilogy(x[kk], np.where(r["use"], DF.inp(r, m), np.nan)[kk], color=cl, lw=1.0)
                for l0, h0 in IV + [(-0.7, 0.7)]:
                    if h0 > lo and l0 < hi:
                        a.axvspan(l0, h0, color="0.9", lw=0, zorder=0)
                for c0 in ((w, -w) if w else ()):
                    a.axvspan(c0 - JD.HW, c0 + JD.HW, color="C1", alpha=0.12, lw=0, zorder=0)
                a.set(xlim=(lo, hi), ylim=(0.3, 2 * max(y[kk & ~tw].max(), 3)))
            dd = [f(u)[1] for _, _, f in C]; fit = u in FIT
            ax[j, 0].text(0.01, 0.82, "%s%s   $\\delta$ (kHz): %s   misfit %s" % (r["label"], " (fitted)" if fit else "", " / ".join("%.2f" % q["delta"] for q in dd),
                          " / ".join("%.1f" % q["misfit"] for q in dd)), transform=ax[j, 0].transAxes, fontsize=8.5, fontweight="bold" if fit else "normal")
        H = [plt.Line2D([], [], color=cl, lw=1, label=lb) for lb, cl in [("data", "k")] + [(lb, cl) for lb, cl, _ in C]]
        fig.legend(handles=H, loc="upper center", bbox_to_anchor=(0.5, 0.975), ncol=5, fontsize=9, frameon=False)
        ax[-1, 0].set_xlabel("offset from drive frequency (kHz)"); ax[-1, 1].set_xlabel("offset (kHz), zoom"); fig.supylabel("signal (fW/Hz)")
        fig.suptitle("#1, %s: side peaks, stochastic model at $k_1$ %.2f and %.2f kHz ($\\gamma$ 0.075 kHz, $\\delta$ per slice under the side-peak objective); labels: "
                     "red / green / purple / brown; orange: tracked side-peak windows; grey: masked   [%d/%d]" % (TL, PP["k1"], S5["k1"], pg, len(pages)), fontsize=9.5, y=0.995)
        fig.tight_layout(rect=(0, 0, 1, 0.96)); fig.savefig(os.path.join(JD.JOUT, "stoch_peakpar_p%d.png" % pg), dpi=100); plt.close(fig)
    V = np.array([o["r"]["V"] for o in rows]); fig, ax = plt.subplots(2, 2, figsize=(14, 8.4)); ax = ax.ravel()
    for a, si, tt in ((ax[0], 0, "strong side peak: height, model / data"), (ax[2], 1, "weak side peak: height, model / data")):
        for mi, (lb, cl, _) in enumerate(C):
            ok_ = [not o["sp"][si]["masked"] and o["sp"][si]["data"] is not None for o in rows]
            h = np.array([o["sp"][si]["models"][mi][1] / o["sp"][si]["data"][1] if k and o["sp"][si]["models"][mi] else np.nan for o, k in zip(rows, ok_)])
            a.plot(V, h, "o-", color=cl, ms=4, lw=1, label=lb)
            nop = [v for v, o, k in zip(V, rows, ok_) if k and o["sp"][si]["models"][mi] is None]
            a.plot(nop, [0.04 + 0.04 * mi] * len(nop), "x", color=cl, ms=6)
        a.axhline(1, color="0.5", lw=0.8); a.set(xscale="log", xlabel="drive (mV)", title=tt, ylim=(0, 1.6))
    for mi, (lb, cl, _) in enumerate([("data", "k", None)] + C):
        dp = [(o["sp"][0]["data"] if mi == 0 else o["sp"][0]["models"][mi - 1]) if not o["sp"][0]["masked"] else None for o in rows]
        ax[1].plot(V, [q[2] if q else np.nan for q in dp], "o-", color=cl, ms=4, lw=1, label=lb)
    ax[1].set(xscale="log", xlabel="drive (mV)", title="strong side peak: dip beyond it (1 - min / peak, next 1.5 kHz)", ylim=(0, 1))
    for lb, cl, f in C:
        ax[3].plot(V, [f(o["u"])[1]["misfit"] for o in rows], "o-", color=cl, ms=4, lw=1, label=lb)
    ax[3].set(xscale="log", yscale="log", xlabel="drive (mV)", ylabel="misfit per bin (0.5 = noise only)", title="misfit per slice")
    for a in ax:
        a.grid(alpha=0.3, which="both")
    ax[1].legend(fontsize=8, loc="upper left"); fig.suptitle("#1, %s (crosses near 0: no side peak in that model; slices with the peak top masked left out)" % TL, fontsize=10)
    fig.tight_layout(); fig.savefig(os.path.join(JD.JOUT, "stoch_peakpar_summary.png"), dpi=110); plt.close(fig)
