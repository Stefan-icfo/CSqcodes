"""#1, flat background (one constant per slice) with the detuning delta FREE PER SLICE; k1, gamma, c and the gain A_T shared by all slices.
Alternating on the 7 slices 0.55-5.91 mV: (1) delta of each slice by a 1-D scan (+-2 kHz in 0.5, then +-0.2 in 0.1) with the shared
parameters fixed, (2) Nelder-Mead over k1, gamma, c (A_T profiled) with the deltas fixed; 'rounds' times. Then delta of every slice of the
ladder (3.418 mV excluded) with the final shared parameters, and a final evaluation with 2000 trajectories and new seeds.
peaks: the Whittle term weighted W_PEAK x within HW kHz of both tracked side peaks (stageA_1.json), as jacobi_dfree, in the scans and the
gain profile; p_<name>=value overrides a start value (e.g. p_k1=3.7 p_delta=0.6).
usage: python dfree_fit.py NAME [rounds=2] [maxiter=60] [start=fit_TDflat7.json] [peaks] [p_k1=..] -> out_v1/fit_NAME.json, out_v1/all_NAME.json"""
import os, sys, json, math, time, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
A = sys.argv[1:]; NAME = A[0] if A and "=" not in A[0] else "TDflatd"; OPT = dict(a.split("=", 1) for a in A if "=" in a)
import fe_data as FD
OUT = FD.OUT                                       # out_v1, or out_filter/<FE_FILTER>/v1
FIT = [552, 795, 1145, 1648, 2374, 4102, 5907]; ALL = [r["drive_uV"] for r in FD.ladder() if r["drive_uV"] != 3418]
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "..", "..", "simulations")))
sys.argv = ["thermal_duffing_fit.py", "dfree", "rows=" + ",".join(map(str, ALL)), "bg=flat", "both"]
import thermal_duffing_fit as T
DF = T.DF
PK, W_PEAK, HW = "peaks" in A, 10.0, 1.0


def pweights(x, R):
    """per row: W_PEAK within HW kHz of +-x0 of the tracked strong side peak, else 1 (rows without a tracked peak: 1 everywhere)"""
    Wp = {round(o["drive_mV"], 3): o["main"]["x0"] for o in json.load(open(os.path.join(FD.INP, "stageA_1.json")))["rows"] if o.get("main")}
    return [np.where((abs(x - Wp[round(r["V"], 3)]) < HW) | (abs(x + Wp[round(r["V"], 3)]) < HW), W_PEAK, 1.0) if round(r["V"], 3) in Wp
            else np.ones_like(x) for r in R]


def wnll(p, ctx, sims, PW):
    """DF.nll with the Whittle term of each pair of bins weighted by the pair mean of PW; parts: unweighted Whittle, peak-window part"""
    x, bw, use, tw, R, IV = ctx; tot, parts = 0.0, []
    for r, (S, coh, n2), pw in zip(R, sims, PW):
        mu = DF.mu_of(p, r, S, x); u = r["use"]
        Pm, mm, vm = DF.pairs(r["P"], u), DF.pairs(mu, u), DF.pairs(r["var"], u) / 2
        Meff = mm ** 2 / vm; mm = np.maximum(mm, 1e-6); d = Meff * (np.log(mm / Pm) + Pm / mm - 1); wp = DF.pairs(pw, u)
        mt = p["A_T"] * 1e3 * (coh + np.sum(S[tw]) * bw); Lt = 0.5 * ((mt - r["tone"]) / (0.03 * max(abs(r["tone"]), 1e3))) ** 2 if r["V"] > 0 else 0.0
        parts.append(dict(whittle=float(d.sum()), nbins=int(len(d)), peak=float(d[wp > 1].sum()), npeak=int((wp > 1).sum())))
        tot += float(np.sum(wp * d)) + Lt
    return tot, parts


def wprofile(p, ctx, sims, PW):
    """gain A_T at fixed simulation for the weighted objective (as thermal_duffing_fit.profile)"""
    from scipy.optimize import minimize_scalar
    r = minimize_scalar(lambda la: wnll(dict(p, A_T=math.exp(la)), ctx, sims, PW)[0], bounds=(0.0, 8.0), method="bounded", options=dict(xatol=1e-5))
    return math.exp(r.x), wnll(dict(p, A_T=math.exp(r.x)), ctx, sims, PW)[0], None


def run(pool, ctx, items, ntraj=1000, ch=3, seed0=11):
    """items: (row index j, params p) -> (S on the data bins, |<b>|^2, <|b|^2>) per item; seeds fixed per row (common random numbers)"""
    x, bw, R = ctx[0], ctx[1], ctx[4]
    out = pool.map(T.task, [(p, R[j]["V"], seed0 + 1000 * j + k, ntraj // ch, T.DT, x, bw, "td", 1.0) for j, p in items for k in range(ch)])
    res = []
    for n in range(len(items)):
        o = out[n * ch:(n + 1) * ch]
        res.append((sum(q[0] for q in o) / ch, abs(sum(q[1] for q in o) / ch) ** 2, float(sum(q[2] for q in o) / ch)))
    return res


def Lrow(p, ctx, j, sim):
    sub = ctx[:4] + ([ctx[4][j]], ctx[5])
    return wnll(p, sub, [sim], [PWALL[j]])[0] if PK else DF.nll(p, sub, [sim])[0]


def scan(pool, ctx, sh, d, rows):
    """delta per row: coarse grid +-2 kHz (repeated up to 3 times for rows whose best value is at the edge), then +-0.2 kHz in 0.1"""
    todo, grid = list(rows), np.arange(-2, 2.01, 0.5)
    for it in range(3):
        S = run(pool, ctx, [(j, dict(sh, delta=d[j] + g)) for j in todo for g in grid]); edge = []
        for n, j in enumerate(todo):
            m = int(np.argmin([Lrow(sh, ctx, j, S[n * len(grid) + i]) for i in range(len(grid))])); d[j] += grid[m]
            if m in (0, len(grid) - 1):
                edge.append(j)
        todo = edge
        if not todo:
            break
    grid = np.arange(-0.2, 0.21, 0.1); S = run(pool, ctx, [(j, dict(sh, delta=d[j] + g)) for j in rows for g in grid])
    for n, j in enumerate(rows):
        d[j] += grid[int(np.argmin([Lrow(sh, ctx, j, S[n * len(grid) + i]) for i in range(len(grid))]))]
    return d


if __name__ == "__main__":
    from multiprocessing import Pool
    from scipy.optimize import minimize
    ctx = T.prepare(); R = ctx[4]; t0 = time.time(); F0 = json.load(open(os.path.join(OUT, OPT.get("start", "fit_TDflat7.json"))))["params"]
    F0.update({k[2:]: float(v) for k, v in OPT.items() if k.startswith("p_")}); PWALL = pweights(ctx[0], R)
    sh = {k: F0[k] for k in ("k1", "gamma", "c", "A_T")}; d = {j: F0["delta"] for j in range(len(R))}; fit = [ALL.index(v) for v in FIT]; hist = []
    sub = lambda rows: ctx[:4] + ([R[j] for j in rows], ctx[5])
    with Pool(12) as pool:
        for rnd in range(int(OPT.get("rounds", 2))):
            d = scan(pool, ctx, sh, d, fit)
            print("round %d  %5.0f s  deltas %s" % (rnd + 1, time.time() - t0, " ".join("%.2f" % d[j] for j in fit)), flush=True)
            def f(z):
                p = dict(sh, k1=math.exp(z[0]), gamma=math.exp(z[1]), c=math.exp(z[2]))
                S_ = run(pool, ctx, [(j, dict(p, delta=d[j])) for j in fit])
                Ap, L, _ = wprofile(p, sub(fit), S_, [PWALL[j] for j in fit]) if PK else T.profile(p, sub(fit), S_); hist.append(dict(p, A_T=Ap, L=L, rnd=rnd))
                if len(hist) % 10 == 1:
                    print("  %4d %5.0f s  L %.1f  A_T %.2f  k1 %.4g gamma %.4g c %.4g" % (len(hist), time.time() - t0, L, Ap, p["k1"], p["gamma"], p["c"]), flush=True)
                return L
            z0 = np.log([sh["k1"], sh["gamma"], sh["c"]]); st = 0.1
            r = minimize(f, z0, method="Nelder-Mead", options=dict(maxiter=int(OPT.get("maxiter", 60)), xatol=1e-3, fatol=0.5,
                         initial_simplex=np.vstack([z0] + [z0 + np.eye(3)[i] * st for i in range(3)])))
            b = min((h for h in hist if h["rnd"] == rnd), key=lambda h: h["L"]); sh = {k: b[k] for k in ("k1", "gamma", "c", "A_T")}
            print("round %d  %5.0f s  L %.1f  shared %s" % (rnd + 1, time.time() - t0, b["L"], " ".join("%s %.4g" % kv for kv in sh.items())), flush=True)
        d = scan(pool, ctx, sh, d, list(range(len(R))))                                     # every slice, shared parameters fixed
        print("all slices  %5.0f s  deltas %s" % (time.time() - t0, " ".join("%.2f" % d[j] for j in range(len(R)))), flush=True)
        S = run(pool, ctx, [(j, dict(sh, delta=d[j])) for j in range(len(R))], ntraj=2000, ch=6, seed0=9011)
    L, parts = DF.nll(sh, ctx, S); Lf, pf = DF.nll(sh, sub(fit), [S[j] for j in fit]); WP = wnll(sh, ctx, S, PWALL)[1]
    rows = [dict(label=r["label"], V=r["V"], uV=ALL[j], delta=d[j], S=s[0].tolist(), coh=s[1], n2=s[2], kept=1.0, misfit=q["whittle"] / q["nbins"],
                 tone=q["tone_model"] / q["tone_data"] if q["tone_data"] > 0 else None, misfit_peaks=w["peak"] / w["npeak"] if w["npeak"] else None)
            for j, (r, s, q, w) in enumerate(zip(R, S, parts, WP))]
    for o in rows:
        print("%-10s delta %5.2f  misfit %5.1f  tone m/d %s" % (o["label"], o["delta"], o["misfit"], "%.2f" % o["tone"] if o["tone"] else "-"), flush=True)
    wf = sum(q["whittle"] for q in pf) / sum(q["nbins"] for q in pf); wpf = [WP[j] for j in fit]
    mpk = sum(q["peak"] for q in wpf) / max(sum(q["npeak"] for q in wpf), 1); mrest = sum(q["whittle"] - q["peak"] for q in wpf) / sum(q["nbins"] - q["npeak"] for q in wpf)
    print("fitted slices: misfit in the peak windows %.2f, elsewhere %.2f per pair-bin" % (mpk, mrest), flush=True)
    print("fitted slices: Whittle %.2f per pair-bin (with tone %.2f)  %.0f s" % (wf, Lf / sum(q["nbins"] for q in pf), time.time() - t0), flush=True)
    opt = dict(OPT, rows=",".join(map(str, FIT)), bg="flat")
    json.dump(dict(name=NAME, label="flat background, delta free per slice", params=dict(sh, delta=None), deltas={str(ALL[j]): d[j] for j in fit},
                   opt=opt, flags=["both"], L=Lf, whittle_per_bin=wf, misfit_peaks=mpk, misfit_rest=mrest,
                   peaks=dict(W=W_PEAK, hw_kHz=HW) if PK else None, history=hist), open(os.path.join(OUT, "fit_%s.json" % NAME), "w"), default=float)
    json.dump(dict(name=NAME, params=sh, fit_rows=FIT, rows=rows), open(os.path.join(OUT, "all_%s.json" % NAME), "w"), default=float)
