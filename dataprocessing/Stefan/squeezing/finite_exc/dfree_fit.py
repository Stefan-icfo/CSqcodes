"""#1, flat background (one constant per slice) with the detuning delta FREE PER SLICE; k1, gamma, c and the gain A_T shared by all slices.
Alternating on the 7 slices 0.55-5.91 mV: (1) delta of each slice by a 1-D scan (+-2 kHz in 0.5, then +-0.2 in 0.1) with the shared
parameters fixed, (2) Nelder-Mead over k1, gamma, c (A_T profiled) with the deltas fixed; 'rounds' times. Then delta of every slice of the
ladder (3.418 mV excluded) with the final shared parameters, and a final evaluation with 2000 trajectories and new seeds.
peaks: the Whittle term weighted W_PEAK x within HW kHz of both tracked side peaks (stageA_1.json), as jacobi_dfree, in the scans and the
gain profile; p_<name>=value overrides a start value (e.g. p_k1=3.7 p_delta=0.6).
step: the incoherent part of each slice split into the stochastic core q*S and a step (1-q)*W*J, W = <|b|^2> - |<b>|^2 the slice's
incoherent weight (so the sum is kept), J a unit-area edge at the tracked strong side peak (half width st_w = 0.35 kHz, the running
integral of a Lorentzian) falling as exp(-x/st_kappa), st_kappa = 17 kHz (undriven line); q in [0, 1] per slice, profiled.
tmpl: as step, J the measured undriven line (thermal_shape.py clip: mean of the rows 10-30 uV, the line >= 0 from 3 kHz below its peak,
unit area; each row 10-30 uV leave-one-out), its peak on the tracked strong side peak (else the model's strongest incoherent bin).
fixg: gamma fixed at its start value (p_gamma=..), Nelder-Mead over k1 and c only.
copies: copies of the whole model spectrum, S -> S + sum_k e_k S(x - s_k) (the tone copies of out_v1/line_vs_tone.json;
e at +15.025 kHz shared and profiled with A_T (start p_e15 = 0.05), the others fixed to the measured fractions of the central peak).
A start file without a common delta (a delta-per-slice fit) gives the slices it lists their own start delta, the others their mean.
noise: noise level of each slice (V/v0)^pn (thermal_duffing_fit flag noise), pn and v0 from the start file and kept fixed;
rounds=0: no refit, the deltas of every slice at the start file's shared parameters.
usage: python dfree_fit.py NAME [rounds=2] [maxiter=60] [start=fit_TDflat7.json] [peaks|step|tmpl|copies] [noise] [fixg] [p_k1=..] -> out_v1/fit_NAME.json, out_v1/all_NAME.json"""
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
ST, W_ST, KAP = "step" in A or "tmpl" in A, float(OPT.get("st_w", 0.35)), float(OPT.get("st_kappa", 17.0))
CP, NS, TP, FG = "copies" in A, "noise" in A, "tmpl" in A, "fixg" in A
TPL = {}                                           # tmpl: row index (rows 10-30 uV, leave-one-out) or None -> (peak XP, unit-area line, area)
assert not (PK and ST) and not (CP and (PK or ST)), "peaks, step and copies are exclusive"
CPS = [(15.025, None), (14.273, 0.0021), (-14.597, 0.0046), (-15.140, 0.0048), (21.668, 0.0064), (-21.669, 0.0095), (-23.526, 0.0026), (29.864, 0.0020),
       (30.122, 0.0038), (-29.660, 0.0021), (-29.984, 0.0019), (6.530, 0.005), (-6.648, 0.005)]          # (shift kHz, fraction; None = e15 free)


def cpy(sim, e):
    """model spectrum with its copies: S + sum_k e_k S(x - s_k), e_k = e for the +15 kHz copy"""
    x, S = CTX[0], sim[0]
    return (S + sum((e if f is None else f) * np.interp(x - s_, x, S, left=0.0, right=0.0) for s_, f in CPS), sim[1], sim[2])


def cprofile(p, ctx, sims):
    """gain A_T and the +15 kHz copy fraction e15 at fixed simulation (nested bounded searches); returns A_T, L, e15"""
    from scipy.optimize import minimize_scalar
    g = lambda e: T.profile(dict(p, e15=e), ctx, [cpy(s, e) for s in sims])
    r = minimize_scalar(lambda e: g(e)[1], bounds=(0.0, 0.3), method="bounded", options=dict(xatol=1e-3))
    A_, L, _ = g(r.x); return A_, L, float(r.x)


def jshape(x, x0):
    """unit-area step at x0: a one-sided exponential (scale KAP) convolved with a Lorentzian of half width W_ST"""
    from scipy.special import exp1
    a = (x0 - x + 1j * W_ST) / KAP
    return np.imag(-np.exp(a) * exp1(a)) / (math.pi * KAP)


def utempl(ctx, j=None):
    """the measured undriven line as in thermal_shape.py (clip): mean of the rows 10-30 uV (row j left out), peak XP, line U - PED >= 0
    from 3 kHz below the peak on; returns XP, the line normalised to unit area (per kHz), its area (fW/Hz kHz)"""
    x, bw, R = ctx[0], ctx[1], ctx[4]; sm = lambda y, n: np.convolve(y, np.ones(n) / n, "same"); cen = np.abs(x) < 0.15
    U0 = np.mean([DF.inp(r, r["P"]) for k, r in enumerate(R) if r["drives"][0] <= 30 and k != j], 0); U0 = np.where(cen, np.interp(x, x[~cen], U0[~cen]), U0)
    XP = float(x[np.argmax(np.where(np.abs(x) < 5, sm(U0, 3), -np.inf))])
    U = np.where(np.abs(x - XP) < 2, sm(U0, 3), sm(U0, 9)); PED = np.interp(-np.abs(x), x, sm(U0, 41))
    UL = np.where((x > XP - 3) & (np.abs(x) <= 100), np.maximum(U - PED, 0.0), 0.0); AL = float(UL.sum() * bw / 1e3)
    return XP, UL / AL, AL


def tracked(R):
    """row index -> x0 of the tracked strong side peak (stageA_1.json)"""
    Wp = {round(o["drive_mV"], 3): o["main"]["x0"] for o in json.load(open(os.path.join(FD.INP, "stageA_1.json")))["rows"] if o.get("main")}
    return {j: Wp[round(r["V"], 3)] for j, r in enumerate(R) if round(r["V"], 3) in Wp}


def Jof(j, sim):
    """step shape of row j and its edge: the tracked peak, else the model's strongest incoherent bin outside the tone window"""
    x = CTX[0]; x0 = XT.get(j)
    if x0 is None:
        x0 = float(x[int(np.argmax(np.where(np.abs(x) >= DF.TONE, sim[0], -np.inf)))])
    if TP:
        XP, UL, _ = TPL.get(j, TPL[None]); return np.interp(x - (x0 - XP), x, UL, left=0.0, right=0.0) / 1e3, x0
    return jshape(x, x0) / 1e3, x0                                                   # per Hz, as S (x in kHz, bins in Hz)


def qbest(p, sub1, sim, J):
    """split of one row: core q*S + step (1-q)*W*J, q in [0, 1] (bounded search, ends checked); returns q, L, parts"""
    from scipy.optimize import minimize_scalar
    S, coh, n2 = sim; W = max(n2 - coh, 0.0)
    g = lambda q: DF.nll(p, sub1, [(q * S + (1 - q) * W * J, coh, n2)])
    r = minimize_scalar(lambda q: g(q)[0], bounds=(0.0, 1.0), method="bounded", options=dict(xatol=1e-3))
    return min(((q,) + g(q) for q in (float(r.x), 0.0, 1.0)), key=lambda t: t[1])


def snll(p, ctx, sims, Js):
    """sum over rows of the split likelihood, q profiled per row; returns L, q list, parts"""
    tot, Q, parts = 0.0, [], []
    for r, sim, J in zip(ctx[4], sims, Js):
        q, L, pt = qbest(p, ctx[:4] + ([r], ctx[5]), sim, J); tot += L; Q.append(q); parts += pt
    return tot, Q, parts


def sprofile(p, ctx, sims, Js):
    """gain A_T at fixed simulation for the split model"""
    from scipy.optimize import minimize_scalar
    r = minimize_scalar(lambda la: snll(dict(p, A_T=math.exp(la)), ctx, sims, Js)[0], bounds=(0.0, 8.0), method="bounded", options=dict(xatol=1e-5))
    return math.exp(r.x), snll(dict(p, A_T=math.exp(r.x)), ctx, sims, Js)[0], None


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
    x, bw, R = ctx[0], ctx[1], ctx[4]; th = lambda p, V: (V / p["v0"]) ** p["pn"] if NS else 1.0
    out = pool.map(T.task, [(p, R[j]["V"], seed0 + 1000 * j + k, ntraj // ch, T.DT, x, bw, "td", th(p, R[j]["V"])) for j, p in items for k in range(ch)])
    res = []
    for n in range(len(items)):
        o = out[n * ch:(n + 1) * ch]
        res.append((sum(q[0] for q in o) / ch, abs(sum(q[1] for q in o) / ch) ** 2, float(sum(q[2] for q in o) / ch)))
    return res


def Lrow(p, ctx, j, sim):
    sub = ctx[:4] + ([ctx[4][j]], ctx[5])
    if ST:
        return qbest(p, sub, sim, Jof(j, sim)[0])[1]
    if CP:
        sim = cpy(sim, p["e15"])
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
    ctx = T.prepare(); R = ctx[4]; t0 = time.time(); FS = json.load(open(os.path.join(OUT, OPT.get("start", "fit_TDflat7.json")))); F0 = FS["params"]
    F0.update({k[2:]: float(v) for k, v in OPT.items() if k.startswith("p_")}); PWALL = pweights(ctx[0], R); CTX, XT = ctx, tracked(R)
    if TP:
        TPL.update({j: utempl(ctx, j) for j, r in enumerate(R) if r["drives"][0] <= 30}); TPL[None] = utempl(ctx)
        print("template: peak %.2f kHz, area %.1f fW/Hz kHz, leave-one-out rows %s" % (TPL[None][0], TPL[None][2], sorted(R[j]["drives"][0] for j in TPL if j is not None)), flush=True)
    DS = {int(k): float(v) for k, v in (FS.get("deltas") or {}).items()} if F0.get("delta") is None else {}
    sh = {k: F0[k] for k in ("k1", "gamma", "c", "A_T")}; sh.update(dict(e15=float(F0.get("e15", 0.05))) if CP else {}); sh.update(dict(pn=float(F0["pn"]), v0=float(F0.get("v0", FS.get("v0", 2.374)))) if NS else {}); d = {j: DS.get(ALL[j], float(np.mean(list(DS.values())))) if DS else F0["delta"] for j in range(len(R))}
    fit = [ALL.index(v) for v in FIT]; hist = []
    sub = lambda rows: ctx[:4] + ([R[j] for j in rows], ctx[5])
    with Pool(12) as pool:
        for rnd in range(int(OPT.get("rounds", 2))):
            d = scan(pool, ctx, sh, d, fit)
            print("round %d  %5.0f s  deltas %s" % (rnd + 1, time.time() - t0, " ".join("%.2f" % d[j] for j in fit)), flush=True)
            def f(z):
                k1_, g_, c_ = (z[0], math.log(sh["gamma"]), z[1]) if FG else z
                p = dict(sh, k1=math.exp(k1_), gamma=math.exp(g_), c=math.exp(c_))
                S_ = run(pool, ctx, [(j, dict(p, delta=d[j])) for j in fit])
                Ap, L, e_ = (sprofile(p, sub(fit), S_, [Jof(j, s)[0] for j, s in zip(fit, S_)]) if ST else cprofile(p, sub(fit), S_) if CP else
                             wprofile(p, sub(fit), S_, [PWALL[j] for j in fit]) if PK else T.profile(p, sub(fit), S_)); hist.append(dict(p, A_T=Ap, L=L, rnd=rnd, **(dict(e15=e_) if CP else {})))
                if len(hist) % 10 == 1:
                    print("  %4d %5.0f s  L %.1f  A_T %.2f  k1 %.4g gamma %.4g c %.4g" % (len(hist), time.time() - t0, L, Ap, p["k1"], p["gamma"], p["c"]) + ("  e15 %.4f" % e_ if CP else ""), flush=True)
                return L
            z0 = np.log([sh["k1"], sh["c"]] if FG else [sh["k1"], sh["gamma"], sh["c"]]); st, nz = 0.1, (2 if FG else 3)
            r = minimize(f, z0, method="Nelder-Mead", options=dict(maxiter=int(OPT.get("maxiter", 60)), xatol=1e-3, fatol=0.5,
                         initial_simplex=np.vstack([z0] + [z0 + np.eye(nz)[i] * st for i in range(nz)])))
            b = min((h for h in hist if h["rnd"] == rnd), key=lambda h: h["L"]); sh = {k: b[k] for k in ("k1", "gamma", "c", "A_T") + (("e15",) if CP else ()) + (("pn", "v0") if NS else ())}
            print("round %d  %5.0f s  L %.1f  shared %s" % (rnd + 1, time.time() - t0, b["L"], " ".join("%s %.4g" % kv for kv in sh.items())), flush=True)
        d = scan(pool, ctx, sh, d, list(range(len(R))))                                     # every slice, shared parameters fixed
        print("all slices  %5.0f s  deltas %s" % (time.time() - t0, " ".join("%.2f" % d[j] for j in range(len(R)))), flush=True)
        S = run(pool, ctx, [(j, dict(sh, delta=d[j])) for j in range(len(R))], ntraj=2000, ch=6, seed0=9011)
    if ST:                                                                                   # split per slice at the final shared parameters
        JX = [Jof(j, s) for j, s in enumerate(S)]; QB = [qbest(sh, ctx[:4] + ([R[j]], ctx[5]), S[j], JX[j][0])[0] for j in range(len(R))]
        S0 = S; S = [(q * s[0] + (1 - q) * max(s[2] - s[1], 0.0) * J[0], s[1], s[2]) for q, s, J in zip(QB, S0, JX)]
    if CP:                                                                                   # copies at the final e15
        S0 = S; S = [cpy(s, sh["e15"]) for s in S0]
    L, parts = DF.nll(sh, ctx, S); Lf, pf = DF.nll(sh, sub(fit), [S[j] for j in fit]); WP = wnll(sh, ctx, S, PWALL)[1]
    rows = [dict(label=r["label"], V=r["V"], uV=ALL[j], delta=d[j], S=s[0].tolist(), coh=s[1], n2=s[2], kept=1.0, misfit=q["whittle"] / q["nbins"],
                 tone=q["tone_model"] / q["tone_data"] if q["tone_data"] > 0 else None, misfit_peaks=w["peak"] / w["npeak"] if w["npeak"] else None,
                 **(dict(q=QB[j], x0=JX[j][1], S_core=S0[j][0].tolist()) if ST else {}), **(dict(S_nocopy=S0[j][0].tolist()) if CP else {}))
            for j, (r, s, q, w) in enumerate(zip(R, S, parts, WP))]
    for o in rows:
        print("%-10s delta %5.2f  misfit %5.1f  tone m/d %s" % (o["label"], o["delta"], o["misfit"], "%.2f" % o["tone"] if o["tone"] else "-"), flush=True)
    wf = sum(q["whittle"] for q in pf) / sum(q["nbins"] for q in pf); wpf = [WP[j] for j in fit]
    mpk = sum(q["peak"] for q in wpf) / max(sum(q["npeak"] for q in wpf), 1); mrest = sum(q["whittle"] - q["peak"] for q in wpf) / sum(q["nbins"] - q["npeak"] for q in wpf)
    print("fitted slices: misfit in the peak windows %.2f, elsewhere %.2f per pair-bin" % (mpk, mrest), flush=True)
    print("fitted slices: Whittle %.2f per pair-bin (with tone %.2f)  %.0f s" % (wf, Lf / sum(q["nbins"] for q in pf), time.time() - t0), flush=True)
    opt = dict(OPT, rows=",".join(map(str, FIT)), bg="flat")
    json.dump(dict(name=NAME, label="flat background, delta free per slice" + ((", core + measured undriven line, q per slice" if TP else ", core + step, q per slice") if ST else "") + (", gamma fixed" if FG else "") + (", tone copies (e15 free)" if CP else "") + (", noise level (V/%g mV)^%.4f fixed" % (sh["v0"], sh["pn"]) if NS else ""), params=dict(sh, delta=None), deltas={str(ALL[j]): d[j] for j in fit},
                   opt=opt, flags=["both"], L=Lf, whittle_per_bin=wf, misfit_peaks=mpk, misfit_rest=mrest,
                   peaks=dict(W=W_PEAK, hw_kHz=HW) if PK else None, history=hist,
                   step=dict(dict(template="mean of the rows 10-30 uV, clipped", x_peak=TPL[None][0], area=TPL[None][2]) if TP else dict(w_kHz=W_ST, kappa_kHz=KAP),
                             q={str(ALL[j]): QB[j] for j in fit}) if ST else None,
                   copies=dict(e15=sh["e15"], fixed=[[a, f] for a, f in CPS if f is not None]) if CP else None),
              open(os.path.join(OUT, "fit_%s.json" % NAME), "w"), default=float)
    json.dump(dict(name=NAME, params=sh, fit_rows=FIT, rows=rows), open(os.path.join(OUT, "all_%s.json" % NAME), "w"), default=float)
