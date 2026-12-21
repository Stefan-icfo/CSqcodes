"""Stage B/C (handoff Sec. 5): joint D2 fit of #1. Shared parameters (n_T = 1 units, kHz): delta, k1 = K n_T, k2 = K2 n_T^2, gamma
(= Gamma/2pi, linear HWHM), c (drive: e = c V/mV), A_T (gain x thermal area, k fW); optional tau = noise level of the driven rows relative
to the undriven row (T_eff change with drive, Sec. 5 Stage B; fixed to 1 unless 'tau' is given). Rows: the undriven average of the
10-30 uV rows (drive set to 0), low-drive controls 0.107, 0.185, 0.319 mV, resolved 0.552-5.907 mV (3.418 excluded by rule; 7.088,
8.506 sit on the fixed 15 kHz line). Model mean PSD mu = N + floor + A_T S (Eq. 11; S = d2model spectrum on the data bins), Whittle/Gamma
deviance (Eq. 12, minus its value for mu = P: ~0.5 per bin for a perfect model) on the raw P, adjacent pairs of 70.4 Hz bins averaged, with
M from the burst scatter and the background-run noise propagated; masked: |x| < 0.7 kHz (tone window) and the fixed lines (fixed_lines_1.json,
+ background line 17.12 kHz); window -15 < x < 30 kHz. Tone window: total power at |x| < 0.7 kHz (data minus N and floor) against
A_T (|<a>|^2 + model continuum in the window), 3 % systematic. Common random numbers (fixed seeds); Nelder-Mead in transformed
parameters; rows (and chunks of trajectories) simulated in parallel; search without the midpoint corrector (within Monte Carlo noise at
dt = 2 us, checks.json), final evaluation with 4x the trajectories, the corrector and new seeds.
usage: python d2fit.py NAME [only=undriven|driven] [k2=0] [tau] [ntraj=2000] [trec=0.0284] [burn=0.008] [chunks=1] [maxiter=400]
[p_<name>=start value] [start=fit_X.json] -> out_v1/fit_NAME.json"""
import os, sys, json, time, numpy as np
from multiprocessing import Pool
import fe_data as FD, d2model as D

ARGS = sys.argv[1:]; NAME = ARGS[0] if ARGS else "D2"; OPT = {a.split("=")[0]: a.split("=")[1] for a in ARGS[1:] if "=" in a}; FLAGS = [a for a in ARGS[1:] if "=" not in a]
NTRAJ, MAXIT, CH = int(OPT.get("ntraj", 1000)), int(OPT.get("maxiter", 400)), int(OPT.get("chunks", 1)); K2FIX = float(OPT["k2"]) if "k2" in OPT else None
TREC, BURN = float(OPT.get("trec", 0.0284)), float(OPT.get("burn", 0.008))   # record 28.4 ms (Hann, 35 Hz) x NTRAJ trajectories
UND = [10, 12, 14, 17, 21, 25, 30]; LOW = [107, 185, 319]; RES = [552, 795, 1145, 1648, 2374, 4102, 5907]
if OPT.get("only") == "undriven":
    LOW, RES = [], []
if OPT.get("only") == "driven":
    UND = []
if "rows" in OPT:                                 # explicit drive rows (uV, comma-separated), driven only
    UND, LOW, RES = [], [], [int(v) for v in OPT["rows"].split(",")]
SB = OPT.get("win") == "sb"                       # sideband windows: resolved rows only, local linear baseline per window (nuisance)
if SB:
    UND, LOW = [], []
XLO, XHI, TONE = -15.0, 30.0, 0.7
BGN = (lambda b: b if b == "flat" else int(b))(OPT.get("bg", "0"))   # bg=N: smooth background per row (N Gaussians), bg=flat: a constant (mu_of)
NAMES = ["delta", "k1", "k2", "gamma"] + (["c"] if LOW + RES else []) + ["A_T"] + (["tau"] if "tau" in FLAGS else [])
NAMES = [k for k in NAMES if not (k == "k2" and K2FIX is not None)]
POS = {"k1", "gamma", "c", "A_T", "tau"}


def prepare():
    x, rows, C = FD.data(UND + LOW + RES, with_bursts=True); bw = np.median(np.diff(x)) * 1e3
    fbg, Sb = FD.load(FD.BG - 1); Sb = Sb[np.isfinite(Sb).all(1)]; MN = len(Sb) * Sb.mean(0) ** 2 / Sb.var(0, ddof=1)
    FL = json.load(open(os.path.join(FD.INP, "fixed_lines_1.json"))); pad = FL["pad_kHz"]
    IV = [(l["lo"] - pad, l["hi"] + pad) for l in FL["fixed"]] + [(17.12 - 0.15, 17.12 + 0.15)]
    mask = np.any([(x > a) & (x < b) for a, b in IV], 0)
    use = (x > XLO) & (x < XHI) & (np.abs(x) >= TONE) & ~mask; tw = np.abs(x) < TONE
    grp = ([("undriven", UND)] if UND else []) + [("%.3f mV" % (v / 1e3), [v]) for v in LOW + RES]; R = []
    for lab, vs in grp:
        rr = [r for r in rows if r["drive_uV"] in vs]; P = np.mean([r["P"] for r in rr], 0); M = np.sum([r["M"] for r in rr], 0)
        N = rr[0]["N"]; fl = float(np.mean([r["floor"] for r in rr])); V = 0.0 if lab == "undriven" else vs[0] / 1e3; h = rr[0].get("h")
        R.append(dict(label=lab, V=V, drives=vs, P=P, N=N, floor=fl, h=h, var=P ** 2 / M + N ** 2 / MN,
                      tone=float(np.sum(((P - N - fl) / (1.0 if h is None else h))[tw]) * bw), use=use, wins=None))
    if SB:                                         # windows around the tracked sidebands (stageA_1.json): strong w-1.5..w+2.5, weak -w-1.5..-w+1.5
        W = {round(o["drive_mV"], 3): o["main"]["x0"] for o in json.load(open(os.path.join(FD.INP, "stageA_1.json")))["rows"] if o.get("main")}
        for r in R:
            w = W[round(r["V"], 3)]; wins = [use & (x > w - 1.5) & (x < w + 2.5), use & (x > -w - 1.5) & (x < -w + 1.5)]
            if 2 * w + 1.5 < XHI:                  # the curved line near 2 w_j (harmonics.py: strong side, u = 1.87-2.0)
                wins.append(use & (x > 2 * w - 1.5) & (x < 2 * w + 1.5) & ~wins[0])
            r.update(use=np.any(wins, 0), wins=wins, w=w)
    return x, bw, use, tw, R, IV


def mu_of(p, r, S, x):
    """model mean PSD of a row (Eq. 11); in sideband-window mode plus a weighted-least-squares linear baseline in each window"""
    g = 1.0 if r.get("h") is None else r["h"]                    # readout filter (FE_FILTER): signal and background seen through h
    mu = r["N"] + r["floor"] + g * p["A_T"] * 1e3 * S
    if BGN and not r["wins"]:                      # whole-spectrum mode: background per row, BGN Gaussians (sigma = spacing) or a constant, WLS
        if BGN == "flat":
            B = np.ones((len(x), 1))
        else:
            c = np.linspace(XLO, XHI, BGN); B = np.exp(-0.5 * ((x[:, None] - c) / (c[1] - c[0])) ** 2)
        B = B * (g if np.ndim(g) == 0 else g[:, None])
        u = r["use"]; sw = 1 / np.sqrt(r["var"][u])
        mu = mu + B @ np.linalg.lstsq(B[u] * sw[:, None], (r["P"] - mu)[u] * sw, rcond=None)[0]
    for wm in r["wins"] or []:
        t = x[wm] - x[wm].mean(); wt = 1 / r["var"][wm]; d = (r["P"] - mu)[wm]
        A = np.array([[wt.sum(), (wt * t).sum()], [(wt * t).sum(), (wt * t * t).sum()]]); b = np.linalg.solve(A, [(wt * d).sum(), (wt * d * t).sum()])
        mu = mu.copy(); mu[wm] += b[0] + b[1] * t
    return mu


def inp(r, a):
    """data or model mean minus background and floor; divided by the readout shape h in filter mode (input-referred)"""
    return (a - r["N"] - r["floor"]) / (1.0 if r.get("h") is None else r["h"])


def pairs(a, use):
    i = np.where(use)[0]; i = i[:len(i) // 2 * 2].reshape(-1, 2); i = i[i[:, 1] - i[:, 0] == 1]
    return a[i].mean(1)


def sim_task(args):
    """one chunk of one row; driven rows may carry the noise level tau (K, K2, eps, gain fixed in the undriven units): d2model takes
    k = K nT, so pass k1 tau, k2 tau^2, e/sqrt(tau), nT = tau; the spectrum is then in undriven units"""
    p, V, seed, ntraj, xc, bw, trec, burn, pc = args
    tau = p.get("tau", 1.0) if V > 0 else 1.0
    s = D.simulate(p["delta"], p["k1"] * tau, p["k2"] * tau ** 2, p["gamma"], p.get("c", 0.0) * V / np.sqrt(tau), nT=tau, ntraj=ntraj, seed=seed, T_rec=trec, burn=burn, pc=pc)
    return D.to_bins(s, xc, bw), s["mean"], s["n2"]


def unpack(z):
    p = {k: (float(np.exp(v)) if k in POS else float(v)) for k, v in zip(NAMES, z)}
    if K2FIX is not None:
        p["k2"] = K2FIX
    return p


def model(p, pool, ctx, ntraj=NTRAJ, ch=CH, pc=False):
    x, bw, use, tw, R, IV = ctx
    T = [(p, r["V"], 1000 * i + k + 11 + 500 * pc, ntraj // ch, x, bw, TREC, BURN, pc) for i, r in enumerate(R) for k in range(ch)]
    out = pool.map(sim_task, T); sims = []
    for i in range(len(R)):
        o = out[i * ch:(i + 1) * ch]
        sims.append((np.mean([a[0] for a in o], 0), abs(np.mean([a[1] for a in o])) ** 2, float(np.mean([a[2] for a in o]))))
    return sims


def nll(p, ctx, sims):
    x, bw, use, tw, R, IV = ctx; tot, parts = 0.0, []
    for r, (S, coh, n2) in zip(R, sims):
        mu = mu_of(p, r, S, x); u = r["use"]
        Pm, mm, vm = pairs(r["P"], u), pairs(mu, u), pairs(r["var"], u) / 2
        Meff = mm ** 2 / vm; mm = np.maximum(mm, 1e-6)
        Lw = float(np.sum(Meff * (np.log(mm / Pm) + Pm / mm - 1)))
        mt = p["A_T"] * 1e3 * (coh + np.sum(S[tw]) * bw); dt_ = r["tone"]
        Lt = 0.5 * ((mt - dt_) / (0.03 * max(abs(dt_), 1e3))) ** 2 if r["V"] > 0 else 0.0
        parts.append(dict(label=r["label"], whittle=Lw, tone=Lt, nbins=int(len(Pm)), tone_data=dt_, tone_model=mt, coh=coh, n2=n2))
        tot += Lw + Lt
    return tot, parts


def start():
    s0 = dict(delta=0.1, k1=12.0, k2=0.0, gamma=0.3, c=0.6, A_T=150.0, tau=1.0)
    f = OPT.get("start")
    if f:
        s0.update(json.load(open(os.path.join(FD.OUT, f)))["params"])
    for k in list(OPT):
        if k.startswith("p_"):
            s0[k[2:]] = float(OPT[k])
    return np.array([np.log(s0[k]) if k in POS else s0[k] for k in NAMES])


if __name__ == "__main__":
    from scipy.optimize import minimize
    ctx = prepare(); x, bw, use, tw, R, IV = ctx
    print("rows:", [(r["label"], round(r["tone"] / 1e3, 2)) for r in R], "| pair-bins per row:", len(pairs(x, use)), "| parameters", NAMES, flush=True)
    hist = []; t0 = time.time()
    with Pool(min(len(R) * CH, 12)) as pool:
        def f(z):
            p = unpack(z); sims = model(p, pool, ctx); L, parts = nll(p, ctx, sims); hist.append(dict(p=p, L=L))
            if len(hist) % 10 == 1:
                print("%4d  %5.0f s  L %.1f  " % (len(hist), time.time() - t0, L) + " ".join("%s %.4g" % (k, v) for k, v in p.items()), flush=True)
            return L
        z0 = start()
        if "eval" in FLAGS:                                            # evaluation only, at the start parameters
            res = type("R", (), dict(x=z0, fun=float("nan")))()
        else:
            st = np.array([0.4] * len(NAMES)) * np.array([1.0 if k != "k2" else 3.75 for k in NAMES])   # delta 0.4 kHz, k2 1.5 kHz, others x1.5
            sim0 = np.vstack([z0] + [z0 + np.eye(len(z0))[j] * st[j] for j in range(len(z0))])
            res = minimize(f, z0, method="Nelder-Mead", options=dict(maxiter=MAXIT, xatol=1e-3, fatol=0.5, adaptive=True, initial_simplex=sim0))
        pb = unpack(res.x); Ls = res.fun                                 # final: 4x trajectories in chunks of NTRAJ, corrector, new seeds
        sims = model(pb, pool, ctx, ntraj=4 * NTRAJ, ch=4 * CH, pc=True); Lb, parts = nll(pb, ctx, sims)
    nb = sum(q["nbins"] for q in parts)
    print("search L %.1f; final evaluation (4x trajectories, corrector, new seeds):" % Ls)
    print("best (%d evaluations, %.0f s): L %.1f over %d pair-bins (%.2f per bin; 0.5 = noise only) " % (len(hist), time.time() - t0, Lb, nb, Lb / nb) +
          " ".join("%s %.4g" % (k, v) for k, v in pb.items()), flush=True)
    for q in parts:
        print("  %-10s deviance %.1f / %d bins (%.2f)  tone window data %.2f model %.2f k fW  <|a|^2> %.3f |<a>|^2 %.4f" % (
            q["label"], q["whittle"], q["nbins"], q["whittle"] / q["nbins"], q["tone_data"] / 1e3, q["tone_model"] / 1e3, q["n2"], q["coh"]))
    json.dump(dict(name=NAME, params=pb, names=NAMES, k2_fixed=K2FIX, flags=FLAGS, opt=OPT, ntraj=NTRAJ, L=Lb, parts=parts, window=[XLO, XHI], tone=TONE,
                   masks=IV, rows=[dict(label=r["label"], V=r["V"], drives=r["drives"]) for r in R], nfev=len(hist),
                   history=[dict(L=h["L"], **h["p"]) for h in hist], model=[dict(label=r["label"], S=s[0].tolist(), coh=s[1], n2=s[2]) for r, s in zip(R, sims)]),
              open(os.path.join(FD.OUT, "fit_%s.json" % NAME), "w"), default=float)
