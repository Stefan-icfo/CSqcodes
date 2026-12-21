"""#1, v5 setup (7 drives, flat background, tone constraint, fixed-line masks, Whittle): thermal ensemble of exact Duffing orbits ('Jacobi fit')
instead of the stochastic simulation.
Orbits: Dykman, Rastelli, Roukes, Weig, PRL 122, 254301 (2019), Suppl. Eqs. (10)-(16), in our units b = zeta (Q0 + i P0), zeta = (e/k1)^(1/3),
tau = w s with w = k1^(1/3) e^(2/3), beta^(-1/3) = dt = delta/w, h = e zeta h_RWA. Fourier components z_m (m != 0): Suppl. Eq. (21) with the
denominator 1 - (-1)^m exp(m pi K'/K) and the double pole tau_p = 2K + i u inside the period cell (4K, 2K + 2iK') (zc); mean z_0 and <|b|^2> from
the cn form sampled over a period. Populations: Boltzmann in quasienergy at Dykman's local pseudotemperature T0 = (2 k1 x0^2 - delta)/2 (theta = 1),
p(h) ~ T_h exp(-(h - h0)/T0). Comb line at lab offset l nu(h) (power zeta^2 |z_{-l}|^2): Lorentzian of HWHM |l| gamma; orbit-to-orbit spread of
z_0: Lorentzian of HWHM 2 gamma at the drive.
usage: python jacobi_fit.py check | validate | fit | eval | plot      (outputs in out_jacobi/; inputs from out_v1/)"""
import os, sys, json, math, time, datetime, numpy as np
from scipy.special import ellipj, ellipk, ellipkm1, ellipkinc
HERE = os.path.dirname(os.path.abspath(__file__)); MODE = sys.argv[1] if len(sys.argv) > 1 else ""
ROWS7 = [552, 795, 1145, 1648, 2374, 4102, 5907]
import fe_data as FD
OUT, JOUT = FD.OUT, FD.JOUT                     # out_v1 / out_jacobi, or out_filter/<FE_FILTER>/v1, /jacobi
ROWS = ROWS7 if MODE == "fit" else [r["drive_uV"] for r in FD.ladder() if r["drive_uV"] >= 400 and r["drive_uV"] != 3418]
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "..", "..", "simulations")))
sys.argv = ["thermal_duffing_fit.py", "JB", "rows=" + ",".join(map(str, ROWS)), "bg=flat"]
import thermal_duffing_fit as T
DF = T.DF
F5 = os.path.join(OUT, "fit_TDflat7.json"); V5 = json.load(open(F5)) if os.path.exists(F5) else None   # v5; None until fitted (filter mode)


def orb(dt, ht):
    """orbits of h_RWA = R^2/4 - dt R/2 - Q0 around the minimum at quasienergies ht (Suppl. Eqs. 13-16): a1 > a2, b1, b2, m_h, K, K', u"""
    c = dt * dt + 4 * ht; C = np.zeros((len(ht), 4, 4)); C[:, 0, 1], C[:, 0, 2], C[:, 0, 3] = 2 * c, 16, 16 * dt - c * c
    C[:, 1, 0] = C[:, 2, 1] = C[:, 3, 2] = 1; r = np.linalg.eigvals(C); r = np.take_along_axis(r, np.argsort(abs(r.imag), 1), 1)
    a1, a2, a3, a4 = r[:, :2].real.max(1), r[:, :2].real.min(1), r[:, 2].real, abs(r[:, 2].imag)
    b1, b2 = np.hypot(a1 - a3, a4), np.hypot(a2 - a3, a4); m = np.clip(((a1 - a2) ** 2 - (b1 - b2) ** 2) / (4 * b1 * b2), 1e-16, 1)
    return a1, a2, b1, b2, m, ellipk(m), ellipkm1(m), ellipkinc(np.arccos((b1 - b2) / (b1 + b2)), 1 - m)


def zc(m, b1, b2, K, Kp, u):
    """z_m, m != 0 (Q0 units, t = 0 at the turning point X = a2): Eq. (21) with 1 - (-1)^m exp(m pi K'/K) and tau_p = 2K + i u, overflow-free"""
    n = abs(m); s = (-1.0) ** n; q = n * np.pi ** 2 * b1 * b2 / (8 * K * K) / (1 - s * np.exp(-n * np.pi * Kp / K))
    return q * (s * np.exp(-n * np.pi * u / (2 * K)) if m < 0 else np.exp(-n * np.pi * (2 * Kp - u) / (2 * K)))


def zprinted(m, b1, b2, K, Kp, u, user=False):
    """Eq. (21) as printed (user=False) or with the user's denominator (user=True), both with the paper's pole tau_p^(2) = i (2K' + u)"""
    y2 = 2 * Kp + u; d = 1 - ((-1.0) ** m * np.exp(m * np.pi * Kp / K) if user else np.exp(2 * m * np.pi * Kp / K))
    return -m * np.pi ** 2 * b1 * b2 / (8 * K * K) * np.exp(m * np.pi * y2 / (2 * K)) / d


def samp(dt, ht, a1, a2, b1, b2, m, K, ns=128):
    """Q0 + i P0 on ns uniform points of one period (Eq. 15 with Eq. 12 and P0 = dX/dtau / 2), first point the turning point X = a2"""
    sn, cn, dn, _ = ellipj(4 * K[:, None] * np.arange(ns) / ns, m[:, None]); A, B = a1 * b2 + a2 * b1, a1 * b2 - a2 * b1
    den = (b1 + b2)[:, None] + (b1 - b2)[:, None] * cn; X = (A[:, None] - B[:, None] * cn) / den
    return (X * X - 4 * ht[:, None] - dt * dt) / 4 + 0.5j * ((b1 * b2) ** 1.5 * (a1 - a2))[:, None] * sn * dn / den ** 2


FG = np.arange(-30e3, 45e3, 4.0)                                                  # fine frequency grid (Hz) of the line density


def row(delta, k1, gamma, e, xb, bw, n=8000, H=16.0, L=8, ns=256, nc=1000, wt="B"):
    """one drive row: binned PSD per Hz of conj(b - <b>) on bins xb (kHz, width bw Hz), |<b>|^2, <|b|^2>, diagnostics.
    wt: 'B' Boltzmann at T0 through the well, 'V' flux-balance weights T(h) = (2 k1 <r^2>_A - delta)/2 (handoff agent_jacobi_sidebands Eq. 9-10)"""
    zt, w = (e / k1) ** (1 / 3), k1 ** (1 / 3) * e ** (2 / 3); dt = delta / w
    q = np.roots([1, 0, -dt, -1]); q = np.sort(q[abs(q.imag) < 1e-9].real); hR = lambda Q: Q ** 4 / 4 - dt * Q * Q / 2 - Q
    h0, T0 = hR(q[-1]), (2 * q[-1] ** 2 - dt) * w / (2 * e * zt)                     # T0 = (2 k1 x0^2 - delta)/2 in h_RWA units
    H = 80.0 if wt == "V" and H == 16.0 else H                                       # V: heavy tail (~exp(-sqrt h)), out to 80 T0
    hmax = h0 + H * T0 if len(q) == 1 else min(h0 + H * T0, hR(q[0]))                 # bistable: orbits inside the separatrix only
    t = (np.arange(n) + 0.5) / n; ht = h0 + (hmax - h0) * (t * t if wt == "V" else t); dh = (hmax - h0) * (2 * t if wt == "V" else 1.0) / n   # V: quadratic grid
    a1, a2, b1, b2, m, K, Kp, u = orb(dt, ht); Ts = 8 * K / np.sqrt(b1 * b2) / w; nu = 2 * np.pi / Ts; p = Ts * np.exp(-(ht - h0) / T0) * dh; p /= p.sum()
    jc = np.arange(n // (2 * nc), n, n // nc); f = samp(dt, ht[jc], a1[jc], a2[jc], b1[jc], b2[jc], m[jc], K[jc], ns)   # orbit mean, <|b|^2>: coarse
    z0, n2 = np.interp(ht, ht[jc], f.real.mean(1)), np.interp(ht, ht[jc], (abs(f) ** 2).mean(1))
    if wt == "V":                                     # <r^2>_A by Green's theorem along the coarse orbits; T(h) in h_RWA units; w_V = exp(-int dh/T)
        bq = zt * f; r2 = abs(bq) ** 2; g = e * bq.real - (k1 * r2 - delta) * r2
        Tv = 0.5 * (2 * k1 * np.interp(ht, ht[jc], 0.5 * (r2 * g).mean(1) / g.mean(1)) - delta) / (e * zt)
        lw = -(ht[0] - h0) / Tv[0] - np.concatenate([[0], np.cumsum((1 / Tv[:-1] + 1 / Tv[1:]) / 2 * np.diff(ht))]); p = Ts * np.exp(lw - lw.max()) * dh; p /= p.sum()
    df, M = FG[1] - FG[0], 1 << int(np.ceil(np.log2(2 * len(FG)))); lag = np.fft.fftfreq(M, 1 / (M * df)); D, pl = {}, {}
    for l in range(-L, L + 1):          # line powers deposited on FG (linear sharing), grouped by Lorentzian HWHM (2 gamma at l = 0, else |l| gamma)
        pw, pos = (np.array([zt * zt * (p @ z0 ** 2 - (p @ z0) ** 2)]), np.zeros(1)) if l == 0 else (p * zt * zt * zc(-l, b1, b2, K, Kp, u) ** 2, l * nu * 1e3)
        k = (pos - FG[0]) / df; ok = (k >= 0) & (k < len(FG) - 1); i = k[ok].astype(int); fr = k[ok] - i; g = max(abs(l), 2 * (l == 0))
        D[g] = D.get(g, 0) + np.bincount(i, pw[ok] * (1 - fr), len(FG)) + np.bincount(i + 1, pw[ok] * fr, len(FG)); pl[l] = float(pw.sum())
    Sf = sum(np.fft.irfft(np.fft.rfft(Dg, M) * np.fft.rfft(g * gamma * 1e3 / np.pi / (lag ** 2 + (g * gamma * 1e3) ** 2)), M)[:len(FG)] for g, Dg in D.items())
    S = T.DM.to_bins(dict(f=FG, S=Sf), xb, bw); coh, nb = float((zt * (p @ z0)) ** 2), float(zt * zt * (p @ n2))
    o = np.argsort(nu); cp = np.cumsum(p[o])                                         # nu(h) is not monotonic: quantiles by sorting
    dg = dict(T0=float(T0 * e * zt), x0=float(zt * q[-1]), bistable=len(q) == 3, cut=float(math.exp(-(hmax - h0) / T0)), nu_mean=float(p @ nu),
              nu_lo=float(np.interp(0.05, cp, nu[o])), nu_hi=float(np.interp(0.95, cp, nu[o])), nu0=float(nu[0]), nu_min=float(nu.min()),
              h_numin=float((ht[nu.argmin()] - h0) / T0), U=pl, coh=coh, n2=nb, unrep=float(1 - (coh + sum(pl.values())) / nb), R21=pl[2] / pl[1], Rw=pl[-1] / pl[1])
    return S, coh, nb, dg


def model(p, ctx, **kw):
    x, bw, R = ctx[0], ctx[1], ctx[4]; win = (x > DF.XLO - 1) & (x < DF.XHI + 1); sims, dg = [], []
    for r in R:
        S = np.zeros(len(x)); s, coh, n2, d = row(p["delta"], p["k1"], p["gamma"], p["c"] * r["V"], x[win], bw, **kw); S[win] = s
        sims.append((S, coh, n2)); dg.append(d)
    return sims, dg


def check():
    """the closed forms against numerically integrated orbits (Suppl. Eq. 10, solve_ivp) and the FFT of the cn form; v5 grid convergence"""
    from scipy.integrate import solve_ivp
    from scipy.optimize import brentq
    pv = V5["params"]; cases = [("beta = 2/27 (PRL Fig. 1)", (27 / 2) ** (1 / 3), [-2.9, -2.52, -1.68, -0.84])]
    for V in (0.552, 5.907):
        e = pv["c"] * V; w = pv["k1"] ** (1 / 3) * e ** (2 / 3); dt = pv["delta"] / w; Qs = max(np.roots([1, 0, -dt, -1]).real)
        h0 = Qs ** 4 / 4 - dt * Qs * Qs / 2 - Qs; T0 = (2 * Qs * Qs - dt) / 2 * (pv["k1"] / e) ** (2 / 3)
        cases.append(("v5, %.3f mV (dt = %.3f)" % (V, dt), dt, [h0 + k * T0 for k in (0.05, 1, 3, 8)]))
    out = []
    for lab, dt, hs in cases:
        q = np.sort(np.roots([1, 0, -dt, -1]).real); Qs = q[-1]; hR = lambda Q, h=0: Q ** 4 / 4 - dt * Q * Q / 2 - Q - h
        for h in hs:
            Qin = brentq(hR, q[1] if len(q) == 3 and abs(np.roots([1, 0, -dt, -1]).imag).max() < 1e-9 else Qs - 50, Qs - 1e-12, args=(h,))
            rhs = lambda t, y: [y[1] * (y[0] ** 2 + y[1] ** 2 - dt), -y[0] * (y[0] ** 2 + y[1] ** 2 - dt) + 1]
            ev = lambda t, y: y[1]; ev.direction = 1; tm, te = 10.0, []            # period: next upward crossing of P0 = 0, initial one excluded
            while not te:
                s = solve_ivp(rhs, (0, tm), [Qin, 0.0], method="DOP853", rtol=1e-12, atol=1e-13, events=ev, dense_output=True)
                te = [t for t in s.t_events[0] if t > 1e-6]; tm *= 2
            Tn = te[0]
            g = s.sol(np.arange(1024) * Tn / 1024); zn = np.fft.fft(g[0] + 1j * g[1]) / 1024
            a1, a2, b1, b2, m, K, Kp, u = orb(dt, np.array([h])); zf = np.fft.fft(samp(dt, np.array([h]), a1, a2, b1, b2, m, K, 1024)[0]) / 1024
            Tc = float(8 * K[0] / np.sqrt(b1[0] * b2[0]))
            for mm in range(-4, 5):
                if mm == 0:
                    continue
                zN = zn[mm]; zF = zf[mm]; zC = zc(mm, b1, b2, K, Kp, u)[0]; zP = zprinted(mm, b1, b2, K, Kp, u)[0]; zU = zprinted(mm, b1, b2, K, Kp, u, True)[0]
                out.append(dict(case=lab, h=float(h), m=mm, T_ode=Tn, T_eq16=Tc, mh=float(m[0]), Kp_K=float(Kp[0] / K[0]), num=abs(zN), cn_fft=abs(zF),
                                phase_cn_vs_num=float(np.angle(zF / zN)) if abs(zN) > 1e-14 else 0.0, corrected=float(zC), printed=float(zP), user_paper_pole=float(zU)))
    json.dump(out, open(os.path.join(JOUT, "jacobi_check.json"), "w"), indent=0)
    print("%-26s %7s %3s %9s %9s %9s %10s %10s %10s %8s" % ("case", "h", "m", "|z| ode", "cn fft", "corr.", "printed", "user/paper", "T ode/16", "phase"))
    for o in out:
        print("%-26s %7.3f %3d %9.2e %9.2e %9.2e %10.2e %10.2e %10.6f %8.3f" % (o["case"], o["h"], o["m"], o["num"], o["cn_fft"], abs(o["corrected"]),
              abs(o["printed"]), abs(o["user_paper_pole"]), o["T_ode"] / o["T_eq16"], o["phase_cn_vs_num"]))
    big = [o for o in out if o["num"] > 1e-8 * max(q["num"] for q in out if q["case"] == o["case"] and q["h"] == o["h"])]
    for k in ("cn_fft", "corrected", "printed", "user_paper_pole"):
        print("max relative error of |z_m| (%-15s): m<0 %.1e  m>0 %.1e" % (k, max(abs(abs(o[k]) / o["num"] - 1) for o in big if o["m"] < 0),
              max(abs(abs(o[k]) / o["num"] - 1) for o in big if o["m"] > 0)))
    print("signed: corrected vs cn-FFT (real parts, t = 0 at X = a2): max |diff|/|z| %.1e" % max(abs(o["corrected"] - o["cn_fft"] * np.sign(o["corrected"])) / o["num"] for o in big))
    ctx = T.prepare(); p = dict(pv)                                                           # grid convergence at v5 for the 7 rows
    a = model(p, ctx)[1]; b = model(p, ctx, n=320, H=20.0, L=10, ns=256)[1]
    for r, d1, d2 in zip(ctx[4], a, b):
        print("%-9s nu %.2f (%.2f-%.2f) kHz  T0 %.3f x0 %.3f  U-1/U+1 %.4f (%.4f)  U+2/U+1 %.4f (%.4f)  unrep %.1e  coh/n2 %.3f%s" % (
            r["label"], d1["nu_mean"], d1["nu_lo"], d1["nu_hi"], d1["T0"], d1["x0"], d1["Rw"], d2["Rw"], d1["R21"], d2["R21"], d1["unrep"], d1["coh"] / d1["n2"],
            "  BISTABLE cut %.1e" % d1["cut"] if d1["bistable"] else ""))


def fit():
    from scipy.optimize import minimize
    ctx = T.prepare(); hist = []; t0 = time.time(); FREE = ["delta", "k1", "gamma", "c"]
    un = lambda z: dict(delta=float(z[0]), k1=math.exp(z[1]), gamma=math.exp(z[2]), c=math.exp(z[3]))
    def f(z):
        p = un(z); A, L, _ = T.profile(p, ctx, model(p, ctx, n=4000, nc=500)[0]); hist.append(dict(p, A_T=A, L=L))   # search: 4000 orbits
        if len(hist) % 25 == 1:
            print("%4d %5.0f s  L %.1f  A_T %.2f  " % (len(hist), time.time() - t0, L, A) + " ".join("%s %.4g" % kv for kv in p.items()), flush=True)
        return L
    starts = [json.load(open(os.path.join(JOUT, "fit_JB_flat7_coarse.json")))["params"], V5["params"], json.load(open(os.path.join(OUT, "fit_TD_bg7.json")))["params"]]
    res = []
    for s in starts:                    # first start: the optimum of the superseded coarse-quadrature fit (160 orbits, fit_JB_flat7_coarse.json)
        z0 = np.array([s["delta"], math.log(s["k1"]), math.log(s["gamma"]), math.log(s["c"])])
        r = minimize(f, z0, method="Nelder-Mead", options=dict(maxiter=400, xatol=1e-4, fatol=0.05, adaptive=True,
                                                                 initial_simplex=np.vstack([z0] + [z0 + np.eye(4)[j] * 0.25 for j in range(4)])))
        r = minimize(f, r.x, method="Nelder-Mead", options=dict(maxiter=200, xatol=1e-5, fatol=0.01, adaptive=True))   # restart
        res.append((r.fun, r.x)); print("start %s -> L %.1f  %s" % ({k: round(s[k], 3) for k in FREE}, r.fun, un(r.x)), flush=True)
    Lb, zb = min(res, key=lambda t: t[0]); pb = un(zb); sims, dg = model(pb, ctx); A, L, parts = T.profile(pb, ctx, sims); pb["A_T"] = A   # final: 8000
    json.dump(dict(name="JB_flat7", label="thermal ensemble of exact orbits (Jacobi), Boltzmann at T0, Lorentzian |l| gamma", params=pb, L=L, L_search=Lb, parts=parts,
                   starts=[dict(L=float(a), **un(b)) for a, b in res], rows=[dict(label=r["label"], V=r["V"], drives=r["drives"]) for r in ctx[4]],
                   diag=dg, model=[dict(label=r["label"], S=s[0].tolist(), coh=s[1], n2=s[2]) for r, s in zip(ctx[4], sims)], nfev=len(hist), history=hist[::5]),
              open(os.path.join(JOUT, "fit_JB_flat7.json"), "w"), default=float)
    nb = sum(q["nbins"] for q in parts); print("best L %.1f (%.2f per bin), %d evaluations, %.0f s: %s" % (L, sum(q["whittle"] for q in parts) / nb, len(hist), time.time() - t0, pb))
    for q, d in zip(parts, dg):
        print("  %-9s misfit %.2f  tone m/d %.2f  nu %.2f kHz  T0 %.3f  U-1/U+1 %.3f  U+2/U+1 %.4f" % (q["label"], q["whittle"] / q["nbins"], q["tone_model"] / q["tone_data"],
              d["nu_mean"], d["T0"], d["Rw"], d["R21"]))


def evaluate():
    """all monostable slices >= 0.4 mV, background re-fitted per slice as in the fit: the Jacobi fit (B weights, flat background); and at each saved
    fit's own parameters and gain (measured damping), the orbit ensemble with B or V weights next to that fit's stochastic spectra (all_*.json)"""
    ctx = T.prepare(); runs = [("jacobi_fit", json.load(open(os.path.join(JOUT, "fit_JB_flat7.json")))["params"], "flat", "B", None)]; out = {}
    for f, fn, an, bgn in (("v5", "fit_TDflat7.json", "all_TDflat7.json", "flat"), ("v6", "fit_TD_bg7.json", "all_TD_bg7.json", 5)):
        P = json.load(open(os.path.join(OUT, fn)))["params"]; runs += [("jacobi_%s_B" % f, P, bgn, "B", None), ("jacobi_%s_V" % f, P, bgn, "V", None), ("stochastic_%s" % f, P, bgn, None, an)]
    for k, p, bgn, wt, an in runs:
        DF.BGN = bgn
        if an:
            St = {o["uV"]: o for o in json.load(open(os.path.join(OUT, an)))["rows"]}
            sims, dg = [(np.array(St[r["drives"][0]]["S"]), St[r["drives"][0]]["coh"], St[r["drives"][0]]["n2"]) for r in ctx[4]], [{}] * len(ctx[4])
        else:
            sims, dg = model(p, ctx, wt=wt)
        L, parts = DF.nll(p, ctx, sims)
        out[k] = dict(params=p, bg=bgn, weights=wt, rows=[dict(label=r["label"], uV=r["drives"][0], S=s[0].tolist(), coh=s[1], n2=s[2], misfit=q["whittle"] / q["nbins"],
                                                              tone=q["tone_model"] / q["tone_data"], **{kk: d[kk] for kk in ("T0", "x0", "bistable", "cut", "nu_mean", "Rw", "R21", "unrep") if kk in d})
                                                         for r, s, q, d in zip(ctx[4], sims, parts, dg)])
        print("%-14s" % k, " ".join("%s %.2f" % (o["label"].split()[0], o["misfit"]) for o in out[k]["rows"]), flush=True)
    DF.BGN = "flat"; json.dump(out, open(os.path.join(JOUT, "jacobi_eval.json"), "w"), default=float)


def plot():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    E = json.load(open(os.path.join(JOUT, "jacobi_eval.json"))); A = json.load(open(os.path.join(OUT, "all_TDflat7.json"))); St = {o["uV"]: o for o in A["rows"]}
    x, bw, use, tw, R, IV = T.prepare(); w = (x > -15) & (x < 30); pJ, pV = E["jacobi_fit"]["params"], V5["params"]
    DAY = datetime.datetime.fromtimestamp(FD.ladder()[0]["t_start"]).strftime("%Y-%m-%d")
    TL = next("fridge %.0f mK" % (1e3 * float(l.split()[2])) for l in open(os.path.join(FD.HERE, *[".."] * 4, "minmaxtemp_triton2_CD12_B5_F4.txt")) if l.split()[0] == DAY)
    pages = np.array_split(np.arange(len(R)), 3)
    for k, idx in enumerate(pages, 1):
        fig, ax = plt.subplots(len(idx), 1, figsize=(10, 1.9 * len(idx)), sharex=True)
        for a, i in zip(ax, idx):
            r = R[i]; uv = r["drives"][0]; fit = uv in ROWS7; y = r["P"] - r["N"] - r["floor"]; oj, ov = E["jacobi_fit"]["rows"][i], E["stochastic_v5"]["rows"][i]
            mJ = DF.mu_of(pJ, r, np.array(oj["S"]), x) - r["N"] - r["floor"]; mS = DF.mu_of(pV, r, np.array(St[uv]["S"]), x) - r["N"] - r["floor"]
            a.semilogy(x[w], np.maximum(y[w], 0.05), color="k", lw=0.6, label="data")
            a.semilogy(x[w], np.where(r["use"], mS, np.nan)[w], color="C3", lw=1.1, label="stochastic fit (v5)")
            a.semilogy(x[w], np.where(r["use"], mJ, np.nan)[w], color="C0", lw=1.1, label="orbit ensemble (Jacobi) fit")
            for lo, hi in IV + [(-0.7, 0.7)]:
                if hi > -15 and lo < 30:
                    a.axvspan(lo, hi, color="0.9", lw=0, zorder=0)
            a.set(xlim=(-15, 30), ylim=(0.3, 2 * max(y[w & ~tw].max(), 3)))
            a.text(0.01, 0.82, "%s%s    misfit: stochastic %.1f, Jacobi %.1f per bin" % (r["label"], " (fitted)" if fit else "", ov["misfit"], oj["misfit"]),
                   transform=a.transAxes, fontsize=9, fontweight="bold" if fit else "normal")
        ax[0].legend(loc="upper right", fontsize=8); ax[-1].set_xlabel("offset from drive frequency (kHz)"); fig.supylabel("signal (fW/Hz)")
        ax[0].set_title("#1, %s: stochastic (v5) and orbit-ensemble (Jacobi) fits to the 7 bold slices, flat background (grey: masked)   [%d/%d]"
                        % (TL, k, len(pages)), fontsize=10)
        fig.tight_layout(); fig.savefig(os.path.join(JOUT, "jacobi_slices_p%d.png" % k), dpi=110); plt.close(fig)
    sel = [i for i, r in enumerate(R) if r["drives"][0] in ROWS7]                      # model only, each fit's own parameters and gain
    fig, ax = plt.subplots(len(sel), 2, figsize=(14, 1.9 * len(sel)), sharex=True)
    for col, f in enumerate(("v5", "v6")):
        AT = E["stochastic_" + f]["params"]["A_T"]
        for a, i in zip(ax[:, col], sel):
            r = R[i]; m = {k: AT * 1e3 * np.array(E[k]["rows"][i]["S"]) for k in ("stochastic_" + f, "jacobi_%s_B" % f, "jacobi_%s_V" % f)}
            for (k, v), cl, lb in zip(m.items(), ("C3", "C0", "C2"), ("stochastic simulation", "orbit ensemble, B weights (local T0)", "orbit ensemble, V weights (flux balance)")):
                a.semilogy(x[w], v[w], color=cl, lw=1.0, label=lb)
            a.axvspan(-0.7, 0.7, color="0.9", lw=0, zorder=0); a.set(xlim=(-15, 30), ylim=(0.05, 3 * max(v[w & ~tw].max() for v in m.values())))
            a.text(0.01, 0.84, "%s   misfit with the data: stoch. %.1f, B %.1f, V %.1f" % (r["label"], *[E[k]["rows"][i]["misfit"] for k in m]), transform=a.transAxes, fontsize=8.5)
        ax[0, col].set_title("%s: %s background, its own parameters (measured damping gamma = %.3f kHz) and gain" % (
            f, "flat" if f == "v5" else "smooth", E["stochastic_" + f]["params"]["gamma"]), fontsize=9.5)
    ax[0, 0].legend(loc="upper right", fontsize=7.5); ax[-1, 0].set_xlabel("offset from drive frequency (kHz)"); ax[-1, 1].set_xlabel("offset from drive frequency (kHz)")
    fig.supylabel("model mode signal (fW/Hz)"); fig.suptitle("#1, %s: mode spectra only (no background); grey: tone window" % TL, fontsize=10)
    fig.tight_layout(); fig.savefig(os.path.join(JOUT, "jacobi_vs_stochastic.png"), dpi=110); plt.close(fig)
    C = json.load(open(os.path.join(JOUT, "jacobi_check.json"))); sel = [("beta = 2/27 (PRL Fig. 1)", -1.68), ("v5, 5.907 mV (dt = 0.299)", 0.027)]
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.4), sharey=True)
    for a, (c, h) in zip(ax, sel):
        o = [q for q in C if q["case"] == c and abs(q["h"] - h) < 2e-3]; m = np.array([q["m"] for q in o])
        a.semilogy(m, [q["num"] for q in o], "ko", ms=7, label="integrated orbit (FFT)")
        a.semilogy(m, [abs(q["corrected"]) for q in o], "o", mfc="none", mec="C0", ms=11, mew=1.5, label="Eq. (21) corrected")
        a.semilogy(m, [abs(q["printed"]) for q in o], "x", color="C3", ms=9, mew=1.5, label="Eq. (21) as printed")
        a.semilogy(m, [abs(q["user_paper_pole"]) for q in o], "+", color="C1", ms=10, mew=1.5, label="corrected denominator, paper's pole")
        a.set(xlabel="Fourier index m", title="%s, h_RWA = %.2f" % (c.split(" (")[0], h), ylim=(1e-12, 1e7)); a.grid(alpha=0.3)
    ax[0].set_ylabel("|z_m| (Q0 units)"); ax[0].legend(fontsize=7.5, loc="lower left"); fig.tight_layout(); fig.savefig(os.path.join(JOUT, "jacobi_check.png"), dpi=130); plt.close(fig)


def validate():
    """handoff agent_jacobi_sidebands Sec. 6: both saved fits, V = 0.552, 2.374, 5.907 mV, y_h = (h - h0)/T0 = 0.4, 2 (and 1e-6: small-oscillation
    limit nu0, T0 = nu0 cosh(2 phi*)/2). Jacobi orbit (cn form, FFT of N = 512 and 1024 samples; corrected Eq. 21) against an independent integration
    of Eq. (3) from the same turning point (period from successive upward crossings, closure, energy drift); Parseval incl. m = 0 -> jacobi_validate.csv"""
    from scipy.integrate import solve_ivp
    rows = []
    for fn in ("fit_TDflat7.json", "fit_TD_bg7.json"):
        pv = json.load(open(os.path.join(OUT, fn)))["params"]
        for V in (0.552, 2.374, 5.907):
            e = pv["c"] * V; Lz, W = (e / pv["k1"]) ** (1 / 3), pv["k1"] ** (1 / 3) * e ** (2 / 3); d = pv["delta"] / W; r3 = np.roots([1, 0, -d, -1])
            Q = r3[abs(r3.imag) < 1e-9].real.max(); H0 = Q ** 4 / 4 - d * Q * Q / 2 - Q; T0 = (2 * Q * Q - d) / 2 * W / (e * Lz)
            x0 = Lz * Q; ac, bc = pv["k1"] * x0 ** 2 - pv["delta"], 3 * pv["k1"] * x0 ** 2 - pv["delta"]; nu0, ph = math.sqrt(ac * bc), 0.25 * math.log(bc / ac)
            for y in (1e-6, 0.4, 2.0):
                H = np.array([H0 + y * T0]); a1, a2, b1, b2, m, K, Kp, u = orb(d, H); Ts = 8 * K[0] / math.sqrt(b1[0] * b2[0]) / W
                z1, z2 = (np.fft.fft(samp(d, H, a1, a2, b1, b2, m, K, N)[0]) / N for N in (512, 1024))
                rhs = lambda t, v: [v[1] * (v[0] ** 2 + v[1] ** 2 - d), 1 - v[0] * (v[0] ** 2 + v[1] ** 2 - d)]
                ev = lambda t, v: v[1]; ev.direction = 1; tm, te = 10.0, []
                while not te:
                    s = solve_ivp(rhs, (0, tm), [(a2[0] ** 2 - d * d - 4 * H[0]) / 4, 0.0], method="DOP853", rtol=1e-12, atol=1e-13, events=ev, dense_output=True)
                    te = [t for t in s.t_events[0] if t > 1e-6]; tm *= 2
                g = s.sol(np.arange(1024) * te[0] / 1024); zo = np.fft.fft(g[0] + 1j * g[1]) / 1024; ge = s.sol(te[0])
                Hn = (g[0] ** 2 + g[1] ** 2 - d) ** 2 / 4 - d * d / 4 - g[0]
                P = lambda z, mm: abs(z[mm]) ** 2 * Lz * Lz                                         # |z_m|^2 in b units
                o = dict(fit=fn, V=V, y_h=y, nu_jacobi=2 * math.pi / Ts, nu_ode=2 * math.pi * W / te[0], nu0_formula=nu0, T0=T0 * e * Lz,
                         T0_from_nu0=0.5 * nu0 * math.cosh(2 * ph), closure=float(np.hypot(ge[0] - g[0][0], ge[1] - g[1][0])), energy_drift=float(abs(Hn - H[0]).max()),
                         parseval_resid=float(abs(np.sum(abs(z1) ** 2) - np.mean(abs(np.fft.ifft(z1 * 512)) ** 2))), unrep_8=float(1 - (abs(z1[:9]) ** 2).sum() / (abs(z1) ** 2).sum()
                                                                                                                       - (abs(z1[-8:]) ** 2).sum() / (abs(z1) ** 2).sum()), z0=float(z1[0].real * Lz))
                for mm in (-2, -1, 1, 2):
                    o["P%+d" % mm] = P(z1, mm); o["dev_ode%+d" % mm] = float(abs(P(z1, mm) - P(zo, mm)) / max(P(zo, mm), 1e-12 * P(zo, -1)))
                    o["dev_2N%+d" % mm] = float(abs(P(z1, mm) - P(z2, mm)) / max(P(z2, mm), 1e-12 * P(z2, -1)))
                    o["dev_eq21%+d" % mm] = float(abs(zc(mm, b1, b2, K, Kp, u)[0] ** 2 * Lz * Lz - P(z1, mm)) / max(P(z1, mm), 1e-12 * P(z1, -1)))
                o["ratio_m2_m1"] = o["P-2"] / o["P-1"]; rows.append(o)
    import csv
    with open(os.path.join(JOUT, "jacobi_validate.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print("%-17s %6s %6s %9s %9s %8s %9s %9s %9s %9s %8s %8s %8s %8s" % ("fit", "V", "y_h", "nu_J kHz", "nu_ode", "nu0", "|z-2/z-1|2", "P-1", "P+1", "P-2",
          "dODE", "d2N", "dEq21", "closure"))
    for o in rows:
        print("%-17s %6.3f %6.1g %9.4f %9.4f %8.4f %9.5f %9.3e %9.3e %9.3e %8.1e %8.1e %8.1e %8.1e" % (o["fit"], o["V"], o["y_h"], o["nu_jacobi"], o["nu_ode"],
              o["nu0_formula"], o["ratio_m2_m1"], o["P-1"], o["P+1"], o["P-2"], max(o["dev_ode%+d" % k] for k in (-2, -1, 1, 2)),
              max(o["dev_2N%+d" % k] for k in (-2, -1, 1, 2)), max(o["dev_eq21%+d" % k] for k in (-2, -1, 1, 2)), o["closure"]))
    print("max energy drift %.1e, max Parseval residual %.1e, max unrepresented (|m|>8) %.1e, max |T0 - nu0 cosh(2phi)/2|/T0 %.1e" % (
        max(o["energy_drift"] for o in rows), max(o["parseval_resid"] for o in rows), max(o["unrep_8"] for o in rows),
        max(abs(o["T0"] - o["T0_from_nu0"]) / o["T0"] for o in rows)))
    r = next(o for o in rows if o["fit"] == "fit_TDflat7.json" and o["V"] == 5.907 and o["y_h"] == 0.4)
    print("reference (handoff): v5, 5.907 mV, y_h = 0.4: nu_h = 11.3094 kHz, |z-2/z-1|^2 = 0.05744 -> here %.4f kHz, %.5f" % (r["nu_jacobi"], r["ratio_m2_m1"]))


if __name__ == "__main__":
    dict(check=check, validate=validate, fit=fit, eval=evaluate, plot=plot)[MODE]()
