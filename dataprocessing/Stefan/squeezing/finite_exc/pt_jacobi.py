"""Handoff agent_jacobi_sidebands.pdf ('Test Jacobi orbits against the thermal Duffing fits'), #1 (v2, group A), the seven fitted drives, both saved
fits: v5 = fit_TDflat7 (one constant background per slice), v6 = fit_TD_bg7 (five broad Gaussians; same fit as v4). Orbits: jacobi_fit (Jacobi
solution, validated by jacobi_fit.py validate). Stochastic reference: thermal_duffing_fit.simulate, same integrator and settings as the fits, new seeds.
  sim   -> simulated populations p_sim(y_h), y_h = (h - h0)/T0, from b(s) before mean removal; stationarity (two halves), kept fraction, Welch area
  occ   -> occupation laws B (Dykman's local T0 through the well) and V (flux balance, T(h) = theta/2 (2 k1 <r^2>_A - delta)) against p_sim;
           areas U_l (l = +-1, +-2) for B, V and sim; validity checks
  win   -> fixed windows (stageA_1.json, as d2fit win=sb): data (paired whole-burst bootstrap), stochastic spectra, slow-energy predictions (Eq. 12)
  ratio -> area-ratio fits under B and V: delta/k1 and c/k1 free, k1, gamma, A_T at the parent fit
  plot  -> figures.            outputs: out_jacobi/pt_*"""
import os, sys, json, math, time, csv, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OUT, JOUT = os.path.join(HERE, "out_v1"), os.path.join(HERE, "out_jacobi")
MODE = sys.argv[1] if len(sys.argv) > 1 else ""
sys.argv = ["jacobi_fit.py", "fit"]                                  # imports thermal_duffing_fit with the seven rows
import jacobi_fit as J
T, DF, FD, ROWS7 = J.T, J.DF, J.FD, J.ROWS7
FITS = {"v5": ("fit_TDflat7.json", "all_TDflat7.json", "flat"), "v6": ("fit_TD_bg7.json", "all_TD_bg7.json", 5)}
YB, YMAX = np.arange(0, 80.0001, 0.05), 80.0                          # p_sim bins in y_h; common normalisation domain 0 < y_h < 80 (V: heavy tail)
par = lambda f: json.load(open(os.path.join(OUT, FITS[f][0])))


def scale(p, V):
    """supplement variables (handoff Eq. 4) and the minimum: L, Omega, d, H0, T0 (h_RWA units) and h0, T0 in simulator (b) units"""
    k1, dl, e = p["k1"], p["delta"], p["c"] * V; Lz, W = (e / k1) ** (1 / 3), k1 ** (1 / 3) * e ** (2 / 3); d = dl / W
    r = np.roots([1, 0, -d, -1]); q = np.sort(r[abs(r.imag) < 1e-9].real); Q = q[-1]; H0 = Q ** 4 / 4 - d * Q * Q / 2 - Q
    return dict(k1=k1, dl=dl, e=e, Lz=Lz, W=W, d=d, nroot=len(q), H0=H0, T0=(2 * Q * Q - d) / 2 * W / (e * Lz), x0=Lz * Q, h0=H0 * e * Lz,
                T0h=(2 * k1 * (Lz * Q) ** 2 - dl) / 2, ac=k1 * (Lz * Q) ** 2 - dl, bc=3 * k1 * (Lz * Q) ** 2 - dl)


def simtask(a):
    f, i, V, seed, nt = a; p = par(f)["params"]; s = scale(p, V)
    o = T.simulate(p["k1"], p["c"] * V, p["gamma"], p["delta"], theta=1.0, dt=0.01, ntraj=nt, seed=seed, keep=True)
    b = np.conj(o["Z"]).astype(complex); x, yv = b.real, b.imag; r2 = x * x + yv * yv; n = len(b) // 2
    y = (p["k1"] * r2 * r2 / 4 - p["delta"] * r2 / 2 - p["c"] * V * x - s["h0"]) / s["T0h"]
    return dict(f=f, i=i, seed=seed, H1=np.histogram(y[:n], YB)[0], H2=np.histogram(y[n:], YB)[0], over=int((y > YB[-1]).sum()), ymin=float(y.min()),
                kept=o["kept"], nt=nt, area=float(np.sum(o["S"]) * (o["f"][1] - o["f"][0])), var=float(np.mean(abs(b - b.mean(0)) ** 2)),
                n2=o["n2"], coh=abs(o["mean"]) ** 2, smp=b[:, :4].astype(np.complex64) if seed % 1000 == 0 else None)


def sim():
    from multiprocessing import Pool
    tasks = [(f, i, uv / 1e3, 60000 + 100000 * k + 1000 * i + c, 250) for k, f in enumerate(FITS) for i, uv in enumerate(ROWS7) for c in range(16)]
    t0 = time.time()
    with Pool(12) as pool:
        res = pool.map(simtask, tasks, chunksize=1)
    S, log = {}, []
    for f in FITS:
        for i, uv in enumerate(ROWS7):
            rr = [q for q in res if q["f"] == f and q["i"] == i]; H1, H2 = sum(q["H1"] for q in rr), sum(q["H2"] for q in rr)
            S["%s_%d_Hc" % (f, uv)] = np.array([q["H1"] + q["H2"] for q in rr], np.int64); S["%s_%d_smp" % (f, uv)] = next(q["smp"] for q in rr if q["smp"] is not None)
            p = par(f)["params"]; s = scale(p, uv / 1e3); N1, N2 = H1.sum(), H2.sum()
            log.append(dict(fit=f, V=uv / 1e3, kept=sum(q["kept"] for q in rr) / sum(q["nt"] for q in rr), monostable=s["nroot"] == 1,
                            welch_area_over_var=float(np.mean([q["area"] / q["var"] for q in rr])), halves_dist=float(0.5 * abs(H1 / N1 - H2 / N2).sum()),
                            mass_beyond_16=float((sum(q["H1"] + q["H2"] for q in rr)[YB[:-1] >= 16].sum() + sum(q["over"] for q in rr)) / (N1 + N2 + sum(q["over"] for q in rr))),
                            mass_beyond_80=float(sum(q["over"] for q in rr) / (N1 + N2 + sum(q["over"] for q in rr))),
                            ymin=min(q["ymin"] for q in rr), n2=float(np.mean([q["n2"] for q in rr])), coh=float(np.mean([q["coh"] for q in rr])),
                            seeds=[q["seed"] for q in rr]))
    np.savez(os.path.join(JOUT, "pt_sim.npz"), **S)
    json.dump(dict(settings=dict(integrator="thermal_duffing_fit.simulate (Strang splitting, exact OU), keep=True", dt=0.01, sample_dt=0.05, nperseg=4096,
                                 nseg=3, overlap=0.5, window="Hann", burn="20/gamma", ntraj_per_row=4000, chunks=16, high_branch_rule=True, theta=1.0, ybins=0.05),
                   rows=log, seconds=time.time() - t0), open(os.path.join(JOUT, "pt_sim.json"), "w"), indent=1)
    for o in log:
        print("%s %.3f mV kept %.3f monostable %s  Welch area/var %.4f  halves dist %.4f  mass > 16 T0 %.1e > 80 T0 %.1e  min y %.1e  <|b|^2> %.3f |<b>|^2 %.3f" % (
            o["fit"], o["V"], o["kept"], o["monostable"], o["welch_area_over_var"], o["halves_dist"], o["mass_beyond_16"], o["mass_beyond_80"], o["ymin"], o["n2"], o["coh"]))
    print("%.0f s" % (time.time() - t0))


def table(p, V, n=8000, H=YMAX, L=4, ns=256, nc=1000):
    """orbit table on a fine y_h grid (midpoints): T_h (s), nu (kHz), |z_m|^2 (b units), B and V densities per unit y_h; coarse orbit sums for
    A(h), <r^2>_A (handoff Eq. 9 by Green's theorem along the orbit), z0, <|b|^2>, |grad h|^2 and the damping drift"""
    s = scale(p, V); d, W, Lz, k1, dl, e = s["d"], s["W"], s["Lz"], s["k1"], s["dl"], s["e"]
    t = (np.arange(n) + 0.5) / n; y, dy = H * t * t, 2 * H * t / n; ht = s["H0"] + y * s["T0"]; a1, a2, b1, b2, m, K, Kp, u = J.orb(d, ht)   # quadratic grid
    Ts = 8 * K / np.sqrt(b1 * b2) / W; Z = {mm: J.zc(mm, b1, b2, K, Kp, u) ** 2 * Lz * Lz for mm in range(-L, L + 1) if mm}
    jc = np.arange(n // (2 * nc), n, n // nc); b = Lz * J.samp(d, ht[jc], a1[jc], a2[jc], b1[jc], b2[jc], m[jc], K[jc], ns)
    x, yv = b.real, b.imag; r2 = x * x + yv * yv; D = k1 * r2 - dl; g = e * x - D * r2; hx, hy = D * x - e, D * yv   # g = x dy/ds - y dx/ds
    c = dict(y=y[jc], A=0.5 * Ts[jc] * abs(g.mean(1)), r2A=0.5 * (r2 * g).mean(1) / g.mean(1), z0=x.mean(1), n2=r2.mean(1), grad2=(hx * hx + hy * hy).mean(1),
             drift=(x * hx + yv * hy).mean(1), Ts=Ts[jc])
    Tv = 0.5 * (2 * k1 * np.interp(y, c["y"], c["r2A"]) - dl)
    lnV = -(y[0] * s["T0h"] / Tv[0] + np.concatenate([[0], np.cumsum((s["T0h"] / Tv[:-1] + s["T0h"] / Tv[1:]) / 2 * np.diff(y))]))
    pB, pV = Ts * np.exp(-y), Ts * np.exp(lnV - lnV.max()); pB /= np.sum(pB * dy); pV /= np.sum(pV * dy)
    return dict(s=s, y=y, dy=dy, Ts=Ts, nu=2 * np.pi / Ts, Z=Z, Tv=Tv, pB=pB, pV=pV, c=c, z0=np.interp(y, c["y"], c["z0"]))


def psim(f, uv, tb):
    """p_sim per unit y_h on the fine grid of tb (piecewise constant over the 0.05 bins), normalised on 0 < y_h < 80; chunk densities for errors"""
    Hc = np.load(os.path.join(JOUT, "pt_sim.npz"))["%s_%d_Hc" % (f, uv)]; k = YB[1:] <= YMAX + 1e-9; w = YB[1] - YB[0]
    dc = Hc[:, k] / (Hc[:, k].sum(1, keepdims=True) * w); j = np.minimum((tb["y"] / w).astype(int), k.sum() - 1)
    return dc.mean(0)[j], dc[:, j], dc.mean(0), dc.std(0, ddof=1) / math.sqrt(len(dc)), dc


def quant(p, y, a, b):
    cp = np.cumsum(p) / p.sum(); return np.interp(a, cp, y), np.interp(b, cp, y)          # p: probability per grid point (density x dy)


def occ():
    rows, figd = [], {}
    for f in FITS:
        P = par(f)["params"]
        for uv in ROWS7:
            tb = table(P, uv / 1e3); s, y, dy, Ts, Tv = tb["s"], tb["y"], tb["dy"], tb["Ts"], tb["Tv"]; ps, pc, pbin, ebin, dcb = psim(f, uv, tb)
            jb = np.minimum((y / 0.05).astype(int), len(YB) - 2); nb_ = len(YB) - 1
            bm = lambda q: np.bincount(jb, q * dy, nb_) / np.bincount(jb, dy, nb_)          # average of a fine-grid density over the 0.05 bins
            D = lambda a, b: 0.5 * np.sum(abs(a - b) * dy)
            U = {j: {l: float(np.sum(q * tb["Z"][-l] * dy)) for l in (1, -1, 2, -2)} for j, q in (("B", tb["pB"]), ("V", tb["pV"]), ("sim", ps))}
            Uc = {l: [float(np.sum(q * tb["Z"][-l] * dy)) for q in pc] for l in (1, -1, 2)}          # per chunk: simulation error
            R = {j: U[j][2] / U[j][1] for j in U}; Rc = np.array(Uc[2]) / np.array(Uc[1]); W1 = {j: U[j][-1] / U[j][1] for j in U}
            y5, y95 = quant(tb["pV"] * dy, y, 0.05, 0.95); s5, s95 = quant(tb["pV"] * tb["Z"][-2] * dy, y, 0.05, 0.95); k90 = (y >= y5) & (y <= y95); ks = (y >= s5) & (y <= s95)
            cc = tb["c"]; kc = (cc["y"] >= y5) & (cc["y"] <= y95); Tvc = 0.5 * (2 * s["k1"] * cc["r2A"] - s["dl"])
            dAdh = np.gradient(cc["A"], cc["y"] * s["T0h"]) / cc["Ts"]
            o = dict(fit=f, V=uv / 1e3, delta=P["delta"], k1=P["k1"], gamma=P["gamma"], c=P["c"], x0=s["x0"], T0=s["T0h"], nu0=math.sqrt(s["ac"] * s["bc"]),
                     T_h0_over_T0=float(Tv[0] / s["T0h"]), dAdh_over_Th_max_dev=float(abs(dAdh[2:-2] - 1).max()),
                     D_VB=D(tb["pV"], tb["pB"]), D_simB=float(0.5 * np.sum(abs(pbin - bm(tb["pB"]))) * 0.05),
                     D_simV=float(0.5 * np.sum(abs(pbin - bm(tb["pV"]))) * 0.05), V_beyond16=float(np.sum((tb["pV"] * dy)[y > 16])),
                     sim_beyond16=float(np.sum(pbin[YB[:-1] >= 16]) * 0.05), V_at_80=float(tb["pV"][-1] / tb["pV"].max()),
                     D_sim_noise=float(0.5 * np.mean(abs(dcb - pbin).sum(1)) * 0.05 / math.sqrt(len(dcb))),   # one chunk vs mean, scaled to the mean
                     y90=(float(y5), float(y95)), TV_T0_90=(float((Tv[k90] / s["T0h"]).min()), float((Tv[k90] / s["T0h"]).max())),
                     ysat=(float(s5), float(s95)), TV_T0_sat=(float((Tv[ks] / s["T0h"]).min()), float((Tv[ks] / s["T0h"]).max())),
                     gammaTh_max=float(P["gamma"] * Ts[k90].max()), diff_per_cycle_max=float(np.max(np.sqrt(P["gamma"] * cc["grad2"][kc] * cc["Ts"][kc]) / Tvc[kc])),
                     damp_per_cycle_max=float(np.max(abs(P["gamma"] * cc["drift"][kc] * cc["Ts"][kc]) / Tvc[kc])),
                     **{"U%+d_%s" % (l, j): U[j][l] for j in U for l in (1, -1, 2, -2)}, **{"R_%s" % j: R[j] for j in R}, R_sim_err=float(Rc.std(ddof=1) / 4),
                     **{"weak_strong_%s" % j: W1[j] for j in W1}, dR_VB=R["V"] - R["B"], dR_rel=(R["V"] - R["B"]) / R["B"],
                     dR_simB=R["sim"] - R["B"], dR_simV=R["sim"] - R["V"])
            kk = np.unique(np.r_[np.arange(0, len(y), 10), len(y) - 1])
            rows.append(o); figd["%s_%d" % (f, uv)] = dict(y=y[kk].tolist(), Ts=Ts[kk].tolist(), pB=tb["pB"][kk].tolist(), pV=tb["pV"][kk].tolist(),
                                                          TvT0=(Tv[kk] / s["T0h"]).tolist(), sat=(tb["pV"] * tb["Z"][-2])[kk].tolist(),
                                                          satB=(tb["pB"] * tb["Z"][-2])[kk].tolist(), pbin=pbin.tolist(), ebin=ebin.tolist(),
                                                          Tsbin=np.interp((YB[:-1] + YB[1:])[: len(pbin)] / 2, y, Ts).tolist(), y90=o["y90"], ysat=o["ysat"])
            print("%s %.3f mV  V>16 %.3f sim>16 %.3f  D_VB %.3f  D_simB %.3f D_simV %.3f (noise %.3f)  T/T0 90%%: %.2f-%.2f sat: %.2f-%.2f  R B %.4f V %.4f sim %.4f+-%.4f  "
                  "weak/strong B %.3f V %.3f sim %.3f  gT %.2f diff %.2f damp %.2f  T(h0)/T0 %.4f dA/dh %.1e" % (
                      f, uv / 1e3, o["V_beyond16"], o["sim_beyond16"], o["D_VB"], o["D_simB"], o["D_simV"], o["D_sim_noise"], *o["TV_T0_90"], *o["TV_T0_sat"], R["B"], R["V"], R["sim"], o["R_sim_err"],
                      W1["B"], W1["V"], W1["sim"], o["gammaTh_max"], o["diff_per_cycle_max"], o["damp_per_cycle_max"], o["T_h0_over_T0"], o["dAdh_over_Th_max_dev"]), flush=True)
    with open(os.path.join(JOUT, "pt_occupation.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    json.dump(figd, open(os.path.join(JOUT, "pt_occupation_curves.json"), "w"))


WINS = ("+1", "-1", "+2")


def windows(x, use):
    """fixed before any model comparison: d2fit's sideband windows around the strong sideband w tracked in the data (stageA_1.json), masked bins out"""
    W = {round(o["drive_mV"], 3): o["main"]["x0"] for o in json.load(open(os.path.join(FD.OUT, "stageA_1.json")))["rows"] if o.get("main")}; out = {}
    for uv in ROWS7:
        w = W[round(uv / 1e3, 3)]; st = use & (x > w - 1.5) & (x < w + 2.5)
        out[uv] = dict(w=w, win={"+1": st, "-1": use & (x > -w - 1.5) & (x < -w + 1.5), "+2": use & (x > 2 * w - 1.5) & (x < 2 * w + 1.5) & ~st})
    return out


def slow(tb, p, x, bw, L=4):
    """Eq. (12) without central fluctuations: delta lines at l nu(h) with powers p(h)|z_{-l}|^2, put into the data bins once (boxcar), per Hz"""
    dx = x[1] - x[0]; S = np.zeros(len(x))
    for l in [k for k in range(-L, L + 1) if k]:
        i = np.round((l * tb["nu"] - x[0]) / dx).astype(int); ok = (i >= 0) & (i < len(x)); S += np.bincount(i[ok], (p * tb["Z"][-l] * tb["dy"])[ok], len(x))
    return S / bw


def win():
    ctx = T.prepare(); x, bw, use, R = ctx[0], ctx[1], ctx[2], ctx[4]; assert np.allclose(np.diff(x), x[1] - x[0]); WN = windows(x, use)
    FAR = (abs(x) > 90) & (abs(x) < 110); bgb = FD.load(FD.BG - 1)[1]; bgb = bgb[np.isfinite(bgb).all(1)]; rng = np.random.default_rng(2026); NB = 400
    L = {r["drive_uV"]: r for r in FD.ladder()}; rows, boot = [], {}
    for f, (fn, an, bgn) in FITS.items():
        F = json.load(open(os.path.join(OUT, fn))); P, AT = F["params"], F["params"]["A_T"]; DF.BGN = bgn
        Sall = {o["uV"]: np.array(o["S"]) for o in json.load(open(os.path.join(OUT, an)))["rows"]}
        for r, mo in zip(R, F["model"]):
            uv = r["drives"][0]; S = np.array(mo["S"]); assert mo["label"] == r["label"]; wn = WN[uv]["win"]
            Bk = DF.mu_of(P, r, S, x) - r["N"] - r["floor"] - AT * 1e3 * S; Wd = {k: float(np.sum((r["P"] - r["N"] - r["floor"] - Bk)[m]) * bw) for k, m in wn.items()}
            bu = FD.load(L[uv]["rid_b"])[1]; bu = bu[np.isfinite(bu).all(1)]; wb = []
            for _ in range(NB):                                                        # paired whole-burst resampling (signal and background bursts)
                Ps, Ns = bu[rng.integers(0, len(bu), len(bu))].mean(0), bgb[rng.integers(0, len(bgb), len(bgb))].mean(0); fl = float(np.median((Ps - Ns)[FAR]))
                rs = dict(r, P=Ps, N=Ns, floor=fl); Bs = DF.mu_of(P, rs, S, x) - Ns - fl - AT * 1e3 * S
                wb.append([np.sum((Ps - Ns - fl - Bs)[wn[k]]) * bw for k in WINS])
            wb = np.array(wb); boot["%s_%d" % (f, uv)] = wb
            tb = table(P, uv / 1e3); ps = psim(f, uv, tb)[0]
            mod = {"stoch": AT * 1e3 * S, "stoch_all": AT * 1e3 * Sall[uv], **{"slow_" + k: AT * 1e3 * slow(tb, q, x, bw) for k, q in (("B", tb["pB"]), ("V", tb["pV"]), ("sim", ps))}}
            for i, k in enumerate(WINS):
                o = dict(fit=f, V=uv / 1e3, window=k, w=WN[uv]["w"], nbins=int(wn[k].sum()), data=Wd[k], data_err=float(wb[:, i].std(ddof=1)),
                         **{m: float(np.sum(v[wn[k]]) * bw) for m, v in mod.items()})
                o.update(resolved=bool(o["nbins"] > 0 and o["data"] > 3 * o["data_err"]), mc_diff=o["stoch"] - o["stoch_all"]); rows.append(o)
            print(f, uv, " | ".join("%s data %.0f+-%.0f stoch %.0f (MC %+.0f) B %.0f V %.0f sim %.0f" % (o["window"], o["data"], o["data_err"], o["stoch"], o["mc_diff"],
                                                                                         o["slow_B"], o["slow_V"], o["slow_sim"]) for o in rows[-3:]), flush=True)
    with open(os.path.join(JOUT, "pt_windows.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    np.savez(os.path.join(JOUT, "pt_windows_boot.npz"), **boot)


def ratios_data(f):
    """resolved data ratios weak/strong and satellite/strong per drive with their bootstrap covariance"""
    W = [o for o in csv.DictReader(open(os.path.join(JOUT, "pt_windows.csv"))) if o["fit"] == f]; B = np.load(os.path.join(JOUT, "pt_windows_boot.npz")); out = []
    for uv in ROWS7:
        o = {q["window"]: q for q in W if abs(float(q["V"]) - uv / 1e3) < 1e-9}; b = B["%s_%d" % (f, uv)]; rb = np.c_[b[:, 1] / b[:, 0], b[:, 2] / b[:, 0]]
        r = np.array([float(o["-1"]["data"]) / float(o["+1"]["data"]), float(o["+2"]["data"]) / float(o["+1"]["data"])])
        ok = np.array([o["-1"]["resolved"] == "True", o["+2"]["resolved"] == "True"]) & (o["+1"]["resolved"] == "True")
        out.append(dict(uv=uv, r=r, C=np.cov(rb.T), ok=ok))
    return out


def ratio():
    """the window-ratio model is a staircase in (delta/k1, c/k1) (each orbit line sits in one bin): search on 16000 orbits from the first
    (4000-orbit) optimum, Jacobian on 32000 orbits with steps of 1% (a 0.1% step on 4000 orbits caught single line jumps, review 18 Dec)"""
    from scipy.optimize import minimize
    ctx = T.prepare(); x, bw, use = ctx[0], ctx[1], ctx[2]; WN = windows(x, use); res = {}
    old = json.load(open(os.path.join(JOUT, "pt_ratiofit.json"))) if os.path.exists(os.path.join(JOUT, "pt_ratiofit.json")) else {}
    for f in FITS:
        P0 = par(f)["params"]; D = ratios_data(f)
        def model(z, j, nn):
            q, out = dict(P0, delta=z[0] * P0["k1"], c=z[1] * P0["k1"]), []
            for d in D:
                tb = table(q, d["uv"] / 1e3, n=nn, nc=1000); S = slow(tb, tb["p" + j], x, bw); wv = {k: np.sum(S[m]) for k, m in WN[d["uv"]]["win"].items()}
                out.append(np.array([wv["-1"] / wv["+1"], wv["+2"] / wv["+1"]]))
            return out
        def resid(z, j, nn=16000):
            return np.concatenate([np.linalg.cholesky(np.linalg.inv(d["C"][np.ix_(d["ok"], d["ok"])])).T @ (m - d["r"])[d["ok"]] for m, d in zip(model(z, j, nn), D) if d["ok"].any()])
        z0 = np.array([P0["delta"] / P0["k1"], P0["c"] / P0["k1"]])
        for j in ("B", "V"):
            zs = np.array(old.get("%s_%s" % (f, j), {}).get("z", z0)); chi0 = float(np.sum(resid(z0, j) ** 2))
            r = minimize(lambda z: float(np.sum(resid(z, j) ** 2)), zs, method="Nelder-Mead",
                         options=dict(xatol=1e-5, fatol=1e-2, maxiter=150, initial_simplex=[zs, zs * [1.03, 1], zs * [1, 1.03]]))
            Jm = np.array([(resid(r.x + e, j, 32000) - resid(r.x - e, j, 32000)) / (2 * e.sum()) for e in np.diag(1e-2 * abs(r.x))]).T; Cv = np.linalg.inv(Jm.T @ Jm)
            res[(f, j)] = dict(z=r.x, chi2=float(np.sum(resid(r.x, j, 32000) ** 2)), chi2_search=float(r.fun), chi2_parent=chi0, n=len(resid(r.x, j)), C=Cv, Jm=Jm)
            print("%s %s: delta/k1 %.4f +- %.4f (parent %.4f), c/k1 %.4f +- %.4f (parent %.4f), chi2 %.1f/%d (at parent %.1f), corr %.2f" % (
                f, j, r.x[0], 1.96 * math.sqrt(Cv[0, 0]), z0[0], r.x[1], 1.96 * math.sqrt(Cv[1, 1]), z0[1], r.fun, res[(f, j)]["n"] - 2, chi0,
                Cv[0, 1] / math.sqrt(Cv[0, 0] * Cv[1, 1])), flush=True)
        GB, GV = (np.linalg.inv(res[(f, j)]["Jm"].T @ res[(f, j)]["Jm"]) @ res[(f, j)]["Jm"].T for j in ("B", "V"))   # whitened: paired difference
        Cd = (GV - GB) @ (GV - GB).T; dz = res[(f, "V")]["z"] - res[(f, "B")]["z"]
        res[(f, "V-B")] = dict(z=dz, C=Cd); print("%s V - B: delta/k1 %+.4f +- %.4f, c/k1 %+.4f +- %.4f (paired, 95%%)" % (f, dz[0], 1.96 * math.sqrt(Cd[0, 0]), dz[1], 1.96 * math.sqrt(Cd[1, 1])))
    json.dump({"%s_%s" % k: dict(z=v["z"].tolist(), C=v["C"].tolist(), **{q: v[q] for q in ("chi2", "chi2_search", "chi2_parent", "n") if q in v}) for k, v in res.items()},
              open(os.path.join(JOUT, "pt_ratiofit.json"), "w"), indent=1)


def repro():
    """handoff Sec. 1: drive-to-run map, background and reference runs; saved scores against an evaluation with independent seeds (all_*.json, 2000 trajectories)"""
    ctx = T.prepare(); L = {r["drive_uV"]: r for r in FD.ladder()}; out = dict(runs={})
    for uv in ROWS7:
        out["runs"][uv] = dict(rid_1D=L[uv]["rid"], rid_bursts=L[uv]["rid_b"], name=FD.q("SELECT e.name FROM runs r JOIN experiments e ON r.exp_id=e.exp_id WHERE r.run_id=?", L[uv]["rid"])[0][0])
    out["background"] = dict(run=FD.BG, name=FD.q("SELECT e.name FROM runs r JOIN experiments e ON r.exp_id=e.exp_id WHERE r.run_id=?", FD.BG)[0][0])
    out["reference"] = dict(run=FD.UND, name=FD.q("SELECT e.name FROM runs r JOIN experiments e ON r.exp_id=e.exp_id WHERE r.run_id=?", FD.UND)[0][0])
    for f, (fn, an, bgn) in FITS.items():
        F = json.load(open(os.path.join(OUT, fn))); DF.BGN = bgn; St = {o["uV"]: o for o in json.load(open(os.path.join(OUT, an)))["rows"]}
        L2, parts = DF.nll(F["params"], ctx, [(np.array(St[r["drives"][0]]["S"]), St[r["drives"][0]]["coh"], St[r["drives"][0]]["n2"]) for r in ctx[4]])
        L1, _ = DF.nll(F["params"], ctx, [(np.array(m["S"]), m["coh"], m["n2"]) for m in F["model"]])
        out[f] = dict(saved_L=F["L"], recomputed_from_saved_model=L1, independent_seeds_L=L2, search_L=F.get("L_search"),
                      per_row=[(q["label"], q["whittle"] / q["nbins"], p0["whittle"] / p0["nbins"]) for q, p0 in zip(parts, F["parts"])])
        print("%s: saved L %.1f, recomputed %.1f, independent seeds (2000 traj) %.1f (%+.1f%%); search (1000 traj) %.1f" % (
            f, F["L"], L1, L2, 100 * (L2 / F["L"] - 1), F.get("L_search", float("nan"))))
    print("runs:", {k: (v["rid_1D"], v["rid_bursts"]) for k, v in out["runs"].items()}, "| background", out["background"], "| reference", out["reference"])
    json.dump(out, open(os.path.join(JOUT, "pt_repro.json"), "w"), indent=1, default=str)


def plot():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import datetime
    DAY = datetime.datetime.fromtimestamp(FD.ladder()[0]["t_start"]).strftime("%Y-%m-%d")
    TL = next("fridge %.0f mK" % (1e3 * float(l.split()[2])) for l in open(os.path.join(FD.HERE, *[".."] * 4, "minmaxtemp_triton2_CD12_B5_F4.txt")) if l.split()[0] == DAY)
    C = json.load(open(os.path.join(JOUT, "pt_occupation_curves.json"))); O = list(csv.DictReader(open(os.path.join(JOUT, "pt_occupation.csv"))))
    fig, ax = plt.subplots(7, 2, figsize=(12, 15), sharex=True)               # occupation: ln[p/T_h] against y_h, handoff Eq. (2) / Sec. 7
    for col, f in enumerate(FITS):
        for a, uv in zip(ax[:, col], ROWS7):
            c = C["%s_%d" % (f, uv)]; o = next(q for q in O if q["fit"] == f and abs(float(q["V"]) - uv / 1e3) < 1e-9); y = np.array(c["y"])
            pb, eb = np.array(c["pbin"]), np.array(c["ebin"]); yb = (YB[:-1] + YB[1:]) / 2; Tb = np.interp(yb, y, c["Ts"])
            k = slice(0, None, 5); g = np.add.reduceat(pb, np.arange(0, len(pb), 5)) / 5; ge = np.sqrt(np.add.reduceat(eb ** 2, np.arange(0, len(eb), 5))) / 5
            yg, Tg = yb[2::5][: len(g)], Tb[2::5][: len(g)]; ok = g > 3 * ge
            a.errorbar(yg[ok], np.log(g[ok] / Tg[ok]), yerr=ge[ok] / g[ok], fmt="o", ms=2.5, color="k", lw=0.8, label="simulated populations")
            a.plot(y, np.log(np.array(c["pB"]) / np.array(c["Ts"])), color="C0", lw=1.2, label="B: Dykman's local $T_0$ through the well (slope -1)")
            a.plot(y, np.log(np.array(c["pV"]) / np.array(c["Ts"])), color="C2", lw=1.2, ls="--", label="V: flux balance, $T(h)$")
            a.axvspan(*c["y90"], color="0.92", lw=0, zorder=0); a.axvspan(*c["ysat"], color="C1", alpha=0.12, lw=0, zorder=0)
            a.set(xlim=(0, 24), ylim=(np.log(g[ok] / Tg[ok]).min() - 1, np.log(np.array(c["pB"]) / np.array(c["Ts"])).max() + 1))
            a.text(0.98, 0.9, "%.3f mV   $\\frac{1}{2}\\int|p_{sim}-p_B|$ = %.3f,  $|p_{sim}-p_V|$: %.3f   T/T$_0$: %.2f-%.2f" % (
                uv / 1e3, float(o["D_simB"]), float(o["D_simV"]), *eval(o["TV_T0_90"])), transform=a.transAxes, ha="right", va="top", fontsize=8)
        ax[0, col].set_title("%s (%s background)" % (f, "flat" if f == "v5" else "smooth"), fontsize=10); ax[-1, col].set_xlabel("$(h-h_0)/T_0$")
    ax[0, 0].legend(loc="lower left", fontsize=7.5); fig.supylabel("ln[ p(h) / T$_h$ ]  (grey: central 90% of $p_V$; orange: 90% of the satellite area)")
    fig.suptitle("#1, %s: orbit populations, simulated against the two occupation laws" % TL, fontsize=10); fig.tight_layout()
    fig.savefig(os.path.join(JOUT, "pt_occupation.png"), dpi=110); plt.close(fig)
    W = list(csv.DictReader(open(os.path.join(JOUT, "pt_windows.csv")))); V = np.array(ROWS7) / 1e3
    fig, ax = plt.subplots(3, 2, figsize=(12, 9), sharex=True)
    for col, f in enumerate(FITS):
        for a, k, lab in zip(ax[:, col], WINS, ("strong sideband window", "weak sideband window", "satellite window (+2)")):
            g = lambda m: np.array([float(q[m]) for q in W if q["fit"] == f and q["window"] == k]) / 1e3
            a.errorbar(V, g("data"), yerr=g("data_err"), fmt="ko", ms=4, label="data (burst bootstrap)")
            for m, cl, ls, lb in (("stoch", "C3", "-", "stochastic fit"), ("slow_B", "C0", "-", "orbits, B weights (Eq. 12)"), ("slow_V", "C2", "--", "orbits, V weights (Eq. 12)"),
                                  ("slow_sim", "0.5", ":", "orbits, simulated weights (Eq. 12)")):
                a.plot(V, g(m), color=cl, ls=ls, marker=".", lw=1.1, label=lb)
            a.set(xscale="log", title="%s, %s" % (f, lab)); a.grid(alpha=0.3)
        ax[-1, col].set_xlabel("drive (mV)")
    ax[0, 0].legend(fontsize=7.5); fig.supylabel("power in the window (pW)"); fig.suptitle("#1, %s: fixed windows, same masks and backgrounds" % TL, fontsize=10)
    fig.tight_layout(); fig.savefig(os.path.join(JOUT, "pt_windows.png"), dpi=110); plt.close(fig)
    fig, ax = plt.subplots(2, 2, figsize=(12, 6.5), sharex=True)
    for col, f in enumerate(FITS):
        o = [q for q in O if q["fit"] == f]
        for a, key, lab in zip(ax[:, col], ("R_%s", "weak_strong_%s"), ("satellite / strong area ratio $U_{+2}/U_{+1}$", "weak / strong area ratio $U_{-1}/U_{+1}$")):
            for j, cl, ls in (("B", "C0", "-"), ("V", "C2", "--"), ("sim", "k", ":")):
                a.plot(V, [float(q[key % j]) for q in o], color=cl, ls=ls, marker="o", ms=3, label={"B": "B weights", "V": "V weights", "sim": "simulated populations"}[j])
            a.set(xscale="log", title="%s: %s" % (f, lab)); a.grid(alpha=0.3)
        ax[-1, col].set_xlabel("drive (mV)")
    ax[0, 0].legend(fontsize=8); fig.suptitle("#1, %s: harmonic areas at the saved parameters (no fit)" % TL, fontsize=10); fig.tight_layout()
    fig.savefig(os.path.join(JOUT, "pt_areas.png"), dpi=110); plt.close(fig)


if __name__ == "__main__":
    dict(sim=sim, occ=occ, win=win, ratio=ratio, repro=repro, plot=plot)[MODE]()
