"""Fittable version of thermal_duffing.py (same model, sign conventions and integrator; K2 = 0 unless flag k2), fitted to dataset #1.
Changes against thermal_duffing.py:
 1. ntraj trajectories integrated together (NumPy vectors) with the same symmetric splitting (half drive kick, half Kerr rotation,
    exact Ornstein-Uhlenbeck damping/noise, half Kerr rotation, half drive kick); Welch per trajectory (periodic Hann, 50 % overlap,
    time mean of each trajectory subtracted, as thermal_duffing._welch), averaged over trajectories and windows.
 2. data units: Omega* = 2 pi x 1 kHz and n* = n_thermal (theta = 1), so k1, drive, gamma, detuning are in kHz, the offset u is f - f_F
    in kHz and 1 tau = 0.159 ms (dt = 0.01 -> 1.6 us); drive = c V with V in mV.
 3. spectrum = two-sided PSD per Hz of conj(b - <b>) (integral = <|b - <b>|^2>; = 2 P(u)/1000 of thermal_duffing.py), integrated
    onto the 70.4-Hz data bins.
 4. high branch only: if the response is bistable, trajectories that come closer to the low fixed point than the saddle is are dropped
    (kept fraction reported); flag both: keep all trajectories (start on the high branch, free to switch).
 5. fixed seeds (common random numbers), one integrator for search and final evaluation, gain A_T profiled (no new simulation);
    Nelder-Mead over delta, k1, gamma, c (+ k2 with flag k2).
 6. flag k2 (model D2): frequency shift k1 n + k2 n^2 (n = |b|^2, handoff Eq. 4) in the fixed points (quintic) and in the Kerr rotation;
    k2 in kHz per n_thermal^2, either sign.
 7. flag noise: noise level of each drive theta = (V/v0)^pn (theta = 1 at v0 = 2.374 mV; a common factor is equivalent to rescaling
    k1, c and A_T), pn free; K, drive force, damping and gain unchanged.
 8. drive modulated at fm = 50 Hz (the mains lines at f_F +- k 50 Hz around the tone taken as extra drive tones):
    drive x (1 + am sin th) exp(i pm sin th), th = 2 pi fm t + a random phase per trajectory; p_am=, p_pm= (default 0), am free with flag am.
Data, masks, sideband windows, Whittle deviance and tone-window constraint are those of d2fit.py (Stefan/squeezing/finite_exc);
fit_NAME.json goes to finite_exc/out_v1 in d2fit's format, so 'python d2plot.py NAME' draws it.
usage: python thermal_duffing_fit.py NAME [rows=2374,4102,5907] [win=sb] [bg=5|flat] [k2] [noise] [am] [v0=2.374] [fm=50]
       [p_delta= p_k1= p_k2= p_pn= p_gamma= p_c= p_am= p_pm=]
       [start=fit_X.json]
       [ntraj=1000] [chunks=4] [dt=0.01] [maxiter=200] [step=1 (scales the start simplex)] [notone] [eval]
       python thermal_duffing_fit.py check   (comparison with thermal_duffing.py and d2model.py, see check())"""
import os, sys, json, math, time, numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); FE = os.path.normpath(os.path.join(HERE, "..", "Stefan", "squeezing", "finite_exc"))
sys.path[:0] = [HERE, FE]
_argv, sys.argv = sys.argv, sys.argv[:1]
import d2fit as DF, d2model as DM                                    # data, masks, windows, likelihood; to_bins
sys.argv = _argv
ARGS = sys.argv[1:]; NAME = ARGS[0] if ARGS else "TD"; OPT = dict(a.split("=", 1) for a in ARGS[1:] if "=" in a); FLAGS = [a for a in ARGS[1:] if "=" not in a]
ROWS = [int(v) for v in OPT.get("rows", "2374,4102,5907").split(",")]; SBW = OPT.get("win") == "sb"; NOTONE = "notone" in FLAGS
NTRAJ, CH, DT, MAXIT = int(OPT.get("ntraj", 1000)), int(OPT.get("chunks", 4)), float(OPT.get("dt", 0.01)), int(OPT.get("maxiter", 200))
OM = 2 * np.pi * 1e3                                                 # Omega* in rad/s
K2F, NOISE, V0, HIGH = "k2" in FLAGS, "noise" in FLAGS, float(OPT.get("v0", 2.374)), "both" not in FLAGS
FREE = ["delta", "k1"] + (["k2"] if K2F else []) + ["gamma", "c"] + (["pn"] if NOISE else []) + (["am"] if "am" in FLAGS else []); POS = {"k1", "gamma", "c"}
MODP = dict(am=float(OPT.get("p_am", 0)), pm=float(OPT.get("p_pm", 0)), fm=float(OPT.get("fm", 50)))   # drive modulation (point 8)
tau = lambda p, V: (V / V0) ** p.get("pn", 0.0)                       # noise level of a drive row (flag noise)


def simulate(k1, drive, gamma, detuning, theta=1.0, dt=0.01, sample_dt=0.05, nperseg=4096, nseg=3, ntraj=500, burn=None, seed=0, high=True, k2=0.0, keep=False,
             am=0.0, pm=0.0, wm=0.05):
    """thermal_duffing.simulate_spectrum for ntraj trajectories at once (its units); returns the Welch PSD per Hz (two-sided, Omega* =
    2 pi kHz) of conj(b - time mean), the mean <b>, <|b|^2> and the number of kept trajectories"""
    s = np.roots([k2 * k2, 2 * k1 * k2, k1 * k1 - 2 * k2 * detuning, -2 * k1 * detuning, gamma ** 2 + detuning ** 2, -drive ** 2]) if drive else np.zeros(1)
    s = np.sort(s[(abs(s.imag) < 1e-9) & (s.real >= 0)].real)        # fixed-point occupations: low (, saddle, high)
    if k2 < 0 and (s < -k1 / (2 * k2)).any():                       # k2 < 0: only those below the maximum of the shift k1 n + k2 n^2
        s = s[s < -k1 / (2 * k2)]
    fp = lambda n: 1j * drive / (gamma + 1j * (k1 * n + k2 * n * n - detuning))
    bl, rs = (fp(s[0]), abs(fp(s[1]) - fp(s[0]))) if high and len(s) >= 3 else (None, 0.0)
    rho, sig, hd, hj = math.exp(-gamma * dt), math.sqrt(theta * -math.expm1(-2 * gamma * dt) / 2), 0.5j * drive * dt, 0.5j * dt
    st = round(sample_dt / dt); nb = math.ceil((20 / gamma if burn is None else burn) / dt); nrec = (nseg + 1) * nperseg // 2; tot = nb + nrec * st
    rng = np.random.default_rng(seed); z = np.full(ntraj, complex(fp(s[-1]))); Z = np.empty((nrec, ntraj), np.complex64); bad = np.zeros(ntraj, bool)
    mod = bool(am or pm); h = hd
    if mod:                                                          # u = exp(i th), th = wm t + random phase per trajectory
        u, rot = np.exp(2j * np.pi * rng.random(ntraj)), complex(np.exp(1j * wm * dt))
    for i0 in range(0, tot, 2048):
        E = rng.standard_normal((min(2048, tot - i0), ntraj, 2)).view(complex)[..., 0] * sig
        for k, e in enumerate(E):
            if mod:
                h = hd * (1 + am * u.imag) * (np.exp(1j * pm * u.imag) if pm else 1); u *= rot
            z += h; q = z.real ** 2 + z.imag ** 2; z *= np.exp(hj * (detuning - q * (k1 + k2 * q)))
            z = rho * z + e
            q = z.real ** 2 + z.imag ** 2; z *= np.exp(hj * (detuning - q * (k1 + k2 * q))); z += h
            j = i0 + k - nb
            if j >= 0 and j % st == 0:
                Z[j // st] = np.conj(z)
                if bl is not None:
                    bad |= abs(z - bl) < rs
    Z = Z[:, ~bad]; m = Z.mean(0); out = dict(mean=complex(np.conj(m.mean())) if Z.size else 0j, n2=float(np.mean(abs(Z) ** 2)) if Z.size else 0.0, kept=int(Z.shape[1]))
    if keep:                                                         # keep: also the stored samples conj(b(s)) before mean removal
        out["Z"] = Z.copy()
    Z -= m; w = 0.5 * (1 - np.cos(2 * np.pi * np.arange(nperseg) / nperseg)); P = np.zeros(nperseg)
    for a in range(0, nrec - nperseg + 1, nperseg // 2):
        P += (abs(np.fft.fft(Z[a:a + nperseg] * w[:, None], axis=0)) ** 2).sum(1)
    T = sample_dt / OM; f = np.fft.fftfreq(nperseg, T); o = np.argsort(f)
    return dict(out, f=f[o], S=(P * T / (w ** 2).sum() / max(Z.shape[1] * nseg, 1))[o])


def task(a):
    """one chunk of one row: binned spectrum, mean, <|b|^2>, kept; meth 'td' (this integrator) or 'dm_pc' / 'dm_nopc' (d2model.simulate)"""
    p, V, seed, ntraj, dt, x, bw, meth, th = a
    if meth == "td":
        s = simulate(p["k1"], p["c"] * V, p["gamma"], p["delta"], theta=th, dt=dt, ntraj=ntraj, seed=seed, k2=p.get("k2", 0.0), high=HIGH,
                     am=p.get("am", 0.0), pm=p.get("pm", 0.0), wm=p.get("fm", 50.0) / 1e3)
    else:
        s = DM.simulate(p["delta"], p["k1"], p.get("k2", 0.0), p["gamma"], p["c"] * V, ntraj=ntraj, seed=seed, T_rec=0.0284, burn=0.008, pc=meth == "dm_pc"); s["kept"] = ntraj
    return DM.to_bins(s, x, bw), s["mean"], s["n2"], s["kept"]


def model(p, pool, ctx, ntraj=NTRAJ, ch=CH, seed0=11, dt=DT, meth="td", th=None):
    """per row (S on the data bins, |<b>|^2, <|b|^2>), chunks weighted by their kept trajectories; and the kept fractions.
    Noise level per row tau(p, V), or th for all rows if given"""
    x, bw, R = ctx[0], ctx[1], ctx[4]
    out = pool.map(task, [(p, r["V"], seed0 + 1000 * i + k, ntraj // ch, dt, x, bw, meth, tau(p, r["V"]) if th is None else th)
                          for i, r in enumerate(R) for k in range(ch)]); sims, kept = [], []
    for i in range(len(R)):
        o = out[i * ch:(i + 1) * ch]; n = np.array([q[3] for q in o], float); n = n / max(n.sum(), 1)
        sims.append((sum(q[0] * k for q, k in zip(o, n)), abs(sum(q[1] * k for q, k in zip(o, n))) ** 2, float(sum(q[2] * k for q, k in zip(o, n)))))
        kept.append(float(sum(q[3] for q in o)) / ntraj)
    return sims, kept


def total(p, ctx, sims):
    L, parts = DF.nll(p, ctx, sims)
    return L - (sum(q["tone"] for q in parts) if NOTONE else 0.0), parts


def profile(p, ctx, sims):
    """gain A_T at fixed simulation (bounded scalar search in log A_T); returns A_T, L, parts"""
    from scipy.optimize import minimize_scalar
    r = minimize_scalar(lambda la: total(dict(p, A_T=math.exp(la)), ctx, sims)[0], bounds=(0.0, 8.0), method="bounded", options=dict(xatol=1e-5))
    L, parts = total(dict(p, A_T=math.exp(r.x)), ctx, sims)
    return math.exp(r.x), L, parts


def prepare():
    DF.UND, DF.LOW, DF.RES, DF.SB, DF.BGN = [], [], ROWS, SBW, (lambda b: b if b == "flat" else int(b))(OPT.get("bg", "0"))                # d2fit's data preparation for these rows
    return DF.prepare()


def check():
    """(a) thermal_duffing.simulate_spectrum at its default (toy) parameters against simulate() (200 trajectories);
    (b) at the d2fit D fit fit_DhighSB.json (rows 2.374, 4.102, 5.907 mV, sideband windows): deviance against the data with the profiled
    gain for this integrator at dt = 0.01 and 0.005 and for d2model.simulate with and without its midpoint corrector, two seeds each
    -> thermal_duffing_fit_check.png / .json (in this folder)"""
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, thermal_duffing as TD
    t0 = time.time(); r = TD.simulate_spectrum(); t1 = time.time()
    q = simulate(0.85, 1.15, 0.08, -0.2, theta=0.15848931924611134, nperseg=8192, ntraj=200, seed=1); t2 = time.time()
    res = dict(toy=dict(td_var=2 * r.integrated_power, vec_var=float(np.sum(q["S"]) * (q["f"][1] - q["f"][0])), td_s=t1 - t0, vec_s=t2 - t1,
                        td_windows=r.segments, vec_windows=200 * 3))
    global ROWS, SBW
    ROWS, SBW = [2374, 4102, 5907], True; ctx = prepare(); x, R = ctx[0], ctx[4]
    p = json.load(open(os.path.join(DF.FD.OUT, "fit_DhighSB.json")))["params"]; runs = {}
    with Pool(12) as pool:
        for lab, meth, dt, seed in [("td dt=0.01", "td", 0.01, 11), ("td dt=0.01 seed2", "td", 0.01, 5011), ("td dt=0.005", "td", 0.005, 11),
                                    ("d2model pc", "dm_pc", 0, 11), ("d2model pc seed2", "dm_pc", 0, 5011), ("d2model no pc", "dm_nopc", 0, 11),
                                    ("d2model no pc seed2", "dm_nopc", 0, 5011)]:
            sims, kept = model(p, pool, ctx, ntraj=2000, ch=4, seed0=seed, dt=dt, meth=meth); A, L, parts = profile(p, ctx, sims)
            runs[lab] = dict(A_T=A, L=L, per_row=[q_["whittle"] for q_ in parts], tone=[(q_["tone_data"], q_["tone_model"]) for q_ in parts], S=[s[0] for s in sims])
            print("%-20s A_T %.2f  L %.0f  rows %s" % (lab, A, L, " ".join("%.0f" % q_["whittle"] for q_ in parts)), flush=True)
    fig, ax = plt.subplots(1, 3, figsize=(17, 4.6))
    a = ax[0]; a.semilogy(r.omega_offset, 2 * r.psd / 1e3, color="0.6", lw=0.6, label="thermal_duffing.py (1 trajectory, %d windows)" % r.segments)
    a.semilogy(q["f"] / 1e3, q["S"], color="C3", lw=0.9, label="vectorised (200 trajectories x 3 windows)")
    a.set(xlim=(-6, 6), xlabel="u (offset / Omega*)", ylabel="PSD (two-sided, per unit f; vectorised units)", title="(a) toy defaults: k1 0.85, drive 1.15, theta 0.158, gamma 0.08, detuning -0.2")
    a.legend(fontsize=7); a.title.set_fontsize(9)
    rr = R[-1]; y = rr["P"] - rr["N"] - rr["floor"]; u = (x > -14) & (x < 26)
    for k, (lab, c_) in enumerate([("td dt=0.01", "C3"), ("td dt=0.005", "k"), ("d2model pc", "C0"), ("d2model no pc", "C2")]):
        mu = DF.mu_of(dict(p, A_T=runs[lab]["A_T"]), rr, runs[lab]["S"][-1], x) - rr["N"] - rr["floor"]
        for a_ in ax[1:]:
            a_.plot(x[u], np.where(rr["use"], mu, np.nan)[u], color=c_, lw=1.0, ls="--" if lab == "td dt=0.005" else "-", label="%s (L %.0f)" % (lab, runs[lab]["L"]))
    for a_, xl in ((ax[1], (8.5, 14.5)), (ax[2], (-13.5, -9))):
        a_.plot(x[u], y[u], ".", color="0.4", ms=2, label="data, 5.907 mV"); a_.set(xlim=xl, xlabel="x = f - f_F (kHz)", ylabel="fW/Hz (minus N, floor)")
    for a_, xl in ((ax[1], (8.5, 14.5)), (ax[2], (-13.5, -9))):
        a_.set_ylim(0, 1.4 * np.nanmax(y[(x > xl[0]) & (x < xl[1])]))
    ax[1].legend(fontsize=7)
    ax[1].set_title("(b) fit_DhighSB parameters, 5.907 mV, strong sideband (fitted windows; fridge 33.6-34.1 mK)", fontsize=9); ax[2].set_title("weak sideband", fontsize=9)
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "thermal_duffing_fit_check.png"), dpi=110)
    json.dump(dict(res, fit=dict((k, dict(A_T=v["A_T"], L=v["L"], per_row=v["per_row"], tone=v["tone"])) for k, v in runs.items())),
              open(os.path.join(HERE, "thermal_duffing_fit_check.json"), "w"), indent=1, default=float)
    print(res["toy"])


def start():
    s0 = dict(delta=-0.075, k1=1.56, gamma=0.24, c=2.28, k2=0.0, pn=0.0, am=0.0)  # d2fit D fit (fit_DhighSB)
    if "start" in OPT:
        s0.update(json.load(open(os.path.join(DF.FD.OUT, OPT["start"])))["params"])
    s0.update({k[2:]: float(v) for k, v in OPT.items() if k.startswith("p_")})
    return np.array([math.log(s0[k]) if k in POS else s0[k] for k in FREE])


unpack = lambda z: dict(MODP, **{k: (math.exp(v) if k in POS else float(v)) for k, v in zip(FREE, z)})

if __name__ == "__main__":
    if NAME == "check":
        check(); sys.exit()
    from scipy.optimize import minimize
    ctx = prepare(); R = ctx[4]; hist = []; t0 = time.time()
    print("rows", [r["label"] for r in R], "| windows" if SBW else "| full window", "| tone constraint off" if NOTONE else "", flush=True)
    with Pool(min(len(R) * CH, 12)) as pool:
        def f(z):
            p = unpack(z); sims, kept = model(p, pool, ctx); A, L, _ = profile(p, ctx, sims); hist.append(dict(p, A_T=A, L=L, kept=min(kept)))
            if len(hist) % 10 == 1:
                print("%4d %5.0f s  L %.1f  A_T %.2f  " % (len(hist), time.time() - t0, L, A) + " ".join("%s %.4g" % kv for kv in p.items()) + ("  kept %.2f" % min(kept) if min(kept) < 1 else ""), flush=True)
            return L
        z0 = start()
        if "eval" in FLAGS:
            zb, Ls = z0, float("nan")
        else:
            st = np.array([0.1 if k == "k2" else 0.6 if k == "pn" else 0.03 if k == "am" else 0.3 for k in FREE]) * float(OPT.get("step", 1)); nf = len(FREE)   # delta 0.3 kHz, k2 0.1 kHz, pn 0.6, am 0.03, others x1.35
            res = minimize(f, z0, method="Nelder-Mead", options=dict(maxiter=MAXIT, xatol=1e-3, fatol=0.5, adaptive=True,
                                                                     initial_simplex=np.vstack([z0] + [z0 + np.eye(nf)[j] * st[j] for j in range(nf)])))
            zb, Ls = res.x, res.fun
        pb = unpack(zb); sims, kept = model(pb, pool, ctx, ntraj=4 * NTRAJ, ch=4 * CH, seed0=7011); A, L, parts = profile(pb, ctx, sims)   # final: 4x, new seeds
    pb["A_T"] = A; pb.setdefault("k2", 0.0); nb = sum(q["nbins"] for q in parts)
    print("search L %.1f; final (4x trajectories, new seeds): L %.1f over %d pair-bins (%.2f per bin; 0.5 = noise only), %d evaluations, %.0f s" % (
        Ls, L, nb, L / nb, len(hist), time.time() - t0) + "\n  " + " ".join("%s %.4g" % kv for kv in pb.items()))
    for q, k, r in zip(parts, kept, R):
        print("  %-10s deviance %.1f / %d (%.2f)  tone window data %.2f model %.2f k fW  <|b|^2> %.3f |<b>|^2 %.3f kept %.2f  noise %.3f" % (
            q["label"], q["whittle"], q["nbins"], q["whittle"] / q["nbins"], q["tone_data"] / 1e3, q["tone_model"] / 1e3, q["n2"], q["coh"], k, tau(pb, r["V"])))
    opt = dict(OPT, rows=",".join(map(str, ROWS)), **({"win": "sb"} if SBW else {}))
    lab = ("D2, K2 free" if K2F else "D, K2 = 0") + (", noise level (V/%.3f mV)^pn" % V0 if NOISE else "") + (
        ", drive x (1 + am sin)(e^{i pm sin}) at %g Hz" % pb["fm"] if pb.get("am") or pb.get("pm") or "am" in FREE else "")
    json.dump(dict(name=NAME, label="thermal_duffing_fit (%s)" % lab, params=pb, names=FREE + ["A_T"], v0=V0,
                   k2_fixed=None if K2F else 0.0, flags=FLAGS, opt=opt, ntraj=NTRAJ, dt=DT,
                   L=L, L_search=Ls, parts=parts, kept=kept, window=[DF.XLO, DF.XHI], tone=DF.TONE, masks=ctx[5], rows=[dict(label=r["label"], V=r["V"], drives=r["drives"]) for r in R],
                   nfev=len(hist), history=hist, model=[dict(label=r["label"], S=s[0].tolist(), coh=s[1], n2=s[2]) for r, s in zip(R, sims)]),
              open(os.path.join(DF.FD.OUT, "fit_%s.json" % NAME), "w"), default=float)
