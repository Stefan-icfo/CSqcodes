"""#1 and the repeat ladders (v2, baseline): f0 wander within rows where the mode is not locked (drive <= 0.46 mV) against the driven rows.
Per group of G = 10 bursts (about 7 s) the line position s from a T(f - s) + b over a window -6...+12 kHz around the template peak
(least squares, shifts within +-6 kHz in 0.01 kHz, parabolic refinement; tone bins and fixed lines masked), T the smoothed mean signal (S - background run 1187 - far level) of
(own) the row itself, (abs) the undriven burst run 1184, masked bins interpolated before smoothing (no tone leaking into the template). Groups whose amplitude against the undriven template is below 0.3 (line lost: sensor off its working point, e.g. runs 1070-1076)
are left out. Noise: the same on groups of randomly shuffled bursts (3 shuffles); wander rms =
sqrt((rms_time^2 - rms_shuffled^2) / (1 - 1/G)) (shuffled groups keep 1/G of a slow wander's variance), also with robust spreads (1.4826 MAD). Driven witness: detuning per 10-burst block from (w_j, n_d) (sideband_dk/rep_blocks.npz, K of
rep_f0.json). HANDOFF_f0_wander.md, memo memos/misfit/f0_wander.
usage: python f0_wander.py [run|plot|conv|fast] -> out_v1/f0_wander/f0_wander.json, f0_wander_time.png, witness.json; conv: the saved model
spectrum of each #1 row <= 0.46 mV (all_TDflatd.json) averaged over the measured positions of that row -> conv.json"""
import os, sys, re, json, datetime, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "sideband_dk"))
import fe_data as FD
OD = os.path.join(FD.OUT, "f0_wander"); os.makedirs(OD, exist_ok=True); MODE = (sys.argv[1:] or ["run"])[0]
G, WLO, WHI, SMAX, DS = 10, -6.0, 12.0, 6.0, 0.01
FL = json.load(open(os.path.join(FD.INP, "fixed_lines_1.json"))); PAD = FL["pad_kHz"]
F0_1184 = -0.784                                       # kerr_fit f0 of the undriven line (137.976226 MHz) minus the #1 drive (137.977010 MHz), kHz


def positions(Y, df, T, use):
    """line shift per row of Y against template T (kHz) and amplitude a, least squares a T(f - s) + b over the bins 'use'"""
    sh = np.arange(-SMAX, SMAX + DS / 2, DS); x = df[use]; Tm = np.array([np.interp(x - s, df, T) for s in sh]); n = use.sum()
    St, Stt = Tm.sum(1), (Tm ** 2).sum(1); out = []
    for y in Y[:, use]:
        Sty, Sy = Tm @ y, y.sum(); a = (n * Sty - St * Sy) / (n * Stt - St ** 2); b = (Sy - a * St) / n; ss = (y ** 2).sum() - a * Sty - b * Sy
        k = int(np.argmin(np.where(a > 0, ss, np.inf))); s = sh[k]
        if 0 < k < len(sh) - 1:
            c = np.polyfit(sh[k - 1:k + 2], ss[k - 1:k + 2], 2); s = -c[1] / (2 * c[0]) if c[0] > 0 else s
        out.append((float(s), float(a[k])))
    return np.array(out)


def tmpl(m, mask):
    """template: mean signal with the masked bins interpolated, 5-bin mean"""
    return np.convolve(np.where(mask, np.interp(np.arange(len(m)), np.where(~mask)[0], m[~mask]), m), np.ones(5) / 5, "same")


def window(df, T, mask):
    p0 = df[np.argmax(np.where(~mask & (np.abs(df) < 5), np.convolve(T, np.ones(5) / 5, "same"), -np.inf))]
    return ~mask & (df > p0 + WLO) & (df < p0 + WHI), float(p0)


if MODE == "run":
    import burst_view as BV
    runs = BV.q("SELECT r.run_id, e.name, r.run_timestamp, r.completed_timestamp FROM runs r JOIN experiments e ON r.exp_id=e.exp_id "
                "WHERE r.run_id BETWEEN 950 AND 1184 AND r.parameters LIKE 'time_param%' ORDER BY r.run_id")
    st = {rid: t0 for rid, _, t0, _ in runs}; nxt = {a[0]: b[2] for a, b in zip(runs, runs[1:])}
    fs, M20 = BV._load(1020); fF = fs[np.argmax(np.nanmean(M20, 0))]; df = (fs - fF) / 1e3
    far = (np.abs(df) > 90) & (np.abs(df) < 110)
    mask = (np.abs(df) < 0.15) | np.any([(df > l["lo"] - PAD) & (df < l["hi"] + PAD) for l in FL["fixed"]], 0)
    sig = lambda rid: (lambda S: S - np.nanmedian(S[:, far], 1)[:, None])(BV._load(rid)[1] - BV.B)
    Sref = sig(1184); Tabs = tmpl(np.nanmean(Sref, 0), mask); uabs, pabs = window(df, Tabs, mask)
    res = dict(fF_MHz=fF / 1e6, G=G, window=[WLO, WHI], f0_1184=F0_1184, peak_1184=pabs, runs=[])
    rng = np.random.default_rng(1)
    for rid, name, t0, t1 in runs:
        m = re.search(r"drive(\d+)u(_rep\d)?", name); V = 0 if rid == 1184 else int(m.group(1)) if m else None
        if V is None or V > 460:
            continue
        lad = "undriven" if rid == 1184 else (m.group(2)[1:] if m.group(2) else "#1" if rid <= 1024 else "long")
        try:
            S = sig(rid)
        except IndexError:                                   # run without stored bursts (1030)
            print("%5d: no bursts stored, skipped" % rid); continue
        S = S[np.isfinite(S).all(1)]; n = len(S) // G * G; S = S[:n]
        dur = (t1 - t0) if t1 and 0 < t1 - t0 < 720 else nxt.get(rid, t0 + 0.77 * len(S)) - t0
        Y = S.reshape(-1, G, S.shape[1]).mean(1); T = tmpl(S.mean(0), mask); u, p0 = window(df, T, mask)
        ab = positions(Y, df, Tabs, uabs); ok = (ab[:, 1] > 0.3) & (np.abs(ab[:, 0]) < SMAX - 0.1) & (np.abs(positions(Y, df, T, u)[:, 0]) < SMAX - 0.1)
        if ok.sum() < 5:
            print("%5d %-8s %4d uV: no line in %d of %d groups, skipped" % (rid, lad, V, (~ok).sum(), len(ok))); continue
        keep = np.repeat(ok, G); S = S[keep]; n = len(S); Y = Y[ok]; T = tmpl(S.mean(0), mask); u, p0 = window(df, T, mask)
        own, ab = positions(Y, df, T, u), ab[ok]
        sh = [positions(S[rng.permutation(n)].reshape(-1, G, S.shape[1]).mean(1), df, T, u)[:, 0] for _ in range(3)]
        rt, rs = float(own[:, 0].std()), float(np.sqrt(np.mean([v.var() for v in sh])))
        mad = lambda v: 1.4826 * float(np.median(np.abs(v - np.median(v)))); mt, ms = mad(own[:, 0]), float(np.mean([mad(v) for v in sh]))
        o = dict(rid=rid, ladder=lad, V_uV=V, t0=t0, dt=dur / len(keep), n=n, peak=p0, s_own=own[:, 0].tolist(), a_own=own[:, 1].tolist(), a_abs=ab[:, 1].tolist(),
                 groups=np.where(ok)[0].tolist(), lost=int((~ok).sum()),
                 s_abs=ab[:, 0].tolist(), rms_time=rt, rms_shuffled=rs, wander=float(np.sqrt(max(rt ** 2 - rs ** 2, 0) / (1 - 1 / G))),
                 mad_time=mt, mad_shuffled=ms, wander_robust=float(np.sqrt(max(mt ** 2 - ms ** 2, 0) / (1 - 1 / G))),
                 edge=int(np.sum(np.abs(own[:, 0]) > SMAX - 0.1) + np.sum(np.abs(ab[:, 0]) > SMAX - 0.1)),
                 span1090=float(np.subtract(*np.percentile(own[:, 0], [90, 10]))), pos=float(np.median(ab[:, 0])))
        res["runs"].append(o)
        print("%5d %-8s %4d uV  %s  groups %3d  rms %.3f (noise %.3f) wander %.3f | robust %.3f (%.3f) wander %.3f | 10-90 %.2f  pos vs 1184 %+.2f kHz  edge %d" % (
            rid, lad, V, datetime.datetime.fromtimestamp(t0).strftime("%H:%M"), n // G, rt, rs, o["wander"], mt, ms, o["wander_robust"], o["span1090"], o["pos"], o["edge"]), flush=True)
    json.dump(res, open(os.path.join(OD, "f0_wander.json"), "w"), indent=1, default=float)

if MODE == "plot":
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import burst_view as BV
    res = json.load(open(os.path.join(OD, "f0_wander.json"))); RU = res["runs"]
    DAY = datetime.datetime.fromtimestamp(RU[0]["t0"]).strftime("%Y-%m-%d")
    TL = next("fridge %.0f mK" % (1e3 * float(l.split()[2])) for l in open(os.path.join(FD.HERE, *[".."] * 4, "minmaxtemp_triton2_CD12_B5_F4.txt")) if l.split()[0] == DAY)
    Z = dict(np.load(os.path.join(HERE, "..", "sideband_dk", "rep_blocks.npz"))); K = json.load(open(os.path.join(HERE, "..", "sideband_dk", "rep_f0.json")))["K"]
    runs = BV.q("SELECT r.run_id, e.name, r.run_timestamp FROM runs r JOIN experiments e ON r.exp_id=e.exp_id WHERE r.run_id BETWEEN 994 AND 1182 "
                "AND r.parameters LIKE 'time_param%' ORDER BY r.run_id")
    wit = []                                           # driven witness: f0 - f_drive = -dw per 10-burst block (rep_f0.duff, K of rep_f0.json)
    for rid, name, t0 in runs:
        m = re.search(r"drive(\d+)u(_rep\d)?", name); key = "%s_%s" % (m.group(2)[1:] if m.group(2) else "#1", m.group(1))
        if key in Z:
            w, nd = Z[key][0], Z[key][1]; u = K * nd; d = 2 * u - np.sqrt(u * u + w * w); dur = (140 if key.startswith("#1") else 700) * (0.69 if key.startswith("#1") else 0.77)
            wit.append(dict(key=key, V=int(m.group(1)), t=(t0 + (np.arange(len(d)) + 0.5) * dur / len(d)).tolist(), f0=(-d).tolist(),
                            span1090=float(np.subtract(*np.percentile(d, [90, 10]))), rms=float(d.std())))
    t00 = RU[0]["t0"]; hr = lambda t: (np.asarray(t) - t00) / 3600 + datetime.datetime.fromtimestamp(t00).hour + datetime.datetime.fromtimestamp(t00).minute / 60
    fig, ax = plt.subplots(2, 1, figsize=(16, 9), gridspec_kw=dict(height_ratios=[1.3, 1]))
    CL = {"#1": "C0", "long": "C4", "rep1": "C1", "rep2": "C2", "undriven": "k"}
    for o in RU:
        t = o["t0"] + (np.array(o["groups"]) + 0.5) * o["dt"] * res["G"]
        if o["ladder"] == "undriven":
            continue
        ax[0].plot(hr(t), F0_1184 + np.array(o["s_abs"]), ".", ms=2.5, color=CL[o["ladder"]])
    for o in wit:
        ax[0].plot(hr(o["t"]), o["f0"], ".", ms=2.5, color="C3" if o["key"].startswith("#1") else "C5")
    u = next(o for o in RU if o["ladder"] == "undriven"); ax[0].axhline(F0_1184, color="k", ls=":", lw=1)
    ax[0].text(hr(RU[0]["t0"]) + 0.02, F0_1184 + 0.1, "undriven run 1184 (3 Aug 07:47, 15 h later)", fontsize=8)
    H = [plt.Line2D([], [], color=c, marker="o", ls="", ms=4, label=l) for c, l in ((CL["#1"], "#1 rows <= 0.46 mV (template shift)"), ("C3", "#1 driven rows: -detuning per block"),
          (CL["long"], "long runs 10/12 uV"), (CL["rep1"], "repeat ladder rep1 <= 0.46 mV"), (CL["rep2"], "rep2 <= 0.46 mV"), ("C5", "repeat ladders driven: -detuning per block"))]
    ax[0].legend(handles=H, fontsize=8, ncol=3, loc="lower left"); ax[0].set(ylabel="f0 - f_drive (kHz)", title="mode position per 10-burst group (7 s)")
    ax[0].set_xlabel("time on 2 Aug 2025 (h; > 24 = 3 Aug)"); ax[0].grid(alpha=0.3)
    for lad, mk in (("#1", "o"), ("long", "D"), ("rep1", "s"), ("rep2", "^")):
        q = [o for o in RU if o["ladder"] == lad]
        ax[1].plot([o["V_uV"] / 1e3 for o in q], [o["wander"] for o in q], mk + "-", color=CL[lad], ms=5, lw=1, label="%s: wander rms (time order minus noise)" % lad)
        ax[1].plot([o["V_uV"] / 1e3 for o in q], [o["rms_shuffled"] for o in q], mk, color=CL[lad], ms=5, mfc="none", label="%s: noise (shuffled groups)" % lad)
    for pre, cl in (("#1", "C3"), ("rep", "C5")):
        q = [o for o in wit if o["key"].startswith(pre)]
        ax[1].plot([o["V"] / 1e3 for o in q], [o["rms"] for o in q], "x", color=cl, ms=6, label="%s driven: rms of the block detuning (incl. noise)" % pre)
    ax[1].set(xscale="log", yscale="log", xlabel="drive (mV)", ylabel="kHz", title="within one row: wander rms and noise per 7-s group"); ax[1].grid(alpha=0.3); ax[1].legend(fontsize=7, ncol=2)
    fig.suptitle("#1 and the repeat ladders (v2, %s): f0 wander, undriven-template shifts at low drive, detuning from (w_j, n_d) at strong drive" % TL, fontsize=10)
    fig.tight_layout(); fig.savefig(os.path.join(OD, "f0_wander_time.png"), dpi=110); plt.close(fig)
    json.dump(wit, open(os.path.join(OD, "witness.json"), "w"), default=float)
    for lad in ("#1", "long", "rep1", "rep2"):
        q = [o for o in RU if o["ladder"] == lad]; lo = [o for o in q if o["V_uV"] <= 74]
        if q:
            print("%-5s rows %2d: wander rms median %.3f (max %.3f), noise median %.3f; rows <= 74 uV: wander median %.3f, max %.3f, 10-90 span median %.2f; positions %+.2f..%+.2f kHz" % (
                lad, len(q), np.median([o["wander"] for o in q]), max(o["wander"] for o in q), np.median([o["rms_shuffled"] for o in q]),
                np.median([o["wander"] for o in lo]) if lo else np.nan, max([o["wander"] for o in lo]) if lo else np.nan, np.median([o["span1090"] for o in lo]) if lo else np.nan,
                min(o["pos"] for o in q), max(o["pos"] for o in q)))
    for pre in ("#1", "rep1", "rep2"):
        q = [o for o in wit if o["key"].startswith(pre)]
        print("%-5s driven rows %2d: block-detuning rms median %.3f (range %.3f-%.3f), 10-90 span %.2f-%.2f kHz" % (pre, len(q), np.median([o["rms"] for o in q]), min(o["rms"] for o in q),
              max(o["rms"] for o in q), min(o["span1090"] for o in q), max(o["span1090"] for o in q)))
    print("saved")

if MODE == "fast":                                     # wander on 1.4-7 s: own-template positions for groups of 2, 5, 10 bursts
    import burst_view as BV
    fs, M20 = BV._load(1020); fF = fs[np.argmax(np.nanmean(M20, 0))]; df = (fs - fF) / 1e3; far = (np.abs(df) > 90) & (np.abs(df) < 110)
    mask = (np.abs(df) < 0.15) | np.any([(df > l["lo"] - PAD) & (df < l["hi"] + PAD) for l in FL["fixed"]], 0); rng = np.random.default_rng(2); out = {}
    for rid in (1184, 950, 952, 954, 1032, 1034, 1078, 1026):
        S = BV._load(rid)[1] - BV.B; S = S[np.isfinite(S).all(1)]; S = S - np.median(S[:, far], 1)[:, None]; T = tmpl(S.mean(0), mask); u, p0 = window(df, T, mask)
        out[rid] = []
        for g in (2, 5, 10):
            n = len(S) // g * g; pt = positions(S[:n].reshape(-1, g, S.shape[1]).mean(1), df, T, u); ok = (pt[:, 1] > 0.3) & (np.abs(pt[:, 0]) < SMAX - 0.1)
            ps = [positions(S[rng.permutation(len(S))[:n]].reshape(-1, g, S.shape[1]).mean(1), df, T, u) for _ in range(3)]
            rt, rs = float(pt[ok, 0].std()), float(np.sqrt(np.mean([q[(q[:, 1] > 0.3) & (np.abs(q[:, 0]) < SMAX - 0.1), 0].var() for q in ps])))
            out[rid].append(dict(G=g, rms_time=rt, rms_shuffled=rs, wander=float(np.sqrt(max(rt ** 2 - rs ** 2, 0) / (1 - 1 / g))), clipped=int((~ok).sum())))
        print("%5d: " % rid + "  ".join("G %2d: %.3f / %.3f -> %.3f" % (q["G"], q["rms_time"], q["rms_shuffled"], q["wander"]) for q in out[rid]), flush=True)
    json.dump(out, open(os.path.join(OD, "fast.json"), "w"), indent=1)

if MODE == "conv":                                     # does the measured within-row wander wash out the fit? #1 rows <= 0.46 mV, saved spectra
    sys.argv = ["dfree_fit.py", "conv"]
    import dfree_fit as D
    DF, T = D.DF, D.T; ctx = T.prepare(); x, R = ctx[0], ctx[4]; D.CTX = ctx
    res = json.load(open(os.path.join(OD, "f0_wander.json"))); A = json.load(open(os.path.join(D.OUT, "all_TDflatd.json"))); p = A["params"]; RW = {o["uV"]: o for o in A["rows"]}
    out = []
    for o in [q for q in res["runs"] if q["ladder"] == "#1"]:
        r = next((q for q in R if q["drives"][0] == o["V_uV"]), None)
        if r is None or o["V_uV"] not in RW:
            continue
        s = np.array(o["s_own"]); s = s - s.mean(); sh = s * np.sqrt(max(1 - o["rms_shuffled"] ** 2 / max(o["rms_time"] ** 2, 1e-12), 0))   # noise removed (shrunk)
        S0 = np.array(RW[o["V_uV"]]["S"]); S1 = np.mean([np.interp(x - v, x, S0) for v in sh], 0); S2 = np.mean([np.interp(x - v, x, S0) for v in s], 0)
        sub = ctx[:4] + ([r], ctx[5]); f = lambda S: DF.nll(p, sub, [(S, RW[o["V_uV"]]["coh"], RW[o["V_uV"]]["n2"])])[1][0]
        q0, q1, q2 = f(S0), f(S1), f(S2); m = lambda q: q["whittle"] / q["nbins"]
        out.append(dict(V_uV=o["V_uV"], wander=o["wander"], misfit=m(q0), misfit_wander=m(q1), misfit_measured=m(q2)))
        print("%4d uV  wander %.3f kHz  misfit %.2f -> %.2f (noise removed) / %.2f (measured positions)" % (o["V_uV"], o["wander"], m(q0), m(q1), m(q2)))
    json.dump(out, open(os.path.join(OD, "conv.json"), "w"), indent=1)
