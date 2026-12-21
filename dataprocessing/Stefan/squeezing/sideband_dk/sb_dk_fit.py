# -*- coding: utf-8 -*-
"""Sideband fits with Eq. (2.1) of the formula memo duffing_spectral_fitting_kerr.pdf (1 Dec 2026), datasets of the main text
of kerr_memo_short_v37 (#1, #3-#6, #10).  Per tracked row (kerr_v37/rowdata): N0 + sum_sigma A_sigma L_D(f; fF + sigma w, G,
sigma a), a = B(R) c(R) K (f0/fF)^2 (kT/h fF) / 2G, R = A+/A-, c = (R+1)/(R-1), u = ((sqrt R - 1)/(sqrt R + 1))^2,
B = (15u^2 - 6u - 1)/8 (high branch, Eqs. 2.2, 2.5, 2.6).  Free: w, G, K >= 0, A+, A- = r A+ (0 <= r < 1), N0; T = 200 mK, fF
fixed.  Variants: "free" (as prescribed), "fix" (G = main-text Gamma), "lor" (K = 0: Lorentzian sidebands).  Not in Eq. (2.1):
the drive tone, a fixed-width Lorentzian (as kerr_fit) with its core masked.  Also u, dw and K from R and w (Eqs. 2.6, 2.7).
Writes sb_dk_<label>.json and sb_<label>.png here."""
import os, sys, csv, json, glob, pickle, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
HERE = os.path.dirname(os.path.abspath(__file__)); SQ = os.path.dirname(HERE)
sys.path.insert(0, SQ)
import kerr_fit as KF
FILT = KF.FILT                                   # readout-filter reanalysis of #1 (env FE_FILTER): outputs in sideband_dk/out_filter/<FILT>/
if FILT:
    HERE = os.path.join(HERE, "out_filter", FILT); os.makedirs(HERE, exist_ok=True)
SUMW = 40.0 if FILT else None                    # filter mode: full sums only within +-40 kHz (1/h <= 3; decision of 20 Dec 2026)

T, kB, h = 0.2, KF.kB, KF.h
LABELS = ["1 v2 951", "3 v4 29", "4 v4 152", "5 v5 4", "6 v5 66", "7 v8 1074", "8 v8 1381", "9 v8 1708", "10 v11 2948"]
# per-dataset bounds: #3 slides onto the broad hump next to its narrow satellite otherwise (w within +-3% of the tracked value, G <= 1.5 Gsat)
OPTS = {"3 v4 29": dict(wtol=0.03, gfac=1.5), "8 v8 1381": dict(rmax=20.0)}   # #8: lower sideband can be the stronger (a = 0 variant only)
CAL = json.load(open(os.path.join(SQ, "kerr_v37", "cal_groups.json")))
DS, NS = 0.02, 2 ** 14
S = np.arange(NS) * DS; WS = np.ones(NS); WS[0] = 0.5
ZG = np.fft.fftshift(np.fft.fftfreq(NS, DS)) * 2 * np.pi
_C = {}


def dk(a):
    """L_D of Eq. (1.5) on the z grid (area 1 in z, z = (f - f0)/G, G = HWHM); same kernel as kerr_fit._dk_shape"""
    if a not in _C:
        if len(_C) > 200:
            _C.clear()
        d = np.sqrt(1 + 4j * a); c = (1 + 2j * a) / d
        g = 4 * np.exp((1 - 2 * d) * S) / ((1 + c) + (1 - c) * np.exp(-2 * d * S)) ** 2
        _C[a] = 1 / (np.pi * (1 + ZG * ZG)) if a == 0 else np.fft.fftshift((NS * np.fft.ifft(g * WS)).real) * DS / np.pi
    return _C[a]


def ev(L, z):
    return np.where(np.abs(z) < ZG[-1] - 1, np.interp(z, ZG, L), 1 / (np.pi * z * z))


def shape_pars(r, K, G, fF, f0):
    c = (1 + r) / (1 - r); u = ((1 - np.sqrt(r)) / (1 + np.sqrt(r))) ** 2; B = (15 * u * u - 6 * u - 1) / 8
    return c, B, B * K * (f0 / fF) ** 2 * c * kB * T / (h * fF * 1e6) / (2 * G * 1e3)


def make_model(gt, fF, f0, kfix=None):
    """Eq. (2.1) + drive tone + outward step P, onset ds beyond the strong sideband, width Ws (background beyond N0, see header)"""
    def m(df, w, G, K, Ap, r, N0, P, ds, Ws, At):
        L = dk(shape_pars(r, K if kfix is None else kfix, G, fF, f0)[2])
        return (N0 + P * (0.5 + np.arctan((df - w - ds) / Ws) / np.pi) + KF._lor(df, gt, At)
                + Ap / (G * 1e3) * (ev(L, (df - w) / G) + r * ev(L, -(df + w) / G)))
    return m


def rows_csv(label):
    p = os.path.join(SQ, "kerr_v37", *(["out_filter", FILT] if FILT and label == KF.FLAB else []), "rowdata", "rows_%s.csv" % label.replace(" ", "_"))
    hd = open(p).readline()
    return {k: float(hd.split(k + "=")[1].split()[0]) for k in ("Gamma", "dw", "f0", "nbar", "Area_th")}, list(csv.DictReader(open(p).readlines()[1:]))


def k_th_dk(label):
    g = glob.glob(os.path.join(SQ, ".cache", "th_%s%s_dk_*eta_max=40.0*.pkl" % (label, ("_f" + FILT) if FILT and label == KF.FLAB else "")))
    th = pickle.load(open(max(g, key=os.path.getmtime) if FILT and label == KF.FLAB else g[0], "rb"))   # filter: newest refit
    return th["beta"] * h * th["f0"] / (kB * T)


def load(label):
    lab, db, bg, ids, tid, grp, opts = [d for d in KF.DATASETS if d[0] == label][0]
    x, spec, drives, x_th, y_th, _ = KF.cached(os.path.basename(db)[:-3], db, bg, ids, tid)
    fF, gt = KF.find_tone(x, spec)
    if opts.get("notch_lines"):
        yth = (y_th[:len(x)] if len(y_th) >= len(x) else np.pad(y_th, (0, len(x) - len(y_th)), mode="edge")) * 1e15
        spec, _ = KF.notch_fixed_lines(x, spec, yth, fF, **opts["notch_lines"])
    return x, spec, drives, fF, gt, opts.get("excl_kHz", [])


def bin70(x, y):
    """bin the last axis of y (and x, MHz) to ~70 Hz: v4/v5 have 3.35 Hz bins, v2 70 Hz (n = 1, unchanged)"""
    n = max(1, int(round(70e-6 / np.median(np.diff(x))))); m = len(x) // n * n; y = np.asarray(y)
    return x[:m].reshape(-1, n).mean(1), y[..., :m].reshape(y.shape[:-1] + (-1, n)).mean(-1)


def load70(label):
    x, spec, drives, fF, gt, excl = load(label); x, spec = bin70(x, spec)
    return x, spec, drives, fF, gt, excl


def hits_excl(w0, W, excl, pad=0.3):
    """True if a sideband window (|f - fF -/+ w0| < W, kHz) overlaps a fixed spurious line of excl_kHz"""
    return any(max(lo - pad, c - W) < min(hi + pad, c + W) for lo, hi in excl for c in (w0, -w0))


def excl_of(label):
    return [d for d in KF.DATASETS if d[0] == label][0][6].get("excl_kHz", [])


TMK = {"1": "34 mK", "3": "33-34 mK", "4": "34-35 mK", "5": "34-35 mK", "6": "34-35 mK"}   # fridge, minmaxtemp_triton2 daily file


def mask(df, w0, G0, gt, dbin, excl):
    cut = max(5 * gt, 5 * dbin, 0.3 * w0)
    m = (np.abs(df) < 2 * w0 + 3 * G0) & (np.abs(df) > cut)
    for lo, hi in excl:
        m &= ~((df > lo) & (df < hi))
    return m, cut


VARIANTS = (("lor", 0.0, False, False), ("free", None, False, False), ("fix", None, True, False), ("flat", None, False, True))


def fit_row(df, y, m, p0, gt, fF, f0, Gm, wtol=0.3, gmax=5.0, rmax=0.95):
    """weights: sigma = preliminary K = 0 model (noise of an averaged PSD ~ its level, cf. Eq. 1.10), floored at the 10th percentile"""
    w0 = p0[0]
    lo0 = [(1 - wtol) * w0, 0.05, 0.0, 0.0, 0.0, -np.inf, -np.inf, 0.0, 0.03, 0.0]
    hi0 = [(1 + wtol) * w0, gmax, 2e4, np.inf, rmax, np.inf, np.inf, 1.5 * w0, w0, np.inf]
    pre = curve_fit(make_model(gt, fF, f0, 0.0), df[m], y[m], p0=np.clip(p0, lo0, hi0), bounds=(lo0, hi0), x_scale="jac", maxfev=6000)[0]
    sg = np.maximum(make_model(gt, fF, f0, 0.0)(df[m], *pre), max(np.percentile(y[m], 10), 1e-3 * np.max(y[m])))
    fits = {}
    for name, kfix, gfix, flat in VARIANTS:
        lo, hi = list(lo0), list(hi0)
        if name != "lor":
            hi[4] = min(hi[4], 0.95)
        if gfix:
            lo[1], hi[1] = Gm * (1 - 1e-6), Gm * (1 + 1e-6)
        if flat:
            for i in (6, 7, 8):
                lo[i], hi[i] = (pre[i] if i > 6 else 0.0) - 1e-9, (pre[i] if i > 6 else 0.0) + 1e-9
        mod, best = make_model(gt, fF, f0, kfix), None
        for K0 in ([0.0] if kfix is not None else [0.0, 30.0, 150.0, 500.0]):
            pp = np.clip([pre[0], Gm if gfix else pre[1], K0] + list(pre[3:6]) + [0.0 if flat else pre[6]] + list(pre[7:]), lo, hi)
            try:
                p, cv = curve_fit(mod, df[m], y[m], p0=pp, sigma=sg, bounds=(lo, hi), x_scale="jac", maxfev=4000)
            except (RuntimeError, ValueError):
                continue
            chi = float(np.sum(((y[m] - mod(df[m], *p)) / sg) ** 2))
            if best is None or chi < best["chi2"]:
                c, B, a = shape_pars(p[4], p[2], p[1], fF, f0)
                e = np.sqrt(np.clip(np.diag(cv), 0, None))
                best = dict(p=list(p), e=list(e), chi2=chi, c=c, B=B, a=a, R=1 / max(p[4], 1e-12), r_snr=p[4] / max(e[4], 1e-12))
        fits[name] = best
    return fits


def fit_dataset(label):
    x, spec, drives, fF, gt, excl = load(label)
    hd, rd = rows_csv(label)
    df = (x - fF) * 1e3; dbin = abs(df[1] - df[0])
    imax = max(max(float(q["I_plus_fW"]), float(q["I_minus_fW"])) for q in rd)
    out = []
    for q in rd:
        w0, G0, Im, Ip = (float(q[k]) for k in ("wsat_kHz", "Gsat_kHz", "I_minus_fW", "I_plus_fW"))
        if q["resolved_G"] != "1" or max(Im, Ip) < 0.05 * imax:
            continue
        k = int(np.where(drives == int(q["drive_uV"]))[0][0])
        y = spec[k] * 1e15
        m, cut = mask(df, w0, G0, gt, dbin, excl)
        At0 = max(y[np.abs(df) <= max(gt, dbin)].max() - np.median(y), 1.0)
        N00 = float(np.median(y[m & (df < -w0 - 3 * G0)])) if (m & (df < -w0 - 3 * G0)).sum() > 10 else float(np.percentile(y[m], 20))
        P0 = max(float(np.median(y[m & (df > w0 + 3 * G0)])) - N00, 0.0) if (m & (df > w0 + 3 * G0)).sum() > 10 else 0.0
        p0 = [w0, G0, 0.0, np.pi * max(Ip, Im) * G0 * 1e3, min(max(Im / max(Ip, 1e-9), 0.03), 0.9), N00, P0, 2 * G0, G0, At0]
        o = OPTS.get(label, {})
        fits = fit_row(df, y, m, p0, gt, fF, hd["f0"], hd["Gamma"], o.get("wtol", 0.3), o["gfac"] * G0 if "gfac" in o else 5.0, o.get("rmax", 0.95))
        f = fits["free"]; c = f["c"]; s2 = np.sqrt(c * c - 1); e2 = c + s2   # e^{2 phi}
        nd = float(q["n_d"])
        uR, dwR = f["p"][0] * s2, f["p"][0] * (e2 - 3 / e2) / 2
        out.append(dict(drive=int(q["drive_uV"]), k=k, n=int(m.sum()), cut=cut, fits=fits, R_pred=float(q["R_pred"]), K_A=float(q["K_row_Hz"]),
                        n_d=nd, in_K=q["in_K_mean"] == "1", u_R=uR, dw_R=dwR, K_R=uR * 1e3 / nd))
        print("%s %6d uV | free: w %6.2f G %.3f K %7.1f+-%7.1f R %8.3g (%.1f sig) B %+.3f a %+.3f P %.2f | fix: K %7.1f+-%6.1f | flat: K %6.1f R %8.3g"
              " | chi2 free/lor %.3f fix/lor %.3f flat/lor %.3f | K_A %.0f K_R %.0f dw_R %+.2f" % (
                  label, out[-1]["drive"], f["p"][0], f["p"][1], f["p"][2], f["e"][2], f["R"], f["r_snr"], f["B"], f["a"], f["p"][6],
                  fits["fix"]["p"][2], fits["fix"]["e"][2], fits["flat"]["p"][2], fits["flat"]["R"], f["chi2"] / fits["lor"]["chi2"],
                  fits["fix"]["chi2"] / fits["lor"]["chi2"], fits["flat"]["chi2"] / fits["lor"]["chi2"], out[-1]["K_A"], out[-1]["K_R"], dwR), flush=True)
    return dict(label=label, fF=fF, gt=gt, f0=hd["f0"], dw=hd["dw"], Gamma=hd["Gamma"], cal=CAL[label], Kth_dk=k_th_dk(label),
                rows=out, excl=excl)


def plot(D, x, spec):
    rows, lab = D["rows"], D["label"]
    df = (x - D["fF"]) * 1e3
    sel = [rows[int(round(i))] for i in np.linspace(0, len(rows) - 1, min(4, len(rows)))]
    fig = plt.figure(figsize=(16, 7.6))
    for i, q in enumerate(sel):
        ax = fig.add_subplot(2, 4, i + 1)
        y = spec[q["k"]] * 1e15
        F = q["fits"]; w, G = F["free"]["p"][:2]
        wn = 2 * w + 3 * G; m = np.abs(df) < wn; xm = df[m]
        ax.plot(xm, y[m], "-", color="0.6", lw=0.5, label="data")
        for name, st, col, lb in (("free", "-", "C3", "Eq. (2.1) + step"), ("lor", "--", "C0", "same, $a_j$ = 0 (Lorentzian)"),
                                  ("flat", ":", "k", "Eq. (2.1), flat $N_0$")):
            p = F[name]["p"]
            ax.plot(xm, make_model(D["gt"], D["fF"], D["f0"], 0.0 if name == "lor" else None)(xm, *p), st, color=col, lw=1.1, label=lb)
        ax.axvspan(-q["cut"], q["cut"], color="0.88", zorder=0)
        for lo, hi in D["excl"]:
            ax.axvspan(lo, hi, color="0.88", zorder=0)
        pk = F["free"]["p"][3] / (np.pi * G * 1e3)
        ax.set_yscale("log"); ax.set_ylim(0.3 * max(np.percentile(y[m], 3), 1e-2 * pk), 3 * pk); ax.set_xlim(-wn, wn)
        ax.set_title(r"%.2f mV: $\omega_j$=%.2f kHz, $\Gamma$=%.0f Hz, R=%.3g, a$_j$=%+.2f" "\n"
                     r"$\chi^2/\chi^2_{a=0}$=%.3f; flat $N_0$: R=%.3g, $\chi^2/\chi^2_{\rm step}$=%.2f" % (
            q["drive"] / 1e3, w, G * 1e3, F["free"]["R"], F["free"]["a"], F["free"]["chi2"] / F["lor"]["chi2"],
            F["flat"]["R"], F["flat"]["chi2"] / F["free"]["chi2"]), fontsize=7.3)
        ax.set_xlabel("f $-$ f$_F$ (kHz)", fontsize=8); ax.tick_params(labelsize=7)
        if i == 0:
            ax.set_ylabel("PSD (fW/Hz)", fontsize=8); ax.legend(fontsize=6.3, loc="upper left")
    dv = np.array([q["drive"] for q in rows]) / 1e3
    fr = [q["fits"]["free"] for q in rows]; ok = np.array([f["r_snr"] >= 3 and f["R"] > 2 for f in fr])
    s, Ath = (D["fF"] / D["f0"]) ** 2, rows_csv(lab)[0]["Area_th"]
    c = np.array([f["c"] for f in fr]); A = np.array([f["p"][3] * (1 + f["p"][4]) for f in fr]) * s
    ped = np.array([f["p"][6] * max(f["p"][0] + 3 * f["p"][1] - f["p"][7], 0) * 1e3 for f in fr]) * s
    cp = np.array([(q["R_pred"] + 1) / (q["R_pred"] - 1) if q["R_pred"] > 1 else np.nan for q in rows])
    ax = fig.add_subplot(2, 3, 4)
    ax.plot(dv[ok], (A / (c * Ath))[ok], "o", color="C3", ms=4, label=r"areas: $(A_++A_-)(\omega_F/\omega_0)^2/(c_j\,{\rm Area_{th}})$")
    ax.plot(dv[ok], ((A + ped) / (c * Ath))[ok], "o", mfc="none", color="C3", ms=4, label="same + step inside window")
    ax.plot(dv[ok], c[ok], "x", color="k", ms=5, label=r"Eq. 7.15: $c_j=\cosh 2\varphi_j=(R_j+1)/(R_j-1)$")
    ax.plot(dv, cp, "s", mfc="none", color="0.4", ms=5, label=r"Eq. 7.15 with $R_j$ from $\omega_j$, $\delta\omega$ (main)")
    ax.axhline(1, color="0.6", ls=":", lw=1)
    ax.set_xscale("log"); ax.set_ylim(0, None); ax.set_xlabel("drive (mV)"); ax.set_ylabel(r"$\bar n_e/\bar n_{\rm ref}$"); ax.legend(fontsize=6.3)
    ax = fig.add_subplot(2, 3, 5)
    ax.plot(dv, [q["fits"]["free"]["R"] for q in rows], "o", color="C3", ms=4, label="$A_+/A_-$, Eq. (2.1) + step")
    ax.plot(dv, [q["fits"]["flat"]["R"] for q in rows], "x", color="k", ms=5, label="$A_+/A_-$, flat $N_0$")
    ax.plot(dv, [q["R_pred"] for q in rows], "s", mfc="none", color="0.4", ms=5, label="$\coth^2\\varphi_j$ from $\omega_j$, $\delta\omega$ (main)")
    ax.axhline((2 + np.sqrt(3)) ** 2, color="0.6", ls=":", lw=1, label="$\delta\omega=0$: 13.9")
    ax.axhline(39.7, color="C2", ls=":", lw=1, label="$B_j=0$: 39.7")
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_ylim(1, 1e4); ax.set_xlabel("drive (mV)"); ax.set_ylabel("$R_j$"); ax.legend(fontsize=6.3)
    ax = fig.add_subplot(2, 3, 6)
    ax.plot(dv, [q["fits"]["free"]["p"][1] * 1e3 for q in rows], "o", color="C3", ms=4, label="Eq. (2.1) + step")
    ax.plot(dv, [q["fits"]["lor"]["p"][1] * 1e3 for q in rows], "s", mfc="none", color="C0", ms=5, label="$a_j$ = 0")
    ax.axhline(D["Gamma"] * 1e3, color="C1", ls="-.", lw=1, label="$\Gamma$ main text")
    ax.set_xscale("log"); ax.set_xlabel("drive (mV)"); ax.set_ylabel("$\Gamma$ (Hz, HWHM)"); ax.legend(fontsize=6.3)
    fig.suptitle("#%s: sideband fits, Eq. (2.1) (grey: masked)" % lab, fontsize=10)
    fig.subplots_adjust(left=0.05, right=0.99, top=0.9, bottom=0.07, hspace=0.42, wspace=0.28)
    fig.savefig(os.path.join(HERE, "sb_%s.png" % lab.replace(" ", "_")), dpi=130); plt.close(fig)


if __name__ == "__main__":
    sel = [a for a in sys.argv[1:] if a != "plot"]
    for lab in LABELS:
        if sel and lab.split()[0] not in sel:
            continue
        J = os.path.join(HERE, "sb_dk_%s.json" % lab.replace(" ", "_"))
        if "plot" in sys.argv and os.path.exists(J):
            D = json.load(open(J))
        else:
            D = fit_dataset(lab)
            json.dump(D, open(J, "w"), indent=1, default=float)
        x, spec = load(lab)[:2]
        plot(D, x, spec)
