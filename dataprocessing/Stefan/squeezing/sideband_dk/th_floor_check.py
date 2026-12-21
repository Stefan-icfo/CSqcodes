"""#1 undriven line: kerr_fit's quasistatic thermal fit (replica, Gamma fixed) with the floor fixed instead of free, with one-sided window
edges, and the summed power within the window; route A recomputed from the tracked rows.  Memo: memos/readout_filter/readout_filter_calibration.
usage: python th_floor_check.py -> out_filter/empw15/th_floor_check.json and printout"""
import os, sys, csv, json, numpy as np
from scipy.optimize import curve_fit
os.environ["FE_FILTER"] = "emp"; sys.argv = ["kerr_fit.py", "t200", "dkover"]
SQ = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, SQ)
import kerr_fit as KF
G = {"filt": 0.42733054853408603, "raw": 0.4700918035389561}
lab, db, bg, ids, tid = [d for d in KF.DATASETS if d[0] == KF.FLAB][0][:5]
dat = {k: KF.th_bin(lab, *KF.thermal_override(lab, *(KF.cached if k == "filt" else KF._cached)(os.path.basename(db)[:-3], db, bg, ids, tid)[3:5])) for k in G}
x0, sp0 = KF.cached(os.path.basename(db)[:-3], db, bg, ids, tid)[:2]; fT = KF.find_tone(x0, sp0)[0] * 1e6; fC = float(KF._hz()["fF_Hz"])

def fit(kind, lo, hi, fl=None):                     # replica of kerr_fit.fit_thermal_kerr (Gamma fixed exactly); fl: floor fixed instead of free
    fx, py = dat[kind]; d = (fx * 1e6 - fC) / 1e3; m = (d > lo) & (d < hi); fx, py = fx[m], py[m]
    piv = float(np.median(fx)) * 1e6; df = (fx * 1e6 - piv) / 1e3; y = py * 1e15; span = df[-1] - df[0]
    df0_g, G_g, A_g, fl_g = KF._guesses(df, y); m1 = np.abs(df - df0_g) < 40 * G_g
    m1 = m1 if m1.sum() >= 20 else np.ones_like(df, bool); fp = abs(fl_g) * 5 + 1
    lo1, hi1 = [df0_g - 0.5 * span, G_g * 0.05, 0.0, -fp], [df0_g + 0.5 * span, G_g * 20, np.inf, fp]
    (df0_0, G_0, A_0, fl_0), _ = curve_fit(KF._lorentz_scaled, df[m1], y[m1], p0=np.clip([df0_g, G_g, A_g, fl_g], lo1, hi1), bounds=(lo1, hi1), maxfev=20000)
    m2 = np.abs(df - df0_0) < 40 * G_0; m2 = m2 if m2.sum() >= 20 else np.ones_like(df, bool); x, yw = df[m2], y[m2]
    wt = 1 + 2 * np.exp(-((x - df0_0) / (2 * G_0)) ** 2); g = G[kind]; fp2 = abs(fl_0) * 3 + 1
    if fl is None:
        mod = lambda q, a, e, A, f: KF._kerr_scaled(q, a, g, e, A, f); lo2, hi2 = [df0_0 - 0.3 * span, -1e3, A_0 * 0.1, -fp2], [df0_0 + 0.3 * span, 1e3, A_0 * 10, fp2]
    else:
        mod = lambda q, a, e, A: KF._kerr_scaled(q, a, g, e, A, fl); lo2, hi2 = [df0_0 - 0.3 * span, -1e3, A_0 * 0.1], [df0_0 + 0.3 * span, 1e3, A_0 * 10]
    best = None
    for e0 in (-10, -5, -2.5, -1.5, -0.8, -0.3, 0.0, 0.3, 0.8, 1.5, 2.5, 5, 10):
        try:
            p, _ = curve_fit(mod, x, yw, p0=[df0_0, e0, A_0] + ([fl_0] if fl is None else []), bounds=(lo2, hi2), sigma=1 / wt, maxfev=30000)
            r = float(np.sum(((yw - mod(x, *p)) * wt) ** 2))
            if best is None or r < best[0]:
                best = (r, p)
        except (RuntimeError, ValueError):
            continue
    p = best[1]; return p[2] * 1e3, (fT - (piv + p[0] * 1e3)) / 1e3, p[1], (p[3] if fl is None else fl)

def routeA(tag, A, dw):
    p = os.path.join(SQ, "kerr_v37", *([] if tag == "before" else ["out_filter", tag]), "rowdata", "rows_1_v2_951.csv"); hd = open(p).readline()
    A0 = float(hd.split("Area_th=")[1].split()[0]); R = [r for r in csv.DictReader(open(p).readlines()[1:]) if r["in_K_mean"] == "1" and int(r["drive_uV"]) != 3418]
    w = np.array([float(r["wsat_kHz"]) for r in R]); nd = np.array([float(r["n_d"]) for r in R]) * A0 / A
    return float(np.mean((2 * dw + np.sqrt(dw ** 2 + 3 * w ** 2)) / 3 * 1e3 / nd))

out = {}
for name, kind, lo, hi, fl in (("raw_-40_+110", "raw", -40, 110, None), ("raw_-110_+40", "raw", -110, 40, None), ("raw_pm40", "raw", -40, 40, None),
                               ("filt_pm15", "filt", -15, 15, None), ("filt_pm15_fl0.55", "filt", -15, 15, 0.55), ("filt_pm15_fl0", "filt", -15, 15, 0.0),
                               ("raw_pm15", "raw", -15, 15, None), ("raw_pm15_fl0.32", "raw", -15, 15, 0.32),
                               ("filt_-15_+40", "filt", -15, 40, None), ("filt_-40_+15", "filt", -40, 15, None)):
    A, dw, eta, flo = fit(kind, lo, hi, fl); K = routeA("emp" if kind == "filt" else "before", A, dw)
    out[name] = dict(A=A, dw=dw, eta=float(eta), floor=float(flo), routeA=K)
    print("%-18s A %8.0f fW  dw %+.3f kHz  eta %6.2f  floor %.3f  route A %.0f Hz" % (name, A, dw, eta, flo, K), flush=True)
for k in G:                                          # summed undriven power within +-15 kHz (data above the far level, as sb_mf sums)
    fx, py = dat[k]; d = (fx * 1e6 - fC) / 1e3; bw = (fx[1] - fx[0]) * 1e6
    print("%s: sum within +-15 kHz %.0f fW, within +-10 %.0f, +-20 %.0f" % (k, *(float(np.sum(py[np.abs(d) < W]) * bw * 1e15) for W in (15, 10, 20))))
json.dump(out, open(os.path.join(SQ, "sideband_dk", "out_filter", "empw15", "th_floor_check.json"), "w"), indent=1)
