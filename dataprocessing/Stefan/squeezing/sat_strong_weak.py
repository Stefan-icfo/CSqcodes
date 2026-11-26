"""Strong against weak satellite: is the non-Lorentzian lineshape a property of the strongly transduced sideband only?

Every resolved row, both satellites, each on its own, in the outward coordinate u = s(f - f_F) - w (s = side, u > 0 away
from the tone), on a grid rebinned to ~Gamma/6.  Two treatments:
  raw  -- as measured: baseline = mean of the two outer edge strips of the window (symmetric by construction);
  ped  -- the broad pedestal subtracted first.  At each frequency it is the median of the rows whose satellites both lie
          further OUT than that frequency by >= COUT linewidths, so no satellite's own outward tail can leak into it; each
          row's copy is scaled on that row's own satellite-free inner region.
Per satellite: Lorentzian fitted to the core (|u - u0| < 1.5 g0) with the baseline fixed; height-normalised residual
averaged over the wings, outward (t in [2, 4.5]) and inward (t in [-4.5, -2]), t = (u - u0)/gamma."""
import os, csv, json, numpy as np
from scipy.optimize import least_squares
import kerr_fit as K

HERE = os.path.dirname(os.path.abspath(__file__))
LABS = ["1 v2 951", "3 v4 29", "4 v4 152", "5 v5 4", "6 v5 66", "7 v8 1074", "8 v8 1381", "9 v8 1708", "10 v11 2948"]
GROUP = {"1 v2 951": "A", "3 v4 29": "A", "4 v4 152": "A", "5 v5 4": "A", "6 v5 66": "A", "7 v8 1074": "B",
         "8 v8 1381": "C", "9 v8 1708": "C", "10 v11 2948": "D"}
TGRID = np.linspace(-10, 10, 201)
WING = (2.0, 4.5)
COUT = 6.0
LINEAR = True                                  # raw mode baseline: line through the window edges


def load(lab):
    d = [x for x in K.DATASETS if x[0] == lab][0]
    x, spec, drives, x_th, y_th, ts = K.cached(os.path.basename(d[1])[:-3], d[1], d[2], list(d[3]), d[4])
    fF, _ = K.find_tone(x, spec)
    L = open(os.path.join(HERE, "rowdata", "rows_%s.csv" % lab.replace(" ", "_"))).read().splitlines()
    G = float(L[0].split("Gamma=")[1].split()[0])
    allr = sorted([r for r in csv.DictReader(L[1:]) if np.isfinite(float(r["wsat_kHz"]))], key=lambda r: float(r["drive_uV"]))
    df = (x - fF) * 1e3
    bad = np.zeros(len(x), bool)
    for a, b in (d[6].get("excl_kHz") or []):
        bad |= (df > a) & (df < b)
    gs = np.median([float(r["Gsat_kHz"]) for r in allr if r["valid"] in ("1", "1.0", "True")])
    nb = max(1, int(round(min(G, gs) / 6 / abs(df[1] - df[0]))))
    n = (len(df) // nb) * nb
    k = [int(np.argmin(np.abs(drives - float(r["drive_uV"])))) for r in allr]
    Y = (spec[k][:, :n] * 1e15).reshape(len(k), -1, nb).mean(2)
    D = dict(lab=lab, df=df[:n].reshape(-1, nb).mean(1), Y=Y, bad=bad[:n].reshape(-1, nb).any(1), rows=allr,
             valid=np.array([r["valid"] in ("1", "1.0", "True") for r in allr]), G=G, gs=gs, fF=fF,
             w=np.array([float(r["wsat_kHz"]) for r in allr]), g=np.array([float(r["Gsat_kHz"]) for r in allr]),
             drive=np.array([float(r["drive_uV"]) for r in allr]), nd=np.array([float(r["n_d"]) for r in allr]),
             x_th=x_th, y_th=y_th * 1e15)
    ip = np.array([float(r["I_plus_fW"]) for r in allr]); im = np.array([float(r["I_minus_fW"]) for r in allr])
    D["strong"] = +1 if np.nanmedian(ip[D["valid"]]) >= np.nanmedian(im[D["valid"]]) else -1
    return D


def pedestal(D, tone_kHz=1.0, nmin=2):
    """frequency-fixed background from rows whose satellites are both further out by >= COUT linewidths; NaN elsewhere"""
    gg = np.maximum(D["g"], D["G"])
    clear = D["w"][:, None] > np.abs(D["df"])[None, :] + COUT * gg[:, None]
    clear &= (np.abs(D["df"]) > tone_kHz)[None, :] & ~D["bad"][None, :]
    P = np.full(len(D["df"]), np.nan)
    for i in np.flatnonzero(clear.sum(0) >= nmin):
        P[i] = np.median(D["Y"][clear[:, i], i])
    sc = np.ones(len(D["rows"]))
    for k in range(len(D["rows"])):
        m = clear[k] & np.isfinite(P) & (P > 0)                    # this row's own satellite-free inner region
        if m.sum() > 10:
            sc[k] = np.median(D["Y"][k, m] / P[m])
    return P, sc


def lor(u, A, u0, g):
    return A * g * g / ((u - u0) ** 2 + g * g)


def sat(D, k, s, y, Wfac=6.0, Wmax=None):
    """one satellite: window, symmetric edge baseline (raw) or none (ped), core Lorentzian, normalised profile, wing excess"""
    w = D["w"][k]; g0 = min(max(D["g"][k], 0.6 * D["G"]), 2.5 * D["G"])
    W = min(Wfac * g0, 0.45 * w) if Wmax is None else min(Wmax * g0, w - 1.0)
    u = s * D["df"] - w
    m = (np.abs(u) < W) & ~D["bad"] & np.isfinite(y)
    if m.sum() < 25 or W < 3 * g0:
        return None
    uu, yy = u[m], y[m]
    o = np.argsort(uu); uu, yy = uu[o], yy[o]
    dd = np.diff(yy); sig = 1.4826 * np.median(np.abs(dd - np.median(dd))) / np.sqrt(2) + 1e-12
    We = min(W, 6 * g0)
    ein, eout = (uu < -0.85 * We) & (uu > -We), (uu > 0.85 * We) & (uu < We)
    if Wmax is not None:
        c = np.zeros_like(uu)
    elif LINEAR and ein.sum() > 1 and eout.sum() > 1:     # straight line through the two edge strips: removes a smooth
        ci, co = np.mean(yy[ein]), np.mean(yy[eout])      # slope exactly, cannot hide a step at the satellite
        c = ci + (co - ci) * (uu + We) / (2 * We)
    else:
        c = np.full_like(uu, np.mean(yy[ein | eout]))
    core = np.abs(uu) < 1.5 * g0
    if core.sum() < 6:
        return None
    try:
        f = least_squares(lambda p: lor(uu[core], *p) + c[core] - yy[core], [max((yy - c)[core].max(), sig), 0.0, g0],
                          bounds=([0, -g0, 0.3 * g0], [np.inf, g0, 3 * g0]))
    except Exception:
        return None
    A, u0, g = f.x
    t = (uu - u0) / g
    z = (yy - c) / A
    prof = np.interp(TGRID, t, z, left=np.nan, right=np.nan)
    res = z - 1 / (1 + t ** 2)
    eo = res[(t >= WING[0]) & (t <= WING[1])]; ei = res[(t <= -WING[0]) & (t >= -WING[1])]
    npt = max(1.0, g / 6 / max(np.median(np.diff(uu)), 1e-9))       # bins per gamma/6 (for the per-point error)
    e1 = sig / A / np.sqrt(npt)
    return dict(A=A, u0=u0, g=g, c=float(np.mean(c)), sig=sig, snr=A / sig, prof=prof, perr=e1,
                Eout=np.mean(eo) if len(eo) > 3 else np.nan, Ein=np.mean(ei) if len(ei) > 3 else np.nan,
                eE=e1 / np.sqrt(max(len(eo), 1)), drive=D["drive"][k], w=w, nd=D["nd"][k])


def analyse(lab, mode="raw", D=None):
    D = load(lab) if D is None else D
    out = dict(lab=lab, G=D["G"], strong=D["strong"], group=GROUP[lab], rows=[])
    if mode == "ped":
        P, sc = pedestal(D)
    for k in np.flatnonzero(D["valid"]):
        if D["w"][k] < 4 * D["g"][k]:
            continue
        y = D["Y"][k] if mode == "raw" else D["Y"][k] - sc[k] * P
        kw = {} if mode == "raw" else dict(Wmax=10.0)
        fs, fw = sat(D, k, D["strong"], y, **kw), sat(D, k, -D["strong"], y, **kw)
        if fs is None or fw is None:
            continue
        out["rows"].append(dict(strong=fs, weak=fw))
    return out


def stack(R, key, minsnr=5.0):
    """noise-weighted mean normalised profile, its standard error, and the weighted wing excesses with errors"""
    q = [r[key] for r in R["rows"] if r[key]["snr"] >= minsnr]
    if not q:
        return None
    P = np.array([x["prof"] for x in q]); wt = np.array([1 / x["perr"] ** 2 for x in q])[:, None] * np.isfinite(P)
    Pz = np.nan_to_num(P)
    sw = wt.sum(0)
    mean = np.where(sw > 0, (Pz * wt).sum(0) / np.maximum(sw, 1e-30), np.nan)
    neff = np.where(sw > 0, sw ** 2 / np.maximum((wt ** 2).sum(0), 1e-30), 0)
    var = np.where(sw > 0, (wt * (Pz - mean) ** 2).sum(0) / np.maximum(sw, 1e-30), np.nan)
    sem = np.sqrt(np.maximum(var, (1 / np.maximum(sw, 1e-30))) / np.maximum(neff - 1, 1)) * np.where(neff > 1, 1, np.nan)
    out = dict(mean=mean, sem=sem, n=len(q), snr=float(np.median([x["snr"] for x in q])))
    for nm in ("Eout", "Ein"):
        v = np.array([x[nm] for x in q]); e = np.array([x["eE"] for x in q]); ok = np.isfinite(v)
        if ok.sum() == 0:
            out[nm] = (np.nan, np.nan); continue
        ww = 1 / e[ok] ** 2
        m = np.sum(ww * v[ok]) / ww.sum()
        sd = np.sqrt(np.sum(ww * (v[ok] - m) ** 2) / ww.sum() / max(ok.sum() - 1, 1)) if ok.sum() > 1 else np.inf
        out[nm] = (m, max(sd, 1 / np.sqrt(ww.sum())))
    return out


def side_levels(D, lo=2.0, hi=20.0):
    """pedestal level on the strong side over the weak side, at matched |df|, from satellite-free bins of every valid row"""
    gg = np.maximum(D["g"], D["G"])
    rat = []
    for k in np.flatnonzero(D["valid"]):
        y = D["Y"][k]; x = D["df"]
        ok = (np.abs(x) > lo) & (np.abs(x) < hi) & ~D["bad"] & (np.abs(np.abs(x) - D["w"][k]) > 8 * gg[k])
        a = np.abs(x)[ok & (np.sign(x) == D["strong"])]; ya = y[ok & (np.sign(x) == D["strong"])]
        b = np.abs(x)[ok & (np.sign(x) != D["strong"])]; yb = y[ok & (np.sign(x) != D["strong"])]
        if len(a) < 20 or len(b) < 20:
            continue
        o = np.argsort(b)
        yb_at = np.interp(a, b[o], yb[o])
        good = yb_at > 0
        if good.sum() > 10:
            rat.append(np.median(ya[good]) / np.median(yb_at[good]))
    return float(np.median(rat)) if rat else np.nan


if __name__ == "__main__":
    res = {}
    for lab in LABS:
        res[lab] = {}
        for mode in ("raw", "ped"):
            R = analyse(lab, mode)
            st = {key: stack(R, key) for key in ("strong", "weak")}
            hr = [r["strong"]["A"] / r["weak"]["A"] for r in R["rows"] if r["weak"]["A"] > 0]
            res[lab][mode] = dict(n=len(R["rows"]), ratio=float(np.median(hr)) if hr else np.nan,
                                  **{key: ({k: v for k, v in st[key].items() if k in ("n", "snr", "Eout", "Ein")} if st[key] else None)
                                     for key in st})
            s, w = st["strong"], st["weak"]
            print("%-12s %-3s rows %2d | strong n %2d snr %3.0f Eout %+.3f+-%.3f Ein %+.3f+-%.3f | weak n %2d snr %3.0f Eout %+.3f+-%.3f Ein %+.3f+-%.3f | A_s/A_w %.1f"
                  % (lab, mode, len(R["rows"]), *(
                      (s["n"], s["snr"], *s["Eout"], *s["Ein"]) if s else (0, np.nan, np.nan, np.nan, np.nan, np.nan)),
                     *((w["n"], w["snr"], *w["Eout"], *w["Ein"]) if w else (0, np.nan, np.nan, np.nan, np.nan, np.nan)),
                     res[lab][mode]["ratio"]), flush=True)
        D = load(lab)
        res[lab]["pedestal_side_ratio"] = side_levels(D)
        print("   pedestal strong/weak side level ratio %.2f, strong side %+d" % (res[lab]["pedestal_side_ratio"], D["strong"]))
    json.dump(res, open(os.path.join(HERE, "rowdata", "sat_strong_weak.json"), "w"), indent=1, default=float)


def steps(D, skirt_kHz=3.0, a=3.0, b=8.0):
    """per row and satellite: (median level just outside, u in [a,b] gamma) - (median level just inside, u in [-b,-a]
    gamma), over the satellite height; both regions kept beyond the tone skirt (|df| > skirt_kHz, and > 4 Gamma)"""
    out = []
    cut = max(skirt_kHz, 4 * D["G"])
    for k in np.flatnonzero(D["valid"] & (D["w"] > 4 * D["g"])):
        g = max(D["g"][k], 0.6 * D["G"]); w = D["w"][k]; y = D["Y"][k]
        r = {}
        for nm, s in (("strong", D["strong"]), ("weak", -D["strong"])):
            u = s * D["df"] - w
            o = (u > a * g) & (u < b * g) & ~D["bad"]
            i = (u < -a * g) & (u > -b * g) & (np.abs(D["df"]) > cut) & ~D["bad"]
            c = np.abs(u) < 0.3 * g
            if o.sum() < 5 or i.sum() < 5 or c.sum() < 2:
                r[nm] = np.nan; continue
            lo, li = np.median(y[o]), np.median(y[i])
            A = np.mean(y[c]) - 0.5 * (lo + li)
            r[nm] = (lo - li) / A if A > 0 else np.nan
            r[nm + "_h"], r[nm + "_in"], r[nm + "_out"] = A, li, lo
        out.append(dict(drive=D["drive"][k], nd=D["nd"][k], **r))
    return out
