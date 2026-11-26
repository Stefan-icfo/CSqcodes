"""delta_omega uncertainty of the satellite inversion, per dataset, and the error bars it puts on K+ and K-.
(1) definition: the thermal fit's zero-amplitude f0 against the peak of the thermal spectrum (which one the drive is
referred to); (2) wandering: the mode line row by row in the low-drive part of the ladder, before the satellites lock to
the drive.  Both propagate through u+- = (2dw +- sqrt(dw^2 + 3 w_j^2))/3, K = u/n_d, averaged over the rows setting K."""
import os, re, csv, json, numpy as np
import kerr_fit as KF

HERE = KF.HERE


def rows(lab):
    L = open(os.path.join(HERE, "rowdata", "rows_%s.csv" % lab.replace(" ", "_"))).read().splitlines()
    dw = float(re.search(r"dw=([-\d.]+) kHz", L[0]).group(1))
    R = list(csv.DictReader(L[1:]))
    return dw, R


def Kpm(dw, wj, nd):
    r = np.sqrt(dw ** 2 + 3 * wj ** 2)
    return np.mean((2 * dw + r) / 3 / nd) * 1e3, np.mean((2 * dw - r) / 3 / nd) * 1e3


def low_rows(lab, d, opts, peak, G, tracked, x_th, y_th):
    """shift of the mode line (kHz) in each ladder row below the tracked range, from fitting a*T(df - s) + b, T the thermal
    spectrum itself, over a window around the thermal peak with the drive tone (+-1 kHz) and fixed lines masked"""
    x, spec, drives, _, _, ts = KF.cached(os.path.basename(d[1])[:-3], d[1], d[2], list(d[3]), d[4])
    fF, _ = KF.find_tone(x, spec)
    from scipy.ndimage import median_filter
    df = (x - fF) * 1e3
    dbin = abs(df[1] - df[0])
    nm = max(3, int(round(max(G, 0.3) / 2 / dbin)) | 1)          # median filter: removes lines narrower than ~G/2
    bad = np.abs(df) < 1.0                                        # the drive tone and its skirt
    for a, b in opts.get("excl_kHz", []):
        bad |= (df >= a) & (df <= b)
    pk0 = (peak - fF) * 1e3
    W = max(5 * G, 5.0)
    win = (np.abs(df - pk0) < 1.6 * W) & ~bad
    far = (np.abs(df - pk0) > max(10 * G, 10.0)) & ~bad
    dt = (x_th - fF) * 1e3
    T = np.convolve(y_th, np.ones(5) / 5, "same")
    T = (T - np.median(T)) / (T.max() - np.median(T))
    S = np.arange(-W, W + dbin / 2, dbin / 2)
    out, img = [], []
    dmin = min(tracked) if tracked else np.inf
    for k in np.argsort(drives):
        if drives[k] >= dmin:
            break
        r = median_filter(spec[k] * 1e15, nm)
        noise = 1.4826 * np.median(np.abs(r[far] - np.median(r[far]))) + 1e-12
        img.append((drives[k], r - np.median(r[far])))
        rw, xw = r[win], df[win]
        best = (np.inf, 0, 0)
        for s in S:
            A = np.c_[np.interp(xw - s, dt, T), np.ones(len(xw))]
            c, res, *_ = np.linalg.lstsq(A, rw, rcond=None)
            q = np.sum((A @ c - rw) ** 2)
            if c[0] > 0 and q < best[0]:
                best = (q, s, c[0])
        if best[2] > 8 * noise and abs(best[1]) < W - dbin:      # line found, not at the edge of the scan
            out.append((drives[k], pk0 + best[1]))
    return np.array(out), fF, df, img


if __name__ == "__main__":
    S = {r["label"]: r for r in csv.DictReader(open(os.path.join(HERE, "kerr_summary.csv")))}
    res = {}
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, AX = plt.subplots(3, 3, figsize=(15, 12)); AX = iter(AX.ravel())
    for d in KF.DATASETS:
        lab, opts = d[0], d[6]
        if lab not in S:
            continue
        dw0, R = rows(lab)
        use = [r for r in R if r["in_K_mean"] in ("1", "1.0", "True")]
        wj = np.array([float(r["wsat_kHz"]) for r in use]); nd = np.array([float(r["n_d"]) for r in use])
        x, spec, drives, x_th, y_th, ts = KF.cached(os.path.basename(d[1])[:-3], d[1], d[2], list(d[3]), d[4])
        x_th, y_th = KF.thermal_override(lab, x_th, y_th)
        sm = np.convolve(y_th, np.ones(15) / 15, "same")
        peak = x_th[np.argmax(sm)]
        G = float(S[lab]["Gamma_kHz"])
        fF = float(S[lab]["fF_MHz"]); f0 = float(S[lab]["f0_MHz"])
        lo, _, df, img = low_rows(lab, d, opts, peak, G, [float(r["drive_uV"]) for r in R], x_th, y_th)
        print("   low rows (kHz from drive):", np.round(lo[:, 1], 1) if len(lo) else "none")
        a = next(AX); pk0 = (peak - fF) * 1e3; w = np.abs(df - pk0) < 1.6 * max(5 * G, 5.0)
        if img:
            Z = np.array([z[w] / max(z[w].max(), 1e-12) for _, z in img])
            a.pcolormesh(df[w], np.arange(len(img)), Z, shading="nearest", cmap="magma", vmin=0, vmax=1)
            dv = [v for v, _ in img]
            if len(lo):
                a.plot(lo[:, 1], [dv.index(v) for v in lo[:, 0]], "c+", ms=9, mew=1.5)
        a.axvline(pk0, color="w", ls="--", lw=1); a.axvline(0, color="lime", lw=0.8)
        a.set(title="#%s: %d low rows, %d found" % (lab, len(img), len(lo)), xlabel="f - f_drive (kHz)", ylabel="row (by drive)")
        dw_peak = (fF - peak) * 1e3
        s_def = abs(dw0 - dw_peak)
        p = lo[:, 1] if len(lo) else np.array([np.nan])
        s_w = 1.4826 * np.median(np.abs(p - np.median(p))) if len(lo) >= 4 else (np.std(p, ddof=1) if len(lo) >= 2 else np.nan)
        off = float(np.median(p) - pk0)                               # low-drive line against the thermal reference
        s2 = np.hypot(s_def, np.nan_to_num(s_w))
        s3 = np.hypot(s2, abs(np.nan_to_num(off)))
        K0 = Kpm(dw0, wj, nd)
        res[lab] = dict(dw=dw0, dw_peak=dw_peak, s_def=s_def, n_low=len(lo), s_wander=float(s_w), low_offset=off, s2=s2, s3=s3,
                        Kp=K0[0], Km=K0[1], rows=len(use), K_unc=float(S[lab]["K_unc_hz"]))
        for n, s in (("2", s2), ("3", s3)):
            for e, sg in (("lo", -1), ("hi", 1)):
                res[lab]["Kp_" + n + e], res[lab]["Km_" + n + e] = Kpm(dw0 + sg * s, wj, nd)
        r = res[lab]
        print("%-12s dw %+6.2f | def %.2f wander %.2f (%d rows) offset %+.2f -> s2 %.2f s3 %.2f | K+ %.1f [%.1f..%.1f] [%.1f..%.1f]  "
              "K- %.1f [%.1f..%.1f] [%.1f..%.1f]" % (lab, dw0, s_def, s_w, len(lo), off, s2, s3, r["Kp"], r["Kp_2lo"], r["Kp_2hi"],
                                                    r["Kp_3lo"], r["Kp_3hi"], r["Km"], r["Km_2lo"], r["Km_2hi"], r["Km_3lo"], r["Km_3hi"]), flush=True)
    fig.tight_layout(); fig.savefig(os.path.join(KF.FIGS, "sat_dw_lowrows.png"), dpi=100)
    json.dump(res, open(os.path.join(HERE, "rowdata", "sat_dw.json"), "w"), indent=1)
