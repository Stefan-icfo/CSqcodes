"""Re-fit the 2-parameter thermal model seeded at the already-known (eta1, eta2) and dump the full
parameter vector, so the per-dataset figure can draw the curve without redoing the seed search."""
import os, csv, json, numpy as np
from scipy.optimize import curve_fit
import kerr_fit as K
from higher_order import shape2, GSAT

prev = {r["ds"]: r for r in csv.DictReader(open(os.path.join(K.HERE, "higher_order.csv")))}
out = {}
for lab, r in prev.items():
    d = [x for x in K.DATASETS if x[0].startswith(lab + " ")][0]
    _, db, bg, ids, th_id, grp, opts = d
    x, spec, drives, x_th, y_th, ts = K.cached(os.path.basename(db)[:-3], db, bg, list(ids), th_id)
    x_th, y_th = K.thermal_override(d[0], x_th, y_th)   # same spectrum the one-parameter fit uses
    Gfix = GSAT[lab]
    th = K.fit_thermal_kerr_cached(d[0], x_th, y_th, G_fix_kHz=Gfix)
    xb, yb = K.th_bin(d[0], x_th, y_th)                # the spectrum that fit was made on
    piv = th["pivot"]
    df = (xb * 1e6 - piv) / 1e3
    y = yb * 1e15
    df0, G, e1, A, fl = th["popt_scaled"]
    m = np.abs(df - df0) < 40 * G
    if m.sum() < 200:
        m = np.ones_like(df, bool)
    # The one-parameter fit boosts the peak region by peak_weight=3; this one did not, so over a
    # +-40*Gamma window the wings outvoted the peak by thousands of points and the quadratic bought
    # wing agreement at the cost of undershooting the maximum.  Use the same weighting, on the scale
    # of the actual line width (the free-Gamma fit) rather than the pinned satellite Gamma.
    Gw = K.fit_thermal_kerr_cached(d[0], x_th, y_th)["Gamma"] / 1e3
    wt = 1.0 + 2.0 * np.exp(-((df[m] - df0) / (2.0 * Gw)) ** 2)
    # The stored (e1, e2) are a good seed only while the spectrum is the one they were fitted to.
    # Where the low-drive average has flipped the skew (#4) that seed is on the wrong side and the
    # optimiser walks to the bound, so also try a seed built from the one-parameter fit's own eta.
    lo = [df0 - 0.3 * abs(df0) - 5 * G, Gfix * 0.999, -50, -50, 0.1 * A, -abs(fl) * 5 - 1]
    hi = [df0 + 0.3 * abs(df0) + 5 * G, Gfix * 1.001, 50, 50, 10 * A, abs(fl) * 5 + 1]
    e1_1p = float(th["popt_scaled"][2])
    best = None
    for s1, s2 in ((float(r["e1"]), float(r["e2"])), (e1_1p, 0.0), (0.5 * e1_1p, 0.25 * e1_1p)):
        try:
            q, _ = curve_fit(shape2, df[m], y[m], sigma=1.0 / wt,
                             p0=np.clip([df0, Gfix, s1, s2, A, fl], lo, hi),
                             bounds=(lo, hi), maxfev=40000)
        except Exception:
            continue
        if min(abs(q[2]), abs(q[3])) > 49.5:          # pinned at the bound: not a fit
            continue
        rss = float(np.sum((wt * (y[m] - shape2(df[m], *q))) ** 2))
        if best is None or rss < best[0]:
            best = (rss, q)
    assert best is not None, "no usable higher-order fit for %s" % d[0]
    p = best[1]
    # f = f0 + K1*n + K2*n^2 : with eps = n*h*f0/(kB*T), the eps and eps^2 terms of the shell
    # centres give K1 = G*eta1*rr and K2 = G*eta2*rr^2, rr = h*f0/(kB*T) = 1/(nbar+1/2)
    T_lo, T_hi = K.temp_range_K(ts)
    rr = K.h * (piv + p[0] * 1e3) / (K.kB * 0.5 * (T_lo + T_hi))
    # K1 must come from the same fit as K2 and the etas.  It used to be read from higher_order.csv,
    # which agreed only while this refit reproduced that fit exactly; with the peak weighting it no
    # longer does, so taking it from the CSV would pair an eta1 from here with a K1 from there.
    K1 = p[1] * 1e3 * p[2] * rr
    K2 = p[1] * 1e3 * p[3] * rr ** 2
    out[d[0]] = dict(pivot=piv, popt2=[float(v) for v in p], popt1=[float(v) for v in th["popt_scaled"]],
                     kth1=float(r["kth1"]), kth2=float(K1), K2=float(K2), dAIC=float(r["dAIC"]))
    print("%-13s eta1=%7.3f eta2=%7.3f  K1=%9.4g  K2=%9.4g Hz/phonon^2"
          % (d[0], p[2], p[3], K1, K2))

json.dump(out, open(os.path.join(K.HERE, "higher_params.json"), "w"), indent=1)
print("wrote higher_params.json")
