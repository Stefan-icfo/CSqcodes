# -*- coding: utf-8 -*-
"""Is the stored x/y a LINEAR INTERPOLATION of a 1716.6 Sa/s demodulator stream?

For the autocorr_* / backgautocorr_* runs, x/y come from demod 4, whose snapshot rate is
1716.61376953125 Sa/s, while the DAQ module grids at 109863.28 Sa/s (64x) in grid mode 2 = linear
interpolation.  If so, the data is piecewise linear: the second difference
d2[i] = x[i+1] - 2x[i] + x[i-1] vanishes except next to a knot, i.e. at ~2 samples in every 64,
with a period of exactly 64 samples.  (An earlier test assumed knots at phase 0 and so could not
see this.)

Consequence if true: white noise at the knots gives an ACF equal to the cubic B-spline B3(tau/T),
T = 1/1716.6 s, with no free parameter, and E = x^2+y^2 is modulated at the knot rate, which puts
a 1716.6 Hz ripple into C_E.  The real information is then only at the knots: the decimated
series at the true 1716.6 Sa/s.
"""
import numpy as np
import acf_core as A
import acf_filter as F

RUNS = [("CD12_B5_F4v7.db", 45), ("CD12_B5_F4v3.db", 380), ("CD12_B5_F4v3.db", 391),
        ("CD12_B5_F4v30_14_11_25.db", 113)]


def b3(u):
    u = np.abs(u)
    return np.where(u < 1, 2 / 3 - u ** 2 + u ** 3 / 2, np.where(u < 2, (2 - u) ** 3 / 6, 0.0))


for db, run in RUNS:
    d = A.load_fast(db, run, maxsamp=1200000)
    x = d["x"]
    i0, i1 = d["bursts"][0]
    xb = x[i0:i1]
    d2 = np.abs(xb[2:] - 2 * xb[1:-1] + xb[:-2])
    scale = np.percentile(d2, 99)
    small = np.mean(d2 < 1e-4 * scale)
    big = np.flatnonzero(d2 > 1e-2 * scale) + 1
    per = np.diff(big)
    try:
        s4 = F.demod_settings(A.DB_DIR, db, run, ch=4)
        rate4 = s4["rate"]
    except Exception:
        rate4 = float("nan")
    print("\n== %s run %d   dt=%.4g us  grid %.1f Sa/s   demod4 rate %.2f Sa/s  ratio %.2f"
          % (db, run, d["dt"] * 1e6, 1 / d["dt"], rate4, (1 / d["dt"]) / rate4))
    print("   second difference ~0 at %.1f%% of samples (piecewise-linear 64x would give %.1f%%)"
          % (100 * small, 100 * (1 - 2 / 64.0)))
    if len(per) > 10:
        vals, cnt = np.unique(per, return_counts=True)
        top = sorted(zip(cnt, vals), reverse=True)[:4]
        print("   spacing of the kinks (samples): " + ", ".join("%d (x%d)" % (v, c) for c, v in top))
    if small > 0.5 and np.isfinite(rate4):
        T = 1 / rate4
        Cz = A.acf_stack(d["x"] + 1j * d["y"], d["bursts"], 3000).mean(0).real
        lag = np.arange(3000) * d["dt"]
        g = Cz / Cz[1] * b3(lag[1] / T) / b3(0)
        pred = b3(lag / T) / b3(0)
        m = lag < 2.2 * T
        print("   Re C_z vs cubic B-spline B3(tau/T), T = 1/%.2f s, NO free parameter: "
              "max |diff| = %.4f over 0..%.2f ms" % (rate4, np.max(np.abs(g[m] - pred[m])),
                                                    2.2 * T * 1e3))
        k = int(round(T / d["dt"]))
        best, ph = None, 0
        for p in range(k):
            xs = d["x"][i0 + p:i1:k]
            dd = np.abs(xs[2:] - 2 * xs[1:-1] + xs[:-2]).mean()
            if best is None or dd > best:
                best, ph = dd, p
        print("   knot phase within the burst: %d of %d samples" % (ph, k))
