# -*- coding: utf-8 -*-
"""Shared loading / FFT autocorrelation for the demodulated time-trace runs.

Two things about the raw layout that the legacy scripts get wrong:
  * each results row holds ONE dependent parameter, so x and y sit in different rows and must be
    read per channel and aligned on time_param (asserted below);
  * a record is ~1 s bursts separated by a 7-sample gap, so ACFs are computed per burst and
    averaged instead of treating the record as uniformly sampled.

What is in these datasets (measured 2026-09-25):
  * x/y come from demod channel 3 (demod_ch = 3 in every acquisition script).  Its filter is an
    order-3 RC cascade with tc = 0.81-1.62 us, i.e. 50-100 kHz wide -- about 200x wider than the
    ~420 Hz line, so it does not shape the ACF at all.  acf_quad_v2.py deconvolves it anyway and
    the fitted Gamma moves by <0.1%.  (Do not read the timeconstant of demods0-2, 2.663 ms; those
    are different channels and are not what was recorded.)
  * the quadrature ACF decays in tau ~ 0.37 ms -> Gamma ~ 420-432 Hz (HWHM), consistent across
    both databases.  The energy ACF gives 296-305 Hz by the same fit; the two do not agree, and
    the ratio tau_E/tau_q is 0.70 rather than the 0.5 an exponential field would give.
  * the ACF is flat-topped at tau = 0 and has a null near 1 ms, so it is not a pure exponential.
    The filter does not explain this (it is far too wide).  Cause still open.
  * a residual oscillation at ~1717 Hz appears in C_E - |C_z|^2 in every run.  1716.61376953125 Hz
    is also the `rate` of demods4-7 in the snapshot (= 109863.28125/64 exactly); the mode-demod
    detuning measured from arg C_z is only a few Hz.  Attribution still open.
  * "backg..." runs (v7 45-72, v3 387-391, v6 301) are backgrounds, and are what the legacy
    autocorr_* scripts point at.  v19 572-577 and v24 (_demodtimetrace) have a flat PSD.
  * v34/1005 (_fidelity20mV2microsintegratiotime) is driven: CE(0)/Cz(0)^2 = 4.3.
"""
import os, sqlite3, datetime, numpy as np
from scipy.optimize import curve_fit

DB_DIR = r"D:\databases CD12_B5_F4"
TEMP_LOG = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..",
                        "minmaxtemp_triton2_CD12_B5_F4.txt")
MAXSAMP = 4000000


def temp_mK(ts):
    d = datetime.datetime.fromtimestamp(ts).strftime("%Y-%m-%d")
    for line in open(TEMP_LOG).readlines()[1:]:
        p = line.split()
        if p[0] == d:
            return 0.5 * (float(p[1]) + float(p[2])) * 1e3
    return float("nan")


def load(db, run, maxsamp=MAXSAMP):
    c = sqlite3.connect("file:%s\%s?mode=ro" % (DB_DIR, db), uri=True)
    T, eid, ts = c.execute("select result_table_name,exp_id,run_timestamp from runs where run_id=?",
                           (run,)).fetchone()
    nm = c.execute("select name from experiments where exp_id=?", (eid,)).fetchone()[0]
    a = {ch: np.array(c.execute("select time_param,%s from '%s' where %s is not null order by id "
                                "limit %d" % (ch, T, ch, maxsamp)).fetchall(), float)
         for ch in ("x", "y")}
    c.close()
    assert np.array_equal(a["x"][:, 0], a["y"][:, 0]), "x/y time bases differ"
    t = a["x"][:, 0]
    dt = float(np.median(np.diff(t)))
    e = np.where(np.diff(t) > 1.5 * dt)[0]
    return dict(db=db, run=run, name=nm, ts=ts, T_mK=temp_mK(ts), dt=dt,
                x=a["x"][:, 1], y=a["y"][:, 1],
                bursts=list(zip(np.r_[0, e + 1], np.r_[e + 1, len(t)])))


def _acf(v, nlag):
    n = 1 << (2 * len(v) - 1).bit_length()
    f = np.fft.fft(v, n)
    return np.fft.ifft(f * np.conj(f))[:nlag] / (len(v) - np.arange(nlag))


def acf_stack(v, bursts, nlag):
    """Per-burst ACF, mean-subtracted within each burst."""
    return np.array([_acf(v[i:j] - v[i:j].mean(), nlag) for i, j in bursts if j - i > 4 * nlag])


def _exp(t, a, s, b):
    return a * np.exp(np.clip(-t / s, -700.0, 700.0)) + b


def _gau(t, a, s, b):
    return a * np.exp(-0.5 * (t / s) ** 2) + b


def fit_shape(lag, c, floor=0.05):
    """Fit exponential and Gaussian to c(lag), lag 0 excluded (detector noise is a delta there)."""
    c0 = c[0]
    m = np.where(c / c0 < floor)[0]
    n = max(int(m[0]) if len(m) else len(c), 20)
    t, y = lag[1:n], c[1:n]
    o = {"npts": n - 1, "tmax": float(t[-1])}
    for k, fn, p0 in (("exp", _exp, (c0, t[-1] / 3.0, 0.0)), ("gauss", _gau, (c0, t[-1] / 2.0, 0.0))):
        try:
            p, _ = curve_fit(fn, t, y, p0=p0, maxfev=20000)
            o[k] = dict(scale=float(abs(p[1])), rms=float(np.std(y - fn(t, *p)) / c0),
                        p=[float(v) for v in p])
        except Exception:
            o[k] = dict(scale=float("nan"), rms=float("inf"), p=None)
    o["best"] = "gauss" if o["gauss"]["rms"] < o["exp"]["rms"] else "exp"
    return o


def fit_exp(lag, c, tmax):
    """Plain exponential + offset over a fixed window 0..tmax (s), lag 0 excluded."""
    m = lag <= tmax
    x, y = lag[m][1:], c[m][1:]
    p, _ = curve_fit(_exp, x, y, p0=(c[0], 0.3 * tmax, 0.0), maxfev=40000)
    return dict(a=float(p[0]), tau=float(abs(p[1])), off=float(p[2]),
                rms=float(np.std(y - _exp(x, *p)) / c[0]), p=[float(v) for v in p],
                n=int(m.sum()), tmax=float(tmax))


def psd(z, dt, seg=1 << 15):
    w = np.hanning(seg)
    P = np.zeros(seg)
    n = len(z) // seg
    for i in range(n):
        P += np.abs(np.fft.fft(z[i * seg:(i + 1) * seg] * w)) ** 2
    P /= n * (w ** 2).sum() / dt
    f = np.fft.fftfreq(seg, dt)
    o = np.argsort(f)
    return f[o], P[o]


def peak_fwhm(f, P, sm=9):
    """Peak position and FWHM above the wideband median, on a lightly smoothed periodogram."""
    S = np.convolve(P, np.ones(sm) / sm, "same")
    b, k = np.median(S), int(np.argmax(S))
    h = 0.5 * (S[k] + b)
    i = k
    while i > 0 and S[i] > h:
        i -= 1
    j = k
    while j < len(S) - 1 and S[j] > h:
        j += 1
    return float(f[k]), float(f[j] - f[i]), float(S[k] / b)


def t_1e(lag, c, ref=1):
    """Model-free 1/e decay time, interpolated; c normalised at index `ref`."""
    y = c / c[ref]
    i = np.argmax(y < np.exp(-1.0))
    if i == 0:
        return float("nan")
    return float(np.interp(np.exp(-1.0), [y[i], y[i - 1]], [lag[i], lag[i - 1]]))


def load_fast(db, run, maxsamp=MAXSAMP):
    """Same as load(), but fetches x and y in ONE table scan instead of two.

    Each results row holds a single dependent parameter, so x and y occupy disjoint row blocks.
    Selecting both columns with a single 'x is not null or y is not null' filter reads the table
    once and the two blocks are separated afterwards -- roughly twice as fast as load(), which
    matters when scanning thousands of runs.
    """
    c = sqlite3.connect("file:%s\%s?mode=ro" % (DB_DIR, db), uri=True)
    T, eid, ts = c.execute("select result_table_name,exp_id,run_timestamp from runs where run_id=?",
                           (run,)).fetchone()
    nm = c.execute("select name from experiments where exp_id=?", (eid,)).fetchone()[0]
    rows = c.execute("select time_param,x,y from '%s' where x is not null or y is not null "
                     "order by id" % T).fetchall()
    c.close()
    a = np.array([(t, -1.0 if xv is None else xv, -1.0 if yv is None else yv,
                   0 if xv is None else 1) for t, xv, yv in rows], float)
    xm = a[:, 3] == 1
    tx, x = a[xm, 0], a[xm, 1]
    ty, y = a[~xm, 0], a[~xm, 2]
    n = min(len(x), len(y), maxsamp)
    tx, x, ty, y = tx[:n], x[:n], ty[:n], y[:n]
    if not np.array_equal(tx, ty):
        raise ValueError("x/y time bases differ for %s run %d" % (db, run))
    dt = float(np.median(np.diff(tx)))
    e = np.where(np.diff(tx) > 1.5 * dt)[0]
    return dict(db=db, run=run, name=nm, ts=ts, T_mK=temp_mK(ts), dt=dt, x=x, y=y,
                bursts=list(zip(np.r_[0, e + 1], np.r_[e + 1, len(tx)])))
