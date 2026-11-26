# -*- coding: utf-8 -*-
"""Lock-in filter, read from the QCoDeS snapshot and folded into the ACF model.

Which demod: takedemodtimetrace_long.py (the autocorr_* / backgautocorr_* runs) uses
demod_ch = 4; takedemodtimetrace.py (the _demodtimetrace runs) uses demod_ch = 3.  Set DEMOD_CH
to match the run family.  CAUTION: these scripts only call enable(True) -- they never set the
demod rate or timeconstant, so those were set by hand in LabOne and the snapshot can be stale.
For the autocorr runs the snapshot gives demods4 rate = 1716.6 Hz while the data is actually
sampled at 109863 Hz, so its filter numbers should not be trusted without checking.  The Zurich demodulator
is a cascade of `order` RC stages of time constant `tc`:

    |H(f)|^2 = 1 / (1 + (2 pi f tc)^2)^order

Measured PSD = |H|^2 * S_mode, so the measured ACF is the transform of the product; the model
below therefore builds S_mode * |H|^2 on the sampled frequency grid and transforms it, rather
than multiplying ACFs (which would be wrong -- a product in f is a convolution in tau).
"""
import sqlite3, json, numpy as np

DEMOD_CH = 4


def demod_settings(db_dir, db, run, ch=DEMOD_CH):
    c = sqlite3.connect("file:%s\%s?mode=ro" % (db_dir, db), uri=True)
    s = c.execute("select snapshot from runs where run_id=?", (run,)).fetchone()[0]
    c.close()
    j = json.loads(s)

    def find(o):
        if isinstance(o, dict):
            if "parameters" in o and isinstance(o["parameters"], dict) \
                    and "timeconstant" in o["parameters"]:
                yield o
            for v in o.values():
                yield from find(v)
        elif isinstance(o, list):
            for v in o:
                yield from find(v)

    key = "demods%d" % ch
    for path, node in _named(j):
        if path.endswith(key):
            p = node.get("parameters", {})
            g = lambda k: p.get(k, {}).get("value")
            return dict(ch=ch, tc=g("timeconstant"), order=int(g("order")),
                        sinc=int(g("sinc")), rate=g("rate"), freq=g("freq"),
                        enable=g("enable"))
    raise KeyError("demods%d not found in snapshot" % ch)


def _named(o, path=""):
    if isinstance(o, dict):
        yield path, o
        for k, v in o.items():
            yield from _named(v, path + "/" + str(k))
    elif isinstance(o, list):
        for i, v in enumerate(o):
            yield from _named(v, path + "/%d" % i)


def bw_3db(tc, order):
    """Noise-equivalent -3 dB bandwidth of an order-n RC cascade (Hz)."""
    return np.sqrt(2.0 ** (1.0 / order) - 1.0) / (2 * np.pi * tc)


def model_acf(nlag, dt, gamma, tc, order, npt=1 << 16):
    """ACF of a Lorentzian of HWHM `gamma` seen through the demod filter, at lags k*dt."""
    f = np.fft.fftfreq(npt, dt)
    S = (gamma / np.pi) / (f ** 2 + gamma ** 2)
    if tc and order:
        S = S / (1.0 + (2 * np.pi * f * tc) ** 2) ** order
    a = np.fft.ifft(S).real
    return a[:nlag] / a[0]


def fit_gamma(lag, c, tmax, dt, tc, order, glo=1.0, ghi=1e5):
    """Fit A*model(Gamma) + c0 to the measured ACF; Gamma by golden search, A and c0 linear."""
    m = lag <= tmax
    x, y = lag[m][1:], c[m][1:]
    n = int(m.sum())
    k = np.arange(1, n)

    def resid(g):
        mod = model_acf(n, dt, g, tc, order)[1:]
        M = np.vstack([mod, np.ones_like(mod)]).T
        p, _, _, _ = np.linalg.lstsq(M, y, rcond=None)
        return float(np.sqrt(np.mean((y - M.dot(p)) ** 2))), p

    lo, hi = np.log(glo), np.log(ghi)
    phi = (np.sqrt(5) - 1) / 2
    a, b = hi - phi * (hi - lo), lo + phi * (hi - lo)
    fa, fb = resid(np.exp(a))[0], resid(np.exp(b))[0]
    for _ in range(60):
        if fa < fb:
            hi, b, fb = b, a, fa
            a = hi - phi * (hi - lo)
            fa = resid(np.exp(a))[0]
        else:
            lo, a, fa = a, b, fb
            b = lo + phi * (hi - lo)
            fb = resid(np.exp(b))[0]
    g = float(np.exp(0.5 * (lo + hi)))
    r, p = resid(g)
    return dict(gamma=g, amp=float(p[0]), off=float(p[1]), rms=float(r / c[0]),
                n=n, tmax=float(tmax))
