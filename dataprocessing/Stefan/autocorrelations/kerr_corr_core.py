# -*- coding: utf-8 -*-
"""Energy-frequency correlation: a model-free Kerr test on undriven quadrature traces z = x + iy.

X(tau) = Im<z*(t) z(t+tau) E> minus its Gaussian (Isserlis) part, E = |z|^2 at t and at t+tau (averaged).
X is a fourth-order cumulant: zero for any Gaussian process, so additive detector noise drops out exactly.
Kerr mode dz = (-G_i + iK'|z|^2) z dt + noise, plus any white dephasing (line HWHM G_L >= G_i), first order in K':
    X/eps^2 = (K'eps/G_i) e^{-G_L tau} (1 - e^{-2 G_i tau})        initial slope 2 K' eps^3 whatever G_i
eps = mode energy, K'eps = 2 pi K (nbar+1/2), K in Hz/phonon. Frequency noise that ignores E gives X = 0.
For any such dephasing or slow wandering (field ACF g1 = D(tau) e^{-G_i tau}) the same holds with the measured g1:
    X/eps^2 = (K(nbar+1/2)/G_i) |g1(tau)| (1 - e^{-4 pi G_i tau})          (G_i, G_L in Hz)
"""
import numpy as np
from scipy.optimize import curve_fit
from scipy.special import erfc
from scipy.signal import lfilter

EB = np.linspace(0, 4, 17)                      # E/<E> bins for <f | E>
h, kB = 6.62607015e-34, 1.380649e-23


def nhalf(f0, T_mK):
    return 1 / np.expm1(h * f0 / (kB * T_mK * 1e-3)) + 0.5


def xc(a, b, nl):
    n = 1 << (2 * len(a) - 1).bit_length()
    return np.fft.ifft(np.conj(np.fft.fft(a, n)) * np.fft.fft(b, n))[:nl] / (len(a) - np.arange(nl))


def psd(z, dt, seg):
    w = np.hanning(seg)
    n = len(z) // seg
    P = sum(np.abs(np.fft.fft(z[i * seg:(i + 1) * seg] * w)) ** 2 for i in range(n)) * dt / (n * (w ** 2).sum())
    f = np.fft.fftfreq(seg, dt)
    o = np.argsort(f)
    return f[o], P[o]


def lor(f, a, f0, g, b): return a / (1 + ((f - f0) / g) ** 2) + b


def linefit(f, P, f0, g, win):
    """Lorentzian + flat floor within +-win of f0, PSD normalised to its floor; returns a, f0, g, b (V^2/Hz)."""
    m = np.abs(f - f0) < win
    b = np.median(P[m & (np.abs(f - f0) > 0.7 * win)])
    p, _ = curve_fit(lor, f[m], P[m] / b, p0=(max(P[m].max() / b - 1, 0.1), f0, g, 1.0), maxfev=20000,
                     bounds=([0, f0 - win / 2, g / 5, 0], [1e4, f0 + win / 2, g * 5, 10]))
    return p[0] * b, p[1], p[2], p[3] * b


def band(z, dt, fc, sig):
    Z = np.fft.fft((z - z.mean()) * np.exp(-2j * np.pi * fc * np.arange(len(z)) * dt))
    return np.fft.ifft(Z * np.exp(-0.5 * (np.fft.fftfreq(len(z), dt) / sig) ** 2))


def eps_band(a, g, sig):
    """Lorentzian power (peak a, HWHM g) passed by the power filter exp(-(f/sig)^2) centred on the line."""
    return a * np.pi * g * np.exp((g / sig) ** 2) * erfc(g / sig)


def stats(z, dt, nl, m0):
    E = np.abs(z) ** 2
    a = z * E
    C, D = xc(z, z, nl), xc(np.conj(z), z, nl)
    X = 0.5 * (xc(a, z, nl) + xc(z, a, nl)) - 2 * C[0].real * C - 0.5 * (np.conj(D[0]) * D + np.conj(D) * D[0])
    w = np.angle(np.conj(z[:-m0]) * z[m0:]) / (2 * np.pi * m0 * dt)
    i = np.digitize(0.5 * (E[:-m0] + E[m0:]) / E.mean(), EB) - 1
    k = (i >= 0) & (i < len(EB) - 1)
    return dict(X=X, C=C, E=E.mean(), n=np.bincount(i[k], minlength=len(EB) - 1),
                s=np.bincount(i[k], w[k], minlength=len(EB) - 1))


def tmpl(tau, gl, gi):
    """X/eps^2 per unit K(nbar+1/2) (Hz); gl, gi HWHM in Hz."""
    return np.exp(-2 * np.pi * gl * tau) * (1 - np.exp(-4 * np.pi * gi * tau)) / gi


def tmpl2(tau, g1, gi):
    """X/eps^2 per unit K(nbar+1/2) (Hz) with the measured |g1|; gi in Hz."""
    return g1 * (1 - np.exp(-4 * np.pi * gi * tau)) / gi


def kfit(tau, x, gl, gi, tmax):
    """Least-squares amplitude K(nbar+1/2) (Hz) of the template on 0 < tau <= tmax."""
    m = (tau > 0) & (tau <= tmax)
    t = tmpl(tau[m], gl, gi)
    return float(np.sum(x[m] * t) / np.sum(t * t))


def simulate(nb, L, dt, gi, gphi, Kn, fc, noise, tc=0.0, sub=4, rng=None, wander=None):
    """nb traces of L samples: OU mode (HWHM gi, <|z|^2> = 1) times e^{i K' int E dt} (exact for the Kerr OU),
    white dephasing gphi (HWHM), line at fc; white detector noise of variance `noise` per sample; optional
    first-order demod filter tc on both; wander = (rms Hz, correlation time s): OU frequency noise.
    Kn = K(nbar+1/2) in Hz. Simulated at dt/sub, decimated. Returns (mode, noise) separately."""
    rng = rng or np.random.default_rng()
    hh, n = dt / sub, L * sub
    cn = lambda: (rng.normal(size=(nb, n)) + 1j * rng.normal(size=(nb, n))) / np.sqrt(2)
    r = np.exp(-2 * np.pi * gi * hh)
    y = lfilter([np.sqrt(1 - r * r)], [1, -r], cn(), axis=1)
    y = y * np.exp(1j * (2 * np.pi * Kn * hh * np.cumsum(np.abs(y) ** 2, axis=1)
                         + np.cumsum(rng.normal(size=(nb, n)) * np.sqrt(4 * np.pi * gphi * hh), axis=1)
                         + 2 * np.pi * fc * hh * np.arange(n)))
    if wander:
        q = np.exp(-hh / wander[1])
        u = rng.normal(size=(nb, n)) * wander[0] * np.sqrt(1 - q * q)
        u[:, 0] = rng.normal(size=nb) * wander[0]
        y = y * np.exp(2j * np.pi * hh * np.cumsum(lfilter([1], [1, -q], u, axis=1), axis=1))
    w = np.sqrt(noise * sub) * cn()
    if tc:
        q = np.exp(-hh / tc)
        y, w = (lfilter([1 - q], [1, -q], v, axis=1) for v in (y, w))
    return y[:, ::sub], w[:, ::sub]
