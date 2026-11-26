"""Empirical energy-shell convolution, not an exact dynamic Duffing PSD.

S(f)=A E[L(f-f0-beta*epsilon; gamma)], epsilon~Gamma(shape=2, scale=1).
All frequencies are physical Hz; A is integrated power. Data integrals stay
signed and separate from optional fitted full-area/tail estimates.
"""
from functools import lru_cache
import numpy as np
from scipy.integrate import quad
from scipy.optimize import least_squares
from scipy.special import exp1, roots_genlaguerre


def lorentzian_unit(f_Hz, centre_Hz=0., gamma_Hz=1.):
    if gamma_Hz <= 0:
        raise ValueError('gamma_Hz must be positive (physical-Hz HWHM)')
    x = np.asarray(f_Hz, dtype=float) - centre_Hz
    return gamma_Hz / (np.pi * (x * x + gamma_Hz * gamma_Hz))


def _resolvent_series(z, beta, terms=18):
    value = 1. / z
    term = value.copy()
    for n in range(1, terms + 1):
        term = term * (n + 1) * beta / z
        value = value + term
    return value


def unit_psd(f_Hz, f0_Hz=0., beta_Hz=0., gamma_Hz=1.):
    """Fast analytic convolution using complex E1 and a stable far-tail series.

    Positive beta extends the high-frequency side; negative beta reflects it.
    The beta=0 limit is exactly a unit-area Lorentzian. The analytic evaluator
    is independently checked against adaptive epsilon quadrature below.
    """
    if gamma_Hz <= 0:
        raise ValueError('gamma_Hz must be positive')
    f = np.asarray(f_Hz, dtype=float)
    if beta_Hz == 0:
        return lorentzian_unit(f, f0_Hz, gamma_Hz)
    z = (f - f0_Hz - 1j * gamma_Hz).reshape(-1)
    if abs(beta_Hz) <= gamma_Hz / 40.:
        h = _resolvent_series(z, beta_Hz)
    else:
        q = z / beta_Hz
        far = np.abs(q) > 40.
        h = np.empty_like(z)
        h[far] = _resolvent_series(z[far], beta_Hz)
        near = q[~far]
        h[~far] = -(1. + near * np.exp(-near) * exp1(-near)) / beta_Hz
    result = (h.imag / np.pi).reshape(f.shape)
    return float(result) if f.ndim == 0 else result


def spectrum(f_Hz, area=1., f0_Hz=0., beta_Hz=0., gamma_Hz=1.):
    return area * unit_psd(f_Hz, f0_Hz, beta_Hz, gamma_Hz)


@lru_cache(maxsize=8)
def _laguerre_nodes(n):
    # Generalized Laguerre alpha=1 supplies epsilon*exp(-epsilon) weights.
    return roots_genlaguerre(n, 1)


def laguerre_unit_psd(f_Hz, f0_Hz=0., beta_Hz=0., gamma_Hz=1., nodes=96):
    """Quadrature alternative; check convergence for |beta| much larger than gamma."""
    eps, weights = _laguerre_nodes(int(nodes))
    f = np.asarray(f_Hz, dtype=float)
    x = f[..., None] - f0_Hz - beta_Hz * eps
    return np.sum(weights * gamma_Hz / (np.pi * (x*x + gamma_Hz*gamma_Hz)), axis=-1)


def _epsilon_breaks(centres, beta, gamma, upper=64.):
    if beta == 0:
        return []
    width = gamma / abs(beta)
    points = []
    for value in centres:
        middle = value / beta
        for multiple in [-20., -5., 0., 5., 20.]:
            candidate = middle + multiple * width
            if 0. < candidate < upper:
                points.append(float(candidate))
    return sorted(set(points))


def quadrature_unit_psd(f_Hz, f0_Hz=0., beta_Hz=0., gamma_Hz=1., rtol=2e-10):
    """Adaptive reference integral with breakpoints around narrow epsilon poles."""
    if gamma_Hz <= 0:
        raise ValueError('gamma_Hz must be positive')
    f = np.asarray(f_Hz, dtype=float)
    if beta_Hz == 0:
        return lorentzian_unit(f, f0_Hz, gamma_Hz)
    result = []
    for frequency in f.reshape(-1):
        x = frequency - f0_Hz
        def integrand(eps):
            return eps * np.exp(-eps) * gamma_Hz / (np.pi * ((x-beta_Hz*eps)**2 + gamma_Hz**2))
        value = quad(integrand, 0., 64., points=_epsilon_breaks([x], beta_Hz, gamma_Hz),
                     epsabs=1e-12 / max(gamma_Hz, abs(beta_Hz)), epsrel=rtol, limit=300)[0]
        result.append(value)
    result = np.asarray(result).reshape(f.shape)
    return float(result) if f.ndim == 0 else result


def _lorentzian_fraction(lo, hi, centre, gamma):
    if np.isfinite(lo) and np.isfinite(hi):
        # atan2 avoids subtracting almost equal far-tail arctangents.
        return np.arctan2((hi-lo)*gamma, gamma*gamma+(lo-centre)*(hi-centre)) / np.pi
    return (np.arctan((hi-centre)/gamma) - np.arctan((lo-centre)/gamma)) / np.pi


def band_fraction(lo_Hz, hi_Hz, f0_Hz=0., beta_Hz=0., gamma_Hz=1., rtol=2e-10):
    """Exact component-CDF average, numerically integrated in epsilon.

    This assesses missing tails without fitting or altering a measured integral.
    The epsilon cutoff64 omits less than1.1e-26 of the normalized shell weight.
    """
    if gamma_Hz <= 0 or not lo_Hz < hi_Hz:
        raise ValueError('Need gamma>0 and lo<hi')
    if np.isneginf(lo_Hz) and np.isposinf(hi_Hz):
        return 1.
    if beta_Hz == 0:
        return float(_lorentzian_fraction(lo_Hz, hi_Hz, f0_Hz, gamma_Hz))
    def integrand(eps):
        fraction = _lorentzian_fraction(lo_Hz, hi_Hz, f0_Hz+beta_Hz*eps, gamma_Hz)
        return eps * np.exp(-eps) * fraction
    centres = [x-f0_Hz for x in [lo_Hz, hi_Hz] if np.isfinite(x)]
    return float(quad(integrand, 0., 64., points=_epsilon_breaks(centres, beta_Hz, gamma_Hz),
                      epsabs=1e-11, epsrel=rtol, limit=300)[0])


def field_acf(t_s, f0_Hz=0., beta_Hz=0., gamma_Hz=1., area=1.):
    """C(t)=integral S(f) exp(+i2pi*f*t)df; exact Fourier transform of this PSD.

    This transform does not establish the dynamics of epsilon(t), intrinsic
    damping, Gaussian joint statistics, or an energy-ACF prediction.
    """
    if gamma_Hz <= 0:
        raise ValueError('gamma_Hz must be positive')
    t = np.asarray(t_s, dtype=float)
    return area * np.exp(2j*np.pi*f0_Hz*t - 2*np.pi*gamma_Hz*np.abs(t)) / (1.-2j*np.pi*beta_Hz*t)**2


def gaussian_energy_reference(t_s, beta_Hz=0., gamma_Hz=1.):
    """Raw <E(t)E(t+tau)>/<E>^2 benchmark ONLY for a circular zero-mean Gaussian field."""
    return 1. + np.abs(field_acf(t_s, beta_Hz=beta_Hz, gamma_Hz=gamma_Hz))**2


def signed_data_integral(f_Hz, psd, background=0., bounds_Hz=None, mask=None):
    """Measured finite-band integral, retaining signed residuals and every row.

    Masked cells are omitted, not bridged/interpolated or model-filled. Report
    their width separately. No model tails or positive-area selection is used.
    """
    f = np.asarray(f_Hz, dtype=float)
    y = np.atleast_2d(np.asarray(psd, dtype=float))
    if f.ndim != 1 or len(f) < 2 or y.shape[-1] != len(f) or np.any(np.diff(f) <= 0):
        raise ValueError('Expected increasing frequencies and matching PSD rows')
    edges = np.r_[f[0], .5*(f[:-1]+f[1:]), f[-1]]
    lo, hi = (f[0], f[-1]) if bounds_Hz is None else bounds_Hz
    weights = np.maximum(0., np.minimum(edges[1:], hi) - np.maximum(edges[:-1], lo))
    keep = np.ones(len(f), dtype=bool) if mask is None else np.asarray(mask, dtype=bool)
    residual = y - np.asarray(background, dtype=float)
    valid = np.isfinite(residual) & keep
    integrals = np.sum(np.where(valid, residual, 0.) * weights, axis=1)
    sd = float(integrals.std(ddof=1)) if len(integrals) > 1 else None
    return dict(mean_area=float(integrals.mean()), slice_areas=integrals.tolist(),
                slice_SD=sd, mean_SEM=None if sd is None else sd/np.sqrt(len(integrals)),
                bounds_Hz=[float(lo), float(hi)], supplied_rows=len(y),
                integrated_width_Hz=(valid*weights).sum(axis=1).tolist(),
                omitted_width_Hz=((~valid)*weights).sum(axis=1).tolist(),
                negative_residual_bins=int(np.count_nonzero((residual < 0) & valid)),
                method='Signed measured residual integral; no fitted model or tail correction')


def fit_asymmetric(f_Hz, residual_psd, sigma_psd=None, mask=None,
                   centre_hint_Hz=None, gamma_hint_Hz=None,
                   beta_bounds_Hz=None, gamma_bounds_Hz=None, max_points=1200):
    """Optional line-shape fit to independently background-subtracted data.

    The fitted full area is secondary to signed_data_integral. Fit parameters
    are A, mu=f0+2beta (mean of the RESONANCE-CENTRE distribution), gamma, beta.
    The Lorentzian mixture itself has Cauchy tails and no ordinary first moment.
    sigma_psd is the uncertainty of the supplied mean; covariance is nominal.
    """
    f = np.asarray(f_Hz, dtype=float)
    rows = np.atleast_2d(np.asarray(residual_psd, dtype=float))
    if f.ndim != 1 or rows.shape[1] != len(f) or np.any(np.diff(f) <= 0):
        raise ValueError('Expected increasing frequency and matching residual rows')
    y = np.nanmean(rows, axis=0)
    use = np.isfinite(f) & np.isfinite(y)
    if mask is not None:
        use &= np.asarray(mask, dtype=bool)
    sigma = np.ones(len(f)) if sigma_psd is None else np.broadcast_to(np.asarray(sigma_psd), f.shape)
    use &= np.isfinite(sigma) & (sigma > 0)
    if np.count_nonzero(use) < 20:
        raise ValueError('Need at least20 valid fit points')
    indices = np.flatnonzero(use)
    step = max(1, int(np.ceil(len(indices)/max_points)))
    indices = indices[::step]
    x, yy = f[indices], y[indices]
    span = float(x[-1]-x[0]); df = float(np.median(np.diff(f)))
    scale = max(float(np.percentile(np.abs(yy), 75)), np.finfo(float).tiny)
    area_scale = scale*span
    weights = np.ones(len(x)) if sigma_psd is None else sigma[indices]/scale
    centre = float(x[np.argmax(yy)]) if centre_hint_Hz is None else float(centre_hint_Hz)
    centre = float(np.clip(centre, x[0], x[-1]))
    gamma_min, gamma_max = gamma_bounds_Hz or (.5*df, .5*span)
    beta_min, beta_max = beta_bounds_Hz or (-.4*span, .4*span)
    gamma_seed = float(gamma_hint_Hz or span/30.)
    gamma_seed = float(np.clip(gamma_seed, 1.01*gamma_min, .99*gamma_max))
    measured_area = float(np.trapz(y[use], f[use]))
    # This positive seed does not clip any measured residual or slice area.
    area_seed = max(measured_area/area_scale, .05)
    lower = [0., x[0]-.25*span, gamma_min, beta_min]
    upper = [1e4, x[-1]+.25*span, gamma_max, beta_max]
    def residual(q):
        a, mu, gamma, beta = q
        model = a*span*unit_psd(x, mu-2*beta, beta, gamma)
        return (model-yy/scale)/weights
    attempts = []
    for width in [gamma_seed, min(.95*gamma_max, 2.*gamma_seed)]:
        for beta in [0., -.8*gamma_seed, .8*gamma_seed]:
            beta = float(np.clip(beta, beta_min+1e-9, beta_max-1e-9))
            mu_seed = float(np.clip(centre+beta, lower[1]+1e-9, upper[1]-1e-9))
            opt = least_squares(residual, [area_seed, mu_seed, width, beta],
                                bounds=(lower, upper), x_scale=[1., span/8., gamma_seed, gamma_seed],
                                max_nfev=700, ftol=1e-8, xtol=1e-8, gtol=1e-8)
            attempts.append((float(np.sum(residual(opt.x)**2)), opt))
    score, best = min(attempts, key=lambda item: item[0])
    a, mu, gamma, beta = best.x
    covariance = np.linalg.pinv(best.jac.T@best.jac, rcond=1e-12)
    if sigma_psd is None:
        covariance *= score/max(1, len(x)-4)
    transform = np.diag([area_scale, 1., 1., 1.])
    covariance = transform@covariance@transform
    errors = np.sqrt(np.maximum(np.diag(covariance), 0.))
    area = float(a*area_scale); f0 = float(mu-2*beta)
    fraction = band_fraction(float(f[0]), float(f[-1]), f0, float(beta), float(gamma))
    flags = []
    if not best.success:
        flags.append('solver did not converge')
    if np.any(best.active_mask):
        flags.append('one or more fit parameters at bounds')
    if abs(beta) < .3*gamma:
        flags.append('weak asymmetry: beta sign and f0 are not well identified near the Lorentzian limit')
    if gamma < 2*np.median(np.diff(x)):
        flags.append('component linewidth is sampled by fewer than2 fit points per HWHM')
    if fraction < .9:
        flags.append('over10percent fitted area lies outside measured band; tail correction is model dependent')
    if area < 2*errors[0]:
        flags.append('model area not resolved by nominal covariance')
    return dict(area=area, f0_Hz=f0, beta_Hz=float(beta), gamma_HWHM_Hz=float(gamma),
                centre_distribution_mean_Hz=float(mu), measured_band_fraction=fraction,
                model_area_in_measured_band=area*fraction, nominal_area_error=float(errors[0]),
                nominal_gamma_error_Hz=float(errors[2]), nominal_beta_error_Hz=float(errors[3]),
                covariance_A_mu_gamma_beta=covariance.tolist(), residual_sum_squares=score,
                fit_points=len(x), flags=flags,
                interpretation='Empirical/quasistatic energy-shell line shape; not proof of Duffing dynamics or intrinsic damping',
                error_note='Shared background, compression, finite-band and calibration uncertainty require separate run/block bootstrap')
