"""Low-SNR thermal estimators; inputs use physical Hz and power/Hz.

All supplied acquisition-valid slices enter the pooled estimate. Covariance
errors assume independent periodogram bins; run/block bootstrap is preferable.
Signed fixed-shape estimates are diagnostics, not positivity-constrained spectra.
"""
import numpy as np
from scipy.ndimage import gaussian_filter1d, median_filter
from scipy.optimize import least_squares


def lorentzian(f_Hz, amplitude, centre, gamma, floor=0.):
    return floor + amplitude / (1. + ((np.asarray(f_Hz) - centre) / gamma) ** 2)


def filter_power(f_Hz, tau_s=None, order=3, corner_Hz=None):
    if corner_Hz is None:
        if not tau_s or tau_s <= 0:
            return np.ones_like(np.asarray(f_Hz), dtype=float)
        corner_Hz = 1. / (2. * np.pi * tau_s)
    return (1. + (np.asarray(f_Hz) / corner_Hz) ** 2) ** (-order)


def background(f_Hz, params, order=3):
    b, corner, c = params
    return c + b * filter_power(f_Hz, order=order, corner_Hz=corner)


def model_psd(f_Hz, fit, include_background=True):
    result = lorentzian(f_Hz, fit['amplitude_W_Hz'], fit['centre_Hz'],
                        fit['gamma_HWHM_Hz'])
    if include_background:
        result = result + background(f_Hz, fit['background_params'],
                                     fit.get('background_order', 3))
    return result


def _arrays(f_Hz, psd):
    f = np.asarray(f_Hz, dtype=float)
    y = np.atleast_2d(np.asarray(psd, dtype=float))
    if f.ndim != 1 or y.shape[1] != len(f) or len(f) < 12:
        raise ValueError('Expected at least 12 increasing frequencies and matching PSD rows')
    if not np.all(np.isfinite(f)) or np.any(np.diff(f) <= 0):
        raise ValueError('Frequency axis must be finite and strictly increasing')
    valid = np.isfinite(y) & (y >= 0)
    n = valid.sum(axis=0)
    mean = np.divide(np.where(valid, y, 0.).sum(axis=0), n,
                     out=np.full(len(f), np.nan), where=n > 0)
    return f, y, mean, n, valid


def _mask(f, narrow_spurs_Hz, spur_halfwidth_Hz, fit_window_Hz=None):
    keep = np.ones(len(f), dtype=bool)
    if fit_window_Hz is not None:
        keep &= (f >= fit_window_Hz[0]) & (f <= fit_window_Hz[1])
    for tone in narrow_spurs_Hz:
        if isinstance(tone, (list, tuple, np.ndarray)):
            centre, width = tone
        else:
            centre, width = tone, spur_halfwidth_Hz
        keep &= np.abs(f - centre) > width
    return keep


def _binned(f, y, keep, max_bins=1000):
    # Mask before averaging so a coherent spur cannot leak into a wider fit bin.
    step = max(1, int(np.ceil(len(f) / max_bins)))
    starts = np.arange(0, len(f), step)
    finite = np.isfinite(y) & keep
    counts = np.add.reduceat(finite.astype(int), starts)
    use = counts > 0
    sums_y = np.add.reduceat(np.where(finite, y, 0.), starts)
    sums_f = np.add.reduceat(np.where(finite, f, 0.), starts)
    return sums_f[use] / counts[use], sums_y[use] / counts[use], counts[use], step


def _background_basis(f, tau_s, order):
    corner = 1. / (2. * np.pi * tau_s) if tau_s and tau_s > 0 else 1e30
    filt = filter_power(f, corner_Hz=corner, order=order)
    shaped = float(np.ptp(filt)) > .02 * max(float(np.max(filt)), 1e-12)
    return filt, shaped, corner


def fit_pooled_spectrum(f_Hz, psd, centre_hint_Hz=None, tau_s=None, order=3,
                        narrow_spurs_Hz=(), spur_halfwidth_Hz=5.,
                        fit_window_Hz=None, centre_search_Hz=None,
                        width_hint_Hz=None, max_bins=1000, averages=None):
    """Fit all valid PSD slices jointly through their unaligned mean.

    Model: positive Lorentzian + white + known-demod-filter-shaped background.
    The Lorentzian is not silently deconvolved: a material filter variation is
    flagged. ``averages`` is independent PSD averages *per supplied row*;
    leave None when acquisition statistics are unknown (covariance is nominal).
    Spurs may be frequencies or (frequency, halfwidth) pairs, in physical Hz.
    """
    f, rows, mean, n, valid = _arrays(f_Hz, psd)
    keep = _mask(f, narrow_spurs_Hz, spur_halfwidth_Hz, fit_window_Hz)
    keep &= n > 0
    x, y, nb, step = _binned(f, mean, keep, max_bins)
    if len(x) < 15:
        raise ValueError('Fewer than 15 unmasked fit bins')
    scale = max(float(np.median(y[y > 0])), np.finfo(float).tiny)
    yn = y / scale
    filt, shaped, corner = _background_basis(x, tau_s, order)
    span = float(x[-1] - x[0])
    raw_df = float(np.median(np.diff(f)))
    bin_df = float(np.median(np.diff(x)))
    lower_gamma, upper_gamma = .5 * raw_df, max(2 * raw_df, span / 3.)
    if centre_search_Hz is None:
        clo, chi = float(x[0]), float(x[-1])
    else:
        clo, chi = max(float(x[0]), centre_search_Hz[0]), min(float(x[-1]), centre_search_Hz[1])
    if clo >= chi:
        raise ValueError('Centre search does not intersect data')
    smooth = gaussian_filter1d(median_filter(yn, size=5), 2.)
    allowed = (x >= clo) & (x <= chi)
    idx = np.flatnonzero(allowed)[np.argmax(smooth[allowed])]
    centres = [float(np.clip(centre_hint_Hz, clo, chi))] if centre_hint_Hz is not None else []
    if not centres or abs(x[idx] - centres[0]) > 2 * bin_df:
        centres.append(float(x[idx]))
    centres = centres[:2]
    widths = ([width_hint_Hz / 2., width_hint_Hz, width_hint_Hz * 2.]
              if width_hint_Hz else [span / 100., span / 30., span / 10.])
    widths = np.unique(np.clip(widths, lower_gamma * 1.05, upper_gamma * .95))
    # Effective shape only scales nominal covariance, not the optimum.
    n_rows = max(1., float(np.median(n[keep])))
    shape = nb * n_rows * (1. if averages is None else float(averages))

    def unpack(q):
        a, centre, gamma, white = q[:4]
        return a, centre, gamma, white, q[4] if shaped else 0.

    def total(q):
        a, centre, gamma, white, b = unpack(q)
        return np.maximum(lorentzian(x, a, centre, gamma) + white + b * filt, 1e-14)

    def residual(q):
        ratio = np.maximum(yn / total(q), 1e-14)
        dev = np.maximum(ratio - 1. - np.log(ratio), 0.)
        return np.sign(ratio - 1.) * np.sqrt(2. * shape * dev)

    lower = [0., clo, lower_gamma, 1e-12] + ([0.] if shaped else [])
    upper = [np.inf, chi, upper_gamma, np.inf] + ([np.inf] if shaped else [])
    xscale = [1., max(span / 10., raw_df), max(span / 30., raw_df), 1.] + ([1.] if shaped else [])
    attempts = []
    floor = max(float(np.percentile(yn, 25)), .02)
    for centre in centres:
        peak = max(float(np.interp(centre, x, smooth)) - floor, .05)
        for width in widths:
            seed = [peak, centre, width, floor * (.4 if shaped else 1.)]
            if shaped:
                seed += [floor * .6 / max(float(np.median(filt)), .05)]
            try:
                opt = least_squares(residual, seed, bounds=(lower, upper),
                                    x_scale=xscale, max_nfev=600, ftol=2e-7,
                                    xtol=2e-7, gtol=2e-7)
                attempts.append((float(np.sum(residual(opt.x) ** 2)), opt))
            except (ValueError, FloatingPointError):
                continue
    if not attempts:
        raise RuntimeError('Pooled Lorentzian fit failed from all seeds')
    score, opt = min(attempts, key=lambda q: q[0])
    a, centre, gamma, white, b = unpack(opt.x)
    cov = np.linalg.pinv(opt.jac.T @ opt.jac, rcond=1e-12)
    transform = np.diag([scale, 1., 1., scale] + ([scale] if shaped else []))
    cov = transform @ cov @ transform
    errors = np.sqrt(np.maximum(np.diag(cov), 0.))
    H = float(a * scale)
    area = float(np.pi * H * gamma)
    area_var = np.pi ** 2 * (gamma ** 2 * cov[0, 0] + H ** 2 * cov[2, 2]
                             + 2 * H * gamma * cov[0, 2])
    flags = []
    if not opt.success:
        flags.append('optimizer did not converge')
    if gamma <= 1.05 * lower_gamma or gamma >= .98 * upper_gamma:
        flags.append('linewidth at bound')
    if gamma < 2.5 * bin_df:
        flags.append('linewidth has fewer than 2.5 fit bins per HWHM')
    if min(centre - clo, chi - centre) < 2 * gamma:
        flags.append('line tails reach centre-search boundary')
    if area <= 2 * np.sqrt(max(area_var, 0.)):
        flags.append('area not resolved at nominal two-sigma level')
    hp = filter_power(np.array([centre - 3 * gamma, centre, centre + 3 * gamma]),
                      tau_s=tau_s, order=order)
    if np.ptp(hp) > .05 * max(hp[1], 1e-12):
        flags.append('demod-filter power varies over 5 percent across line; model/deconvolution check needed')
    if np.count_nonzero(opt.active_mask) > 0:
        flags.append('one or more parameters at bound')
    return dict(amplitude_W_Hz=H, centre_Hz=float(centre),
                gamma_HWHM_Hz=float(gamma), FWHM_Hz=float(2 * gamma), area_W=area,
                background_params=[float(b * scale), float(corner), float(white * scale)],
                background_at_centre_W_Hz=float(white * scale + b * scale * filter_power(centre, corner_Hz=corner, order=order)),
                background_order=int(order), tau_s=tau_s, shaped_background=bool(shaped),
                amplitude_error_W_Hz=float(errors[0]), centre_error_Hz=float(errors[1]),
                gamma_error_Hz=float(errors[2]), area_error_W=float(np.sqrt(max(area_var, 0.))),
                covariance=cov.tolist(), covariance_parameters=['H', 'f0', 'gamma', 'white'] + (['filtered_bg'] if shaped else []),
                deviance=float(score), fit_bins=int(len(x)), fit_bin_width_Hz=bin_df,
                raw_bin_width_Hz=raw_df, fitted_slices=int(rows.shape[0]),
                fit_window_Hz=[float(x[0]), float(x[-1])], quality_flags=flags,
                narrow_spurs_Hz=list(narrow_spurs_Hz), spur_halfwidth_Hz=float(spur_halfwidth_Hz),
                error_note='Nominal independent-bin covariance; use run/block bootstrap for inference')


def fit_fixed_shape_slices(f_Hz, psd, pooled_fit, narrow_spurs_Hz=None,
                           spur_halfwidth_Hz=None, fit_window_Hz=None,
                           max_bins=1000, averages=1.):
    """Signed GLS H and background per slice with independently fixed f0/gamma.

    Weights come from the pooled total spectrum, not a slice's noisy observed
    power. Linear diagnostic estimates can be negative. If pooled_fit was fitted
    to the same slices, centre uncertainty and fitting bias need bootstrap or
    cross-validation; this function does not treat that shape as independent.
    """
    f, rows, _, _, valid = _arrays(f_Hz, psd)
    spurs = pooled_fit.get('narrow_spurs_Hz', ()) if narrow_spurs_Hz is None else narrow_spurs_Hz
    width = pooled_fit.get('spur_halfwidth_Hz', 5.) if spur_halfwidth_Hz is None else spur_halfwidth_Hz
    window = pooled_fit.get('fit_window_Hz') if fit_window_Hz is None else fit_window_Hz
    keep = _mask(f, spurs, width, window)
    estimates = []
    for i, row in enumerate(rows):
        x, y, nb, _ = _binned(f, row, keep & valid[i], max_bins)
        if len(x) < 12:
            estimates.append(dict(time_index=i, area_W=None, quality_flags=['insufficient valid bins']))
            continue
        pooled_total = np.maximum(model_psd(x, pooled_fit), np.finfo(float).tiny)
        scale = float(np.median(pooled_total))
        line = lorentzian(x, 1., pooled_fit['centre_Hz'], pooled_fit['gamma_HWHM_Hz'])
        columns = [line, np.ones(len(x))]
        if pooled_fit.get('shaped_background'):
            columns.append(filter_power(x, corner_Hz=pooled_fit['background_params'][1],
                                        order=pooled_fit.get('background_order', 3)))
        matrix = np.column_stack(columns)
        sigma = np.maximum(pooled_total / scale / np.sqrt(nb * averages), 1e-12)
        weighted = matrix / sigma[:, None]
        coeff, _, rank, _ = np.linalg.lstsq(weighted, y / scale / sigma, rcond=1e-11)
        covariance = np.linalg.pinv(weighted.T @ weighted, rcond=1e-12) * scale ** 2
        coeff = coeff * scale
        H, white = coeff[:2]
        bg = coeff[2] if len(coeff) > 2 else 0.
        area = float(np.pi * H * pooled_fit['gamma_HWHM_Hz'])
        error = float(np.pi * pooled_fit['gamma_HWHM_Hz'] * np.sqrt(max(covariance[0, 0], 0.)))
        flags = []
        if rank < len(coeff):
            flags.append('background and line design is rank deficient')
        if H < 0:
            flags.append('negative signed diagnostic area')
        if np.min(matrix @ coeff) <= 0:
            flags.append('signed linear diagnostic total crosses zero')
        estimates.append(dict(time_index=i, amplitude_W_Hz=float(H),
                              centre_Hz=pooled_fit['centre_Hz'], gamma_HWHM_Hz=pooled_fit['gamma_HWHM_Hz'],
                              area_W=area, area_error_W=error,
                              background_params=[float(bg), pooled_fit['background_params'][1], float(white)],
                              background_order=pooled_fit.get('background_order', 3),
                              covariance=covariance.tolist(), quality_flags=flags))
    areas = np.array([r['area_W'] for r in estimates if r['area_W'] is not None])
    return dict(slices=estimates, mean_area_W=float(areas.mean()) if len(areas) else None,
                area_slice_SD_W=float(areas.std(ddof=1)) if len(areas) > 1 else None,
                area_SEM_W=float(areas.std(ddof=1) / np.sqrt(len(areas))) if len(areas) > 1 else None,
                estimated_slices=int(len(areas)), supplied_slices=int(len(rows)),
                error_note='Slice scatter/SEM at fixed shape; shared shape/background uncertainty requires bootstrap')


def fixed_window_areas(f_Hz, psd, fit, halfwidth_Hz=None,
                       narrow_spurs_Hz=None, spur_halfwidth_Hz=None):
    """All-slice signed residual integrals with explicit masked/tail fraction.

    Area is divided by the exact discrete Lorentzian fraction retained in the
    window after spur masking. This diagnostic assumes the pooled shape and
    background and never clips negative residual bins or negative slice areas.
    """
    f, rows, _, _, valid = _arrays(f_Hz, psd)
    centre, gamma = fit['centre_Hz'], fit['gamma_HWHM_Hz']
    halfwidth = 5 * gamma if halfwidth_Hz is None else float(halfwidth_Hz)
    spurs = fit.get('narrow_spurs_Hz', ()) if narrow_spurs_Hz is None else narrow_spurs_Hz
    width = fit.get('spur_halfwidth_Hz', 5.) if spur_halfwidth_Hz is None else spur_halfwidth_Hz
    keep = _mask(f, spurs, width, (centre - halfwidth, centre + halfwidth))
    df = np.gradient(f)
    unit_area = lorentzian(f, 1. / (np.pi * gamma), centre, gamma)
    bg = background(f, fit['background_params'], fit.get('background_order', 3))
    raw, corrected, fractions = [], [], []
    for i, row in enumerate(rows):
        mask = keep & valid[i]
        fraction = float(np.sum(unit_area[mask] * df[mask]))
        integral = float(np.sum((row[mask] - bg[mask]) * df[mask]))
        raw.append(integral if fraction > 0 else np.nan)
        corrected.append(integral / fraction if fraction > 0 else np.nan)
        fractions.append(fraction)
    areas = np.array(corrected)
    good = np.isfinite(areas)
    return dict(window_halfwidth_Hz=halfwidth, slice_window_area_W=raw,
                slice_full_area_W=corrected, retained_Lorentzian_fraction=fractions,
                mean_area_W=float(areas[good].mean()) if good.any() else None,
                area_slice_SD_W=float(areas[good].std(ddof=1)) if good.sum() > 1 else None,
                area_SEM_W=float(areas[good].std(ddof=1) / np.sqrt(good.sum())) if good.sum() > 1 else None,
                estimated_slices=int(good.sum()), supplied_slices=int(len(rows)),
                error_note='Signed all-slice integral; background, shape and calibration uncertainty are shared')
