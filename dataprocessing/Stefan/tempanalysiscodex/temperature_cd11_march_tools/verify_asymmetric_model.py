"""Independent numerical checks of the normalized supplied shell model."""
import json
from pathlib import Path
import numpy as np
from scipy.integrate import quad
import asymmetric_model as model

OUT = Path(__file__).resolve().parent


def main():
    checks = {}
    gamma, f0 = 45., -120.
    f = np.linspace(-2000., 2500., 3001)
    symmetric = model.unit_psd(f, f0, 0., gamma)
    lorentzian = model.lorentzian_unit(f, f0, gamma)
    checks['beta0_exact_Lorentzian'] = bool(np.array_equal(symmetric, lorentzian))
    assert checks['beta0_exact_Lorentzian']
    mirrored = model.unit_psd(f, 0., 110., gamma)
    reflected = model.unit_psd(-f, 0., -110., gamma)
    checks['beta_sign_reflection_max_relative_error'] = float(np.max(np.abs(mirrored-reflected)/mirrored))
    assert checks['beta_sign_reflection_max_relative_error'] < 1e-9
    quadrature_checks = []
    area_checks = []
    for beta in [0., 2., 80., -80., 1000., -1000.]:
        points = f0 + np.array([-300., -45., 0., 45., 180., 500., 1800.])
        fast = model.unit_psd(points, f0, beta, gamma)
        reference = model.quadrature_unit_psd(points, f0, beta, gamma)
        error = float(np.max(np.abs(fast-reference)/np.maximum(reference, 1e-30)))
        assert np.all(fast > 0.) and error < 2e-7, (beta, error)
        quadrature_checks.append(dict(beta_Hz=beta, maximum_relative_error=error))
        width = gamma+abs(beta)
        full = quad(lambda u: width*model.unit_psd(f0+width*u, f0, beta, gamma),
                    -np.inf, np.inf, epsabs=2e-8, epsrel=2e-8, limit=300)[0]
        assert abs(full-1.) < 2e-7, (beta, full)
        area_checks.append(dict(beta_Hz=beta, full_numerical_area=full))
    checks['adaptive_quadrature_agreement'] = quadrature_checks
    checks['full_area_normalization'] = area_checks
    lo, hi = -500., 600.
    beta = 80.
    band = model.band_fraction(lo, hi, f0, beta, gamma)
    data_integral = quad(lambda x: model.unit_psd(x, f0, beta, gamma), lo, hi,
                         epsabs=1e-11, epsrel=1e-10, limit=300)[0]
    checks['band_fraction_relative_error'] = float(abs(band-data_integral)/band)
    assert checks['band_fraction_relative_error'] < 2e-8
    assert model.band_fraction(-np.inf, np.inf, f0, beta, gamma) == 1.
    assert np.isclose(model.band_fraction(-gamma, gamma, 0., 0., gamma), .5)
    tf = np.array([0., .0004, .001, .003])
    grid = np.linspace(-80000., 80000., 320001)
    signal = model.unit_psd(grid, f0, beta, gamma)
    numerical = np.array([np.trapz(signal*np.exp(2j*np.pi*grid*t), grid) for t in tf])
    analytic = model.field_acf(tf, f0, beta, gamma)
    checks['Fourier_ACF_maximum_absolute_error'] = float(np.max(np.abs(numerical-analytic)))
    assert checks['Fourier_ACF_maximum_absolute_error'] < 5e-4
    assert np.allclose(model.field_acf(-tf, f0, beta, gamma), analytic.conjugate())
    expected_magnitude = np.exp(-2*np.pi*gamma*np.abs(tf))/(1+(2*np.pi*beta*tf)**2)
    assert np.allclose(np.abs(analytic), expected_magnitude)
    checks['energy_reference_at_zero'] = float(model.gaussian_energy_reference(0., beta, gamma))
    assert checks['energy_reference_at_zero'] == 2.
    # The model fit is optional; measured signed integrals do not call it.
    fits = []
    fit_grid = np.linspace(-1200., 1800., 1201)
    area = 2.4e-12
    for beta_fit in [0., 80., -80.]:
        supplied = model.spectrum(fit_grid, area, f0, beta_fit, gamma)
        fit = model.fit_asymmetric(fit_grid, supplied, centre_hint_Hz=f0+beta_fit,
                                  gamma_hint_Hz=gamma)
        fitted_curve = model.spectrum(fit_grid, fit['area'], fit['f0_Hz'], fit['beta_Hz'], fit['gamma_HWHM_Hz'])
        rel = float(np.max(np.abs(fitted_curve-supplied))/np.max(supplied))
        assert rel < 5e-5 and abs(fit['area']/area-1.) < 2e-4, (beta_fit, fit)
        if beta_fit:
            assert np.sign(fit['beta_Hz']) == np.sign(beta_fit)
        fits.append(dict(true_beta_Hz=beta_fit, fitted_beta_Hz=fit['beta_Hz'],
                         fitted_gamma_Hz=fit['gamma_HWHM_Hz'], fitted_area=fit['area'],
                         maximum_relative_curve_error=rel))
    checks['noise_free_model_fits'] = fits
    measured_grid = np.linspace(f0-3000., f0+3000., 12001)
    underlying = model.spectrum(measured_grid, area, f0, 80., gamma)
    bg = np.full(len(measured_grid), 3e-15)
    noise = .8e-15*np.sin(measured_grid/30.)
    measured = underlying+bg+np.array([-1., 1., -.5, .5])[:, None]*noise
    bounds = (f0-300., f0+500.)
    integral = model.signed_data_integral(measured_grid, measured, bg, bounds)
    expected = area*model.band_fraction(*bounds, f0, 80., gamma)
    checks['signed_data_integral'] = dict(measured=integral['mean_area'], expected_finite_band=expected,
                                         full_model_area=area, negative_residual_bins=integral['negative_residual_bins'])
    assert abs(integral['mean_area']/expected-1.) < 2e-5
    assert integral['negative_residual_bins'] > 0
    assert integral['mean_area'] < .99*area
    # Deliberately remove cells: the returned integral must omit their width,
    # not interpolate across the gap or secretly restore model power.
    mask = abs(measured_grid-(f0+100.)) > 10.
    with_gap = model.signed_data_integral(measured_grid, measured, bg, bounds, mask)
    assert all(width > 19. for width in with_gap['omitted_width_Hz'])
    assert with_gap['mean_area'] < integral['mean_area']
    checks['masked_cells_not_bridged_or_filled'] = True
    checks['status'] = 'passed'
    (OUT/'asymmetric_model_verification.json').write_text(json.dumps(checks, indent=2, allow_nan=False), encoding='utf-8')
    print(json.dumps(checks, indent=2))


if __name__ == '__main__':
    main()
