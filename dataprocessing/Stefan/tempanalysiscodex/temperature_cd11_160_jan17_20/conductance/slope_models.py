"""Measured local CB derivative models, copied with provenance for portability."""
import numpy as np

def local_model(x, y, x0, halfwidth_uV, degree):
    use = np.abs(x - x0) <= halfwidth_uV * 1e-6 + 1e-12
    xx, yy = x[use], y[use]
    key = ('cubic' if degree == 3 else 'linear') + f'_{halfwidth_uV}uV'
    out = {'model': key, 'halfwidth_uV': halfwidth_uV, 'degree': degree,
           'gate_V': x0, 'points': int(use.sum())}
    if x0 < x.min() or x0 > x.max():
        return {**out, 'valid': False, 'reason': 'gate outside scan; no extrapolation'}
    if len(xx) < max(8, degree + 3):
        return {**out, 'valid': False, 'reason': 'insufficient local points'}
    if min((x0 - xx.min()), (xx.max() - x0)) < .8 * halfwidth_uV * 1e-6:
        return {**out, 'valid': False, 'reason': 'local window truncated by scan boundary'}
    u = (xx - x0) * 1e6
    matrix = np.vander(u / halfwidth_uV, degree + 1, increasing=True)
    beta, _, rank, _ = np.linalg.lstsq(matrix, yy, rcond=None)
    residual = yy - matrix @ beta
    dof = len(xx) - degree - 1
    sigma2 = float(np.dot(residual, residual) / dof)
    covariance = sigma2 * np.linalg.inv(matrix.T @ matrix)
    slope = float(beta[1] * 1e6 / halfwidth_uV)
    slope_se = float(np.sqrt(covariance[1, 1]) * 1e6 / halfwidth_uV)
    near_zero = abs(slope) <= max(3 * slope_se, 1e-9)
    out.update(valid=True, rank=int(rank), slope_S_per_V=slope,
               slope_formal_SE_S_per_V=slope_se, G_at_gate_S=float(beta[0]),
               residual_rms_S=float(np.sqrt(np.mean(residual**2))),
               near_zero_or_less_than_3sigma=near_zero,
               coefficients_S_in_normalized_gate=beta.tolist(),
               formal_covariance_assumption='Independent equal-variance residuals; model sensitivity handled separately.')
    return out

def calibrate_at_gate(curve, gate):
    if gate is None or not np.isfinite(gate):
        return {'gate_V': gate, 'status': 'missing_gate', 'models': []}
    models = [local_model(curve['gate'], curve['G'], gate, hw, degree)
              for hw in (50, 100, 200) for degree in (3, 1)]
    primary = next(m for m in models if m['model'] == 'cubic_100uV')
    accepted = [m for m in models if m.get('valid') and not m['near_zero_or_less_than_3sigma']]
    slopes = [abs(m['slope_S_per_V']) for m in accepted]
    out = {'gate_V': gate, 'models': models, 'primary_model': 'cubic_100uV',
           'status': 'ok' if primary.get('valid') and not primary['near_zero_or_less_than_3sigma'] else 'unresolved_local_slope',
           'measured_interpolated_G_S': float(np.interp(gate, curve['gate'], curve['G'])) if curve['gate'].min() <= gate <= curve['gate'].max() else None}
    if primary.get('valid'):
        out.update(slope_S_per_V=primary['slope_S_per_V'],
                   slope_formal_SE_S_per_V=primary['slope_formal_SE_S_per_V'],
                   G_local_model_at_gate_S=primary['G_at_gate_S'])
    if slopes:
        out.update(slope_abs_min_S_per_V=min(slopes), slope_abs_max_S_per_V=max(slopes),
                   inverse_slope_squared_primary_V2_per_S2=1 / primary['slope_S_per_V']**2 if out['status'] == 'ok' else None,
                   inverse_slope_squared_min_V2_per_S2=1 / max(slopes)**2,
                   inverse_slope_squared_max_V2_per_S2=1 / min(slopes)**2,
                   local_models_have_sign_disagreement=len(set(np.sign(m['slope_S_per_V']) for m in accepted)) > 1)
    return out
