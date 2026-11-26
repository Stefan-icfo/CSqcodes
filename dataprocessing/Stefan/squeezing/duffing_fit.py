"""Kerr (Duffing) lineshape fit of a single upward drive sweep -- the driven counterpart of the per-slice thermal Kerr fit.
Steady state of a Kerr oscillator: y[(f - f0 - kap y)^2 + G^2] = P, y = |V|^2.  In units of the peak, Y = y/s with
s = P/G^2 and b = kap s/G (peak shift in linewidths): b^2 Y^3 - 2 b u Y^2 + (u^2 + 1) Y - 1 = 0, u = (f - f0)/G.
Swept upward, a hardening mode (b > 0) rides the upper branch to its end and a softening one the lower branch, so the
response is the largest (b > 0) or smallest (b < 0) real root -- the jump is part of the model.
Fitted: f0, G, b, s and a noise floor; kap = b G / s is the backbone slope df_pk/d|V_pk|^2, and with the thermal area
at the same position K = kap * 50 Ohm * A_th / (nbar + 1/2)."""
import os, numpy as np
from scipy.optimize import least_squares


def branch(u, b):
    if abs(b) < 1e-6:
        return 1 / (u * u + 1)
    A, B, C = -2 * u / b, (u * u + 1) / b ** 2, -1 / b ** 2          # Y^3 + A Y^2 + B Y + C = 0
    p, q = B - A * A / 3, 2 * A ** 3 / 27 - A * B / 3 + C
    D = (q / 2) ** 2 + (p / 3) ** 3
    one = np.cbrt(-q / 2 + np.sqrt(np.clip(D, 0, None))) + np.cbrt(-q / 2 - np.sqrt(np.clip(D, 0, None)))
    pm = np.minimum(p, -1e-300)
    th = np.arccos(np.clip(3 * q / (2 * pm) * np.sqrt(-3 / pm), -1, 1)) / 3
    three = 2 * np.sqrt(-pm / 3)[:, None] * np.cos(th[:, None] - 2 * np.pi * np.arange(3) / 3)
    pick = three.max(1) if b > 0 else three.min(1)
    return np.where(D > 0, one, pick) - A / 3


def model(p, f):
    f0, G, b, s, fl = p
    return np.sqrt(np.clip(s * branch((f - f0) / G, b), 0, None) + fl * fl)


def fit_trace(f, r, seeds=(-3, -1, -0.3, 0, 0.3, 1, 3, 10, 30)):
    """f (Hz, ascending), r = |V_r| (uV, background subtracted).  Window: the contiguous region above 10 % of the
    (smoothed) peak, padded by twice its width."""
    rs = np.convolve(r, np.ones(5) / 5, "same")
    i = int(np.argmax(rs)); pk = rs[i]
    lo = i
    while lo > 0 and rs[lo - 1] > 0.1 * pk:
        lo -= 1
    hi = i
    while hi < len(rs) - 1 and rs[hi + 1] > 0.1 * pk:
        hi += 1
    df = np.median(np.diff(f))
    w = max(f[hi] - f[lo], 15 * df)
    m = (f > f[lo] - 2 * w) & (f < f[hi] + 2 * w)
    ff, rr = f[m], r[m]
    fl0 = np.median(r[~m]) if (~m).sum() > 10 else np.median(rr)
    half = np.where(rs[m] > 0.5 * pk)[0]
    G0 = max((ff[half[-1]] - ff[half[0]]) / 2, df)
    lb = [ff[0], 0.2 * df, -300, 0.05 * pk * pk, 0]
    ub = [ff[-1], 20 * G0 + 2 * w, 300, 20 * pk * pk, 0.5 * pk]
    best = None
    for b0 in seeds:
        p0 = np.clip([f[i] - b0 * G0, G0, b0, pk * pk, fl0], lb, ub)
        try:
            res = least_squares(lambda p: model(p, ff) - rr, p0, bounds=(lb, ub), x_scale="jac", max_nfev=300)
        except Exception:
            continue
        if best is None or res.cost < best.cost:
            best = res
    f0, G, b, s, fl = best.x
    # b, G and s are ~100 % correlated (the folded peak fixes the backbone slope, not where f0 sits under it), so the
    # error on kap = b G / s needs the full covariance, not db alone
    cov = np.linalg.pinv(best.jac.T @ best.jac) * 2 * best.cost / max(len(rr) - 5, 1)
    g = np.array([0, b / s, G / s, -b * G / s ** 2, 0])
    return dict(f0=f0, G=G, b=b, db=np.sqrt(cov[2, 2]), s=s, fl=fl, kap=b * G / s, dkap=np.sqrt(max(g @ cov @ g, 0)),
                cost=best.cost, n=len(rr), win=(ff[0], ff[-1]), cov=cov)


def profile(f, r, p, kaps):
    """chi^2 profile in kap: the best fit with the backbone slope held at each kap (f0, G, s, floor refitted), walked
    outward from the middle of the grid so each point starts from its neighbour's parameters.  Returns cost, params."""
    m = (f >= p["win"][0]) & (f <= p["win"][1]); ff, rr = f[m], r[m]
    cost, par = np.full(len(kaps), np.nan), np.full((len(kaps), 4), np.nan)
    c0 = len(kaps) // 2
    for idx in (range(c0, len(kaps)), range(c0 - 1, -1, -1)):
        x0 = np.array([p["f0"], p["G"], p["s"], p["fl"]])
        for i in idx:
            kap = kaps[i]
            fun = lambda q: model([q[0], q[1], kap * q[2] / q[1], q[2], q[3]], ff) - rr
            res = least_squares(fun, x0, bounds=([ff[0], 1e-3, 1e-6, 0], [ff[-1], np.inf, np.inf, np.inf]), x_scale="jac", max_nfev=300)
            cost[i], par[i] = res.cost, res.x
            x0 = res.x
    return cost, par


def fit_profiled(f, r, n=61):
    """fit_trace, then the chi^2 profile in kap: the moving jump makes chi^2 step from one frequency bin to the next, so
    the gradient fit can stop in a local minimum.  K from the profile's global minimum, its error from the Delta chi^2 = 1
    range (all of it, if several near-equal minima)"""
    p = fit_trace(f, r)
    span = max(6 * p["dkap"], 0.6 * abs(p["kap"]), 1e-6)
    for _ in range(2):
        kg = p["kap"] + np.linspace(-span, span, n)
        cost, par = profile(f, r, p, kg)
        i = int(np.nanargmin(cost))
        if 0 < i < n - 1:
            break
        span *= 3
    s2 = 2 * np.nanmin(cost) / max(p["n"] - 5, 1)
    dchi = 2 * (cost - np.nanmin(cost)) / s2
    inside = kg[dchi <= 1]
    # the profile is bumpy (the jump moves bin by bin), so the 1-sigma width comes from a parabola through it up to
    # Delta chi^2 = 10 -- the envelope -- rather than from the Delta chi^2 = 1 crossing of the bumps
    w = dchi < 10
    a = np.polyfit(kg[w] - kg[i], dchi[w], 2)[0] if w.sum() > 3 else np.nan
    f0, G, s, fl = par[i]
    p.update(f0=f0, G=G, s=s, fl=fl, kap=kg[i], b=kg[i] * s / G, cost=np.nanmin(cost), dkap_cov=p["dkap"],
             dkap=max(1 / np.sqrt(a) if a > 0 else np.nan, (inside.max() - inside.min()) / 2, kg[1] - kg[0]),
             kap_lo=inside.min(), kap_hi=inside.max(), grid=kg, dchi=dchi)
    return p


def fit_ladder(ver, rr, d, snr_min=8):
    """every trace of one ladder (driven_map.ladder dict), profiled fits, cached"""
    f = os.path.join(os.path.dirname(os.path.abspath(__file__)), "cache", "duffp_%s_%d_%d.npz" % (ver, rr[0], rr[1]))
    if os.path.exists(f):
        z = np.load(f)
        return {k: z[k] for k in z.files}
    keys = ("f0", "G", "b", "db", "s", "kap", "dkap", "dkap_cov", "kap_lo", "kap_hi")
    out = {k: np.full(len(d["V"]), np.nan) for k in keys}
    for k in np.where(d["snr"] > snr_min)[0]:
        ok = np.isfinite(d["f"][k])
        p = fit_profiled(d["f"][k][ok], d["r"][k][ok] * 1e6)
        for q in keys:
            out[q][k] = p[q]
    out["V"] = d["V"]
    np.savez_compressed(f, **out)
    return out


def fit_positive(f, r, p, n=41):
    """the fit restricted to kap >= 0 (hardening): minimum of the chi^2 profile over kap in [0, kap_hi], walked upward
    from the Lorentzian (kap = 0).  ratio = cost / unrestricted cost; at_zero: the minimum sits on the boundary"""
    if p["kap"] >= 0:
        return dict(kap=p["kap"], dkap=p["dkap"], ratio=1.0, at_zero=False, f0=p["f0"], G=p["G"], s=p["s"], fl=p["fl"])
    m = (f >= p["win"][0]) & (f <= p["win"][1]); ff, rr = f[m], r[m]
    kg = np.linspace(0, max(3 * abs(p["kap"]), 6 * p["dkap"]), n)
    i0 = int(np.argmax(rr)); x0 = np.array([ff[i0], p["G"], rr[i0] ** 2, p["fl"]])
    cost, par = np.full(n, np.nan), np.full((n, 4), np.nan)
    for i, kap in enumerate(kg):
        fun = lambda q: model([q[0], q[1], kap * q[2] / q[1], q[2], q[3]], ff) - rr
        res = least_squares(fun, x0, bounds=([ff[0], 1e-3, 1e-6, 0], [ff[-1], np.inf, np.inf, np.inf]), x_scale="jac", max_nfev=300)
        cost[i], par[i], x0 = res.cost, res.x, res.x
    i = int(np.nanargmin(cost))
    dchi = 2 * (cost - cost[i]) / (2 * p["cost"] / max(p["n"] - 5, 1))
    w = dchi < 10
    a = np.polyfit(kg[w] - kg[i], dchi[w], 2)[0] if (w.sum() > 3 and i > 0) else np.nan
    up = kg[dchi <= 1].max()
    f0, G, s, fl = par[i]
    return dict(kap=kg[i], dkap=1 / np.sqrt(a) if a > 0 else up, ratio=cost[i] / p["cost"], at_zero=i == 0, f0=f0, G=G, s=s, fl=fl)
