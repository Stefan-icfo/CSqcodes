# Loader + model for the v7 Coulomb-peak temperature series. G = off + A [Lorentz(gamma) (x) -df/dE(w)] smeared by
# ac-bias semicircle (radius r) and gate-dither arcsine (amplitude a); all in gate volts (Kouwenhoven 1997 eq. 2.6).
import sqlite3, re, numpy as np
from scipy.optimize import least_squares
DB = r"D:\databases CD12_B5_F4\CD12_B5_F4v7.db"
_c = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
kB = 8.617333e-5
WIN, A_DITH = 3e-3, 50e-6     # fit window +-3 mV; gate dither amplitude (from I_sens / |dI/dV|)

def load(rid, chans=("G", "I", "I_sens")):
    tab, name, tmc, vb = _c.execute("select r.result_table_name, e.name, r.tempMC, r.source_amplitude_CNT from runs r "
                                    "join experiments e on r.exp_id=e.exp_id where run_id=?", (rid,)).fetchone()
    d = {ch: np.array(_c.execute(f'select QDAC_ch06_dc_constant_V,{ch} from "{tab}" where {ch} is not null order by id').fetchall()) for ch in chans}
    v = d[chans[0]][:, 0]; o = np.argsort(v)
    out = {ch: d[ch][o, 1] for ch in chans}
    out.update(V=v[o], T_MC=tmc, T_nom=float(re.search(r"_(\d+)mk", name).group(1)) * 1e-3, Vb_rms=vb, name=name)
    return out

def G0(x, g, w):
    u = np.linspace(-25 * w, 25 * w, 801); S = 1 / np.cosh(u / (2 * w)) ** 2; S /= S.sum()
    return (g / np.pi / (g ** 2 + (x[:, None] - u) ** 2)) @ S

def offsets(r, a, n=8):        # bias semicircle (Gauss-Chebyshev II) x dither arcsine (Gauss-Chebyshev I)
    j = np.arange(1, n + 1); tb = np.cos(j * np.pi / (n + 1)); wb = np.sin(j * np.pi / (n + 1)) ** 2; wb /= wb.sum()
    td = np.cos((2 * j - 1) * np.pi / (2 * n))
    return (r * tb[:, None] + a * td[None, :]).ravel(), np.repeat(wb, n) / n

def model(p, v, r, a):
    V0, A, off, g, w = p
    o, wt = offsets(r, a); xg = np.linspace(v.min() - V0 - r - a - 1e-5, v.max() - V0 + r + a + 1e-5, 1500)
    g0 = G0(xg, g, w)
    return off + A * sum(wi * np.interp(v - V0 - oi, xg, g0) for oi, wi in zip(o, wt))

def fit(d, r, a=A_DITH, g_fix=None, w_fix=None):
    v, G = d["V"], d["G"]; v0 = v[np.argmax(G)]; m = np.abs(v - v0) < WIN; v, G = v[m], G[m]
    s = G.max(); p0 = np.array([v0, s * np.pi * 3e-4, G.min(), 3e-4, 5e-5])
    lo, hi, xs = np.array([v0 - 5e-4, 0, -s, 1e-6, 2e-6]), np.array([v0 + 5e-4, np.inf, s, 3e-3, 3e-3]), np.array([1e-5, s * 1e-4, s * 1e-2, 1e-5, 1e-5])
    free = np.array([True, True, True, g_fix is None, w_fix is None])
    if g_fix is not None: p0[3] = g_fix
    if w_fix is not None: p0[4] = w_fix
    def full(q): p = p0.copy(); p[free] = q; return p
    res = least_squares(lambda q: (model(full(q), v, r, a) - G) / s, p0[free], x_scale=xs[free], bounds=(lo[free], hi[free]))
    J = res.jac; cov = np.linalg.pinv(J.T @ J) * np.sum(res.fun ** 2) / (len(G) - free.sum())
    e = np.zeros(5); e[free] = np.sqrt(np.diag(cov))
    return full(res.x), e, v, G, np.sqrt(np.mean((res.fun * s) ** 2))

def alpha_fit(T, w, ew):       # w = kB/(e alpha) * sqrt(T^2 + T0^2)
    r = least_squares(lambda q: (kB / q[0] * np.sqrt(T ** 2 + q[1] ** 2) - w) / ew, [0.25, 0.1], bounds=([0.01, 0], [2, 2]))
    J = r.jac; cov = np.linalg.pinv(J.T @ J) * np.sum(r.fun ** 2) / (len(T) - 2)
    return r.x, np.sqrt(np.diag(cov))
