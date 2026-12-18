"""D2 forward model (handoff Eqs. 1-8, 10, 13): classical driven Duffing with frequency curvature K2, positive damping and thermal-like
noise, in the classical complex amplitude a (units of the noise occupation: n_T = 1 unless given):
    da = {-[Gamma + i(K|a|^2 + K2|a|^4 - delta)] a + i eps} dt + sqrt(Gamma n_T) (dW_Q + i dW_P)            (Eq. 4)
Interface in ordinary frequency (kHz): delta = (w_F - w_0)/2pi, k1 = K n_T/2pi, k2 = K2 n_T^2/2pi, gamma = Gamma/2pi (linear HWHM),
e = eps/(2pi sqrt(n_T)); internally rad/s. Integrator: exponential (exact for frozen Delta(n) over a step: damping, rotation and drive),
Delta evaluated at the midpoint of a deterministic predictor, then the exact OU noise increment. Spectrum: S(x) = two-sided PSD per Hz of
conj(a - <a>) with <a> the stationary mean (Eq. 7-8, Hann window, standard FFT sign: +x = f_F + x), averaged over trajectories,
integrated onto the data bins (boxcar, Sec. 4.2). Also: fixed points (Eq. 10), linearised spectrum about a fixed point (full Jacobian),
local-limit formulas (Eq. 13), deterministic orbit harmonics (Eqs. 5-6)."""
import numpy as np
from scipy.integrate import solve_ivp

TP = 2 * np.pi * 1e3                                        # kHz -> rad/s


def simulate(delta, k1, k2, gamma, e, T_rec=0.1136, dt=2e-6, ntraj=500, burn=0.012, seed=0, nT=1.0, pc=True, a0=None):
    G, d, K1, K2, eps = TP * gamma, TP * delta, TP * k1 / nT, TP * k2 / nT ** 2, TP * e * np.sqrt(nT)
    rng = np.random.default_rng(seed); nrec, nb = int(round(T_rec / dt)), int(round(burn / dt))
    if a0 is None:
        fp = fixed_points(delta, k1, k2, gamma, e); a0 = fp[0]["a"] if fp else 0j
    a = a0 * np.sqrt(nT) + np.sqrt(nT / 2) * (rng.standard_normal(ntraj) + 1j * rng.standard_normal(ntraj))
    sn = np.sqrt(0.5 * nT * (1 - np.exp(-2 * G * dt))); eg = np.exp(-G * dt); Z = np.empty((nrec, ntraj), np.complex64)

    def step(a, n):
        D = K1 * n + K2 * n * n - d; E = eg * np.exp(-1j * D * dt)
        return a * E + (1j * eps * (1 - E) / (G + 1j * D) if eps else 0)

    for i in range(nb + nrec):
        n = a.real ** 2 + a.imag ** 2; ap = step(a, n)
        if pc:
            ap = step(a, 0.5 * (n + ap.real ** 2 + ap.imag ** 2))
        a = ap + sn * (rng.standard_normal(ntraj) + 1j * rng.standard_normal(ntraj))
        if i >= nb:
            Z[i - nb] = np.conj(a)
    m = Z.mean(); Z -= m; h = np.hanning(nrec)[:, None]; S = np.zeros(nrec); var = 0.0
    for j in range(0, ntraj, 200):                                   # FFT in blocks of trajectories (memory)
        B = Z[:, j:j + 200]; S += (np.abs(np.fft.fft(B * h, axis=0)) ** 2).sum(1); var += float((np.abs(B) ** 2).sum())
    S *= dt / (h ** 2).sum() / ntraj; var /= Z.size; f = np.fft.fftfreq(nrec, dt); o = np.argsort(f)
    return dict(f=f[o], S=S[o], mean=complex(np.conj(m)), n2=var + abs(m) ** 2, var=var, nrec=nrec, ntraj=ntraj, dt=dt)


def to_bins(sim, xc, bw_Hz):
    """average the fine spectrum over data bins centred at xc (kHz), width bw (Hz): boxcar resolution kernel"""
    f, S = sim["f"], sim["S"]; df = f[1] - f[0]; C = np.concatenate([[0], np.cumsum(S) * df]); fe = np.concatenate([f - df / 2, [f[-1] + df / 2]])
    lo, hi = xc * 1e3 - bw_Hz / 2, xc * 1e3 + bw_Hz / 2
    return (np.interp(hi, fe, C) - np.interp(lo, fe, C)) / bw_Hz


def fixed_points(delta, k1, k2, gamma, e):
    """noise-free fixed points (Eq. 10) in n_T = 1 units, stable first; each with a, n, Delta and the Jacobian eigenvalues"""
    if e == 0:
        return [dict(n=0.0, a=0j, Delta=-delta, stable=True)]
    c = np.polymul([k2, k1, -delta], [k2, k1, -delta]); c = np.polyadd(c, [gamma ** 2]); c = np.polymul(c, [1, 0]); c = np.polyadd(c, [-e ** 2])
    out = []
    for n in np.roots(c):
        if abs(n.imag) < 1e-9 and n.real > 0:
            n = n.real; D = k1 * n + k2 * n * n - delta; a = 1j * e / (gamma + 1j * D)
            J = jacobian(a, delta, k1, k2, gamma); ev = np.linalg.eigvals(J)
            out.append(dict(n=float(n), a=complex(a), Delta=float(D), stable=bool(np.all(ev.real < 0)), eig=ev))
    return sorted(out, key=lambda o: (not o["stable"], -o["n"]))


def jacobian(a, delta, k1, k2, gamma):
    """real Jacobian (kHz units, ordinary-frequency rates x 2pi) of the drift about a, coordinates (Re a, Im a)"""
    n = abs(a) ** 2; D = k1 * n + k2 * n * n - delta; Dp = k1 + 2 * k2 * n; x, y = a.real, a.imag
    # drift: -(gamma + iD) a + i e;  d/dx and d/dy of the real and imaginary parts
    dfx = -gamma * 1 - 1j * D * 1 - 1j * Dp * 2 * x * a
    dfy = -gamma * 1j - 1j * D * 1j - 1j * Dp * 2 * y * a
    return 2 * np.pi * np.array([[dfx.real, dfy.real], [dfx.imag, dfy.imag]])


def linear_spectrum(x, delta, k1, k2, gamma, e, fp=None):
    """two-sided PSD per Hz of conj(delta a) about the stable fixed point, linearised with the full Jacobian (n_T = 1, per kHz -> per Hz)"""
    fp = fp or fixed_points(delta, k1, k2, gamma, e)[0]; J = jacobian(fp["a"], delta, k1, k2, gamma)   # rad/ms per ms... in kHz*2pi
    c = np.array([1, -1j]); S = []
    for xi in np.atleast_1d(x):
        M = np.linalg.inv(1j * 2 * np.pi * xi * np.eye(2) - J); v = c @ M; S.append(2 * np.pi * gamma * np.sum(np.abs(v) ** 2))
    return np.array(S) * 1e-3                                 # Gamma n_T |c M|^2 with Gamma in rad/ms, M in ms -> per kHz -> per Hz


def local_limit(n, delta, k1, k2):
    """Eq. 13: a_c, b_c, w_j, phi, R (negligible damping, positive curvatures)"""
    ac, bc = k1 * n + k2 * n * n - delta, 3 * k1 * n + 5 * k2 * n * n - delta
    wj = np.sqrt(ac * bc); phi = 0.25 * np.log(bc / ac)
    return dict(ac=ac, bc=bc, wj=wj, phi=phi, R=1 / np.tanh(phi) ** 2)


def orbit(delta, k1, k2, e, a_start, center, npts=4096, mmax=4):
    """deterministic orbit (Gamma = 0, no noise) through a_start around `center`: period from the second crossing of the Poincare line
    through the centre (same direction), energy drift, and the powers |c_m|^2 of conj(a) - <conj a> at m*nu (m = -mmax..mmax, +m above f_F)"""
    K1, K2, d, eps = TP * k1, TP * k2, TP * delta, TP * e
    H = lambda a: K1 * abs(a) ** 4 / 2 + K2 * abs(a) ** 6 / 3 - d * abs(a) ** 2 - eps * 2 * a.real

    def f(t, y):
        a = y[0] + 1j * y[1]; n = y[0] ** 2 + y[1] ** 2; da = -1j * (K1 * n + K2 * n * n - d) * a + 1j * eps
        return [da.real, da.imag]
    u = (a_start - center) / abs(a_start - center)                       # section: the line through centre and start, crossing direction
    ev = lambda t, y: ((y[0] + 1j * y[1] - center) * np.conj(1j * u)).real
    s0 = np.sign(f(0, [a_start.real, a_start.imag])[0] * (1j * u).real + f(0, [a_start.real, a_start.imag])[1] * (1j * u).imag)
    ev.direction = s0
    Tguess = 2 * np.pi / max(abs(K1) * abs(a_start) ** 2 + abs(d) + 1e3, 1e3) * 50
    s = solve_ivp(f, (0, Tguess), [a_start.real, a_start.imag], events=ev, rtol=1e-10, atol=1e-12, dense_output=True)
    tt = [t for t in s.t_events[0] if t > 1e-9]
    if not tt:
        return None
    T = tt[0]; t = np.linspace(0, T, npts, endpoint=False); y = s.sol(t); a = y[0] + 1j * y[1]; nu = 2 * np.pi / T
    w = np.conj(a); w0 = w.mean(); c = {m: np.mean((w - w0) * np.exp(-1j * m * nu * t)) for m in range(-mmax, mmax + 1) if m}
    yT = s.sol(T); aT = yT[0] + 1j * yT[1]
    return dict(nu_kHz=nu / TP, T=T, size=float(np.mean(np.abs(w - w0) ** 2)), P={m: float(abs(v) ** 2) for m, v in c.items()},
                parseval=float(sum(abs(v) ** 2 for v in c.values()) / np.mean(np.abs(w - w0) ** 2)), dH=float(abs(H(aT) - H(a_start)) / max(abs(H(a_start)), 1e-30)),
                closure=float(abs(aT - a_start) / abs(a_start - center)))
