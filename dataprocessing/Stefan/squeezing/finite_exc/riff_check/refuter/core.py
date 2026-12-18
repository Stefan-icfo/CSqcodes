"""Independent implementation for checking Dykman et al. PRL 122, 254301 (2019), Suppl. Eqs. (10)-(21).
Units: zeta = 1. h = h_RWA, b = beta^(-1/3).  h = r^4/4 - b r^2/2 - Q,  dQ/dtau = P X, dP/dtau = -Q X + 1.
"""
import numpy as np
from scipy.special import ellipj, ellipkm1, elliprf
from scipy.integrate import solve_ivp
from numpy.polynomial.legendre import leggauss


def hfun(Q, P, b):
    r2 = Q * Q + P * P
    return 0.25 * r2 * r2 - 0.5 * b * r2 - Q


def crit(b):
    r = np.roots([1., 0., -b, -1.])
    r = np.sort(r[abs(r.imag) < 1e-7].real)
    for _ in range(4):
        r = r - (r ** 3 - b * r - 1) / (3 * r * r - b)
    return r, hfun(r, 0 * r, b)


def polish(co, r, it=6):
    dco = np.polyder(co)
    for _ in range(it):
        p = np.polyval(co, r); dp = np.polyval(dco, r)
        rn = r - p / dp
        ok = np.abs(np.polyval(co, rn)) <= np.abs(p)
        r = np.where(ok, rn, r)
    return r


def xroots(b, h):
    """roots of Eq. (14): (X^2 - b^2 - 4h)^2 - 16X - 16b = 0"""
    c = b * b + 4 * h
    co = np.array([1., 0., -2 * c, -16., c * c - 16 * b])
    r = polish(co, np.roots(co).astype(complex))
    i = np.argsort(abs(r.imag))
    re, cp = r[i[:2]], r[i[2:]]
    if abs(cp[0].imag) < 1e-9 * max(1, abs(cp[0])):
        return None  # four real roots: Eq. (15) not applicable
    assert np.all(abs(re.imag) < 1e-9 * max(1, abs(re).max())), r
    a1, a2 = max(re.real), min(re.real)
    a3 = 0.5 * (cp[0].real + cp[1].real); a4 = 0.5 * (abs(cp[0].imag) + abs(cp[1].imag))
    return a1, a2, a3, a4


def ellparams(a1, a2, a3, a4):
    b1 = np.hypot(a1 - a3, a4); b2 = np.hypot(a2 - a3, a4)
    C = b1 + b2
    D = 2 * (a1 - a2) * (a1 + a2) / C          # = b1 - b2, cancellation-free
    t1 = a4 * a4 / (b1 + (a1 - a3))            # b1 - (a1 - a3)
    u2 = a4 * a4 / (b2 + abs(a2 - a3))         # b2 - |a2 - a3|
    s_minus = t1 + (u2 if a3 > a2 else u2 + 2 * (a2 - a3))   # C - (a1 - a2)
    s_plus2 = t1 + (u2 + 2 * (a3 - a2) if a3 > a2 else u2)   # C - 2(a1 + a2)
    mp = s_minus * (C + (a1 - a2)) / (4 * b1 * b2)                              # 1 - m
    m = (a1 - a2) ** 2 * s_plus2 * (C + 2 * (a1 + a2)) / (4 * b1 * b2 * C * C)  # m
    m_direct = ((a1 - a2) ** 2 - (b1 - b2) ** 2) / (4 * b1 * b2)
    K = ellipkm1(mp); Kp = ellipkm1(m)
    A = a1 * b2 + a2 * b1; B = a1 * b2 - a2 * b1
    # imaginary-axis poles: cn(i v|m) = nc(v|m') = -C/D  ->  cn(v|m') = -D/C
    cpsi = D / C; spsi = 2 * np.sqrt(b1 * b2) / C
    Fpsi = spsi * elliprf(cpsi ** 2, cpsi ** 2 + m * spsi ** 2, 1.0)   # F(psi|m'), cos psi = D/C
    v1 = 2 * Kp - Fpsi; v2 = 2 * Kp + Fpsi
    return dict(a1=a1, a2=a2, a3=a3, a4=a4, b1=b1, b2=b2, C=C, D=D, A=A, B=B, m=m, mp=mp,
                K=K, Kp=Kp, v1=v1, v2=v2, q=np.exp(-np.pi * Kp / K), m_direct=m_direct)


def formulas(E, M):
    """z_m (zeta=1) from: corrected closed form, printed Eq.(21), user denominator with paper pole,
    user denominator with cell pole tau* = tau_p2 + 2K - 2iK'."""
    M = np.asarray(M, float)
    K, Kp, b1, b2, v1, v2, q = (E[k] for k in ('K', 'Kp', 'b1', 'b2', 'v1', 'v2', 'q'))
    pref = M * np.pi ** 2 * b1 * b2 / (8 * K * K)
    tp1 = 1j * v1; tp2 = 1j * v2; tstar = tp2 + 2 * K - 2j * Kp
    sgn = np.cos(np.pi * M)  # (-1)^m
    printed = -pref * np.exp(-1j * M * np.pi * tp2 / (2 * K)) / (1 - np.exp(2 * M * np.pi * Kp / K))
    user_paper = -pref * np.exp(-1j * M * np.pi * tp2 / (2 * K)) / (1 - sgn * np.exp(M * np.pi * Kp / K))
    user_cell = -pref * np.exp(-1j * M * np.pi * tstar / (2 * K)) / (1 - sgn * np.exp(M * np.pi * Kp / K))
    corrected = pref * np.exp(1j * M * np.pi * tp1 / (2 * K)) / (1 - sgn * q ** M)
    return dict(printed=printed, user_paper=user_paper, user_cell=user_cell, corrected=corrected)


# ---------------------------------------------------------------- ground truth A: ODE + Gauss-Legendre
def rhs(t, y, b):
    Q, P = y[0], y[1]; X = Q * Q + P * P - b
    return np.array([P * X, -Q * X + 1.0])


def start_point(b, h):
    """P=0 crossing of the orbit closest to the origin (X = min) from h(Q,0)=h, independent of Eq.(14)."""
    co = np.array([0.25, 0., -0.5 * b, -1., -h])
    r = polish(co, np.roots(co).astype(complex))
    r = r[abs(r.imag) < 1e-7].real
    if len(r) != 2:
        return None
    return r[np.argmin(abs(r))]


def groundA(b, h, M, rtol=1e-13, atol=1e-14, ngl=10):
    Qs = start_point(b, h)
    y0 = np.array([Qs, 0.])
    ev = lambda t, y, b: y[1]
    ev.direction = -1; ev.terminal = True
    s1 = solve_ivp(rhs, [0, 1e5], y0, method='DOP853', rtol=rtol, atol=atol, events=ev, args=(b,))
    T = 2 * s1.t_events[0][0]
    # full-period return without using the symmetry: upward P=0 crossing
    evu = lambda t, y, b: y[1]
    evu.direction = 1
    s3 = solve_ivp(rhs, [0, 1.2 * T], y0, method='DOP853', rtol=rtol, atol=atol, events=evu, args=(b,))
    tu = s3.t_events[0]; tu = tu[tu > 0.5 * T]
    T_up = tu[0] if len(tu) else np.nan
    s2 = solve_ivp(rhs, [0, T], y0, method='DOP853', rtol=rtol, atol=atol, dense_output=True, args=(b,))
    xg, wg = leggauss(ngl)
    a, c = s2.t[:-1], s2.t[1:]
    nodes = (0.5 * (c - a)[:, None] * xg[None, :] + 0.5 * (a + c)[:, None]).ravel()
    w = (0.5 * (c - a)[:, None] * wg[None, :]).ravel()
    Q, P = s2.sol(nodes)
    f = Q + 1j * P
    z = np.array([np.sum(w * f * np.exp(-2j * np.pi * mm * nodes / T)) / T for mm in M])
    X = Q * Q + P * P - b
    Pi = (X * X - b * b - 4 * h) ** 2 - 16 * X - 16 * b
    return dict(T=T, T_up=T_up, z=z, z0=np.sum(w * f) / T, Qstart=Qs,
                area=np.sum(w * Q * (-Q * X + 1)),          # oint Q dP  (<0 = clockwise)
                closure=np.abs(s2.y[:, -1] - y0).max(),
                r12=np.max(abs(X * X - 4 * Q - 4 * h - b * b)),
                r13=np.max(abs((2 * P) ** 2 + Pi / 4)),
                hdrift=np.max(abs(hfun(Q, P, b) - h)), nodes=nodes, X=X, Q=Q, P=P, sol=s2)


# ---------------------------------------------------------------- ground truth B: theta-parametrisation, ODE free
def groundB(E, b, h, M, Nmax=2 ** 22, tol=1e-15):
    a1, a2, a3, a4 = E['a1'], E['a2'], E['a3'], E['a4']
    c0, d0 = 0.5 * (a1 + a2), 0.5 * (a1 - a2)

    def run(N):
        th = 2 * np.pi * np.arange(N) / N
        X = c0 - d0 * np.cos(th)
        Qf = (X - a3) ** 2 + a4 ** 2
        g = 2 / np.sqrt(Qf)                       # dtau/dtheta
        G = np.fft.fft(g) / N
        k = np.fft.fftfreq(N, 1.0 / N)
        T = 2 * np.pi * G[0].real
        coef = np.zeros(N, complex); nz = k != 0
        coef[nz] = G[nz] / (1j * k[nz]); coef[N // 2] = 0
        tau = G[0].real * th + (np.fft.ifft(coef) * N).real - coef.sum().real
        Q0 = (X * X - 4 * h - b * b) / 4
        P0 = 0.5 * d0 * np.sin(th) * np.sqrt(Qf) / 2    # P0 = (1/2) dX/dtau
        f = (Q0 + 1j * P0) * g
        z = np.array([np.mean(f * np.exp(-2j * np.pi * mm * tau / T)) * 2 * np.pi / T for mm in M])
        return T, z, np.mean(f) * 2 * np.pi / T
    N = 4096
    T, z, z0 = run(N)
    while N < Nmax:
        N *= 2
        T2, z2, z02 = run(N)
        err = max(np.abs(z2 - z).max(), abs(T2 - T) / T2)
        T, z, z0 = T2, z2, z02
        if err < tol * max(1, np.abs(z).max()):
            break
    return dict(T=T, z=z, z0=z0, N=N, conv=err)


# ---------------------------------------------------------------- complex-argument Jacobi functions
def jac_c(u, m, mp):
    u = np.asarray(u, complex); x, y = u.real, u.imag
    s, c, d, _ = ellipj(x, m)
    s1, c1, d1, _ = ellipj(y, mp)
    den = c1 * c1 + m * s * s * s1 * s1
    return ((s * d1 + 1j * c * d * s1 * c1) / den, (c * c1 - 1j * s * d * s1 * d1) / den,
            (d * c1 * d1 - 1j * m * s * c * s1) / den)


def Xf(u, E, b, h):
    """X(tau') from Eq. (15) and f = Q0 + i P0 for complex tau'."""
    sn, cn, dn = jac_c(u, E['m'], E['mp'])
    A, B, C, D = E['A'], E['B'], E['C'], E['D']
    den = C + D * cn
    X = (A - B * cn) / den
    dX = (B * C + A * D) * sn * dn / den ** 2          # dX/dtau'
    Q0 = (X * X - 4 * h - b * b) / 4
    P0 = np.sqrt(E['b1'] * E['b2']) / 4 * dX            # P0 = (1/2) dX/dtau
    return X, Q0 + 1j * P0


def laurent(F, p, r, N=512, ns=(-3, -2, -1, 0)):
    phi = 2 * np.pi * np.arange(N) / N
    v = F(p + r * np.exp(1j * phi))
    return {n: np.mean(v * np.exp(-1j * n * phi)) / r ** n for n in ns}


def gl_path(F, z0, z1, n=64, pieces=64):
    xg, wg = leggauss(n)
    tot = 0
    for k in range(pieces):
        a = z0 + (z1 - z0) * k / pieces; c = z0 + (z1 - z0) * (k + 1) / pieces
        zz = 0.5 * (c - a) * xg + 0.5 * (a + c)
        tot += np.sum(0.5 * (c - a) * wg * F(zz))
    return tot
