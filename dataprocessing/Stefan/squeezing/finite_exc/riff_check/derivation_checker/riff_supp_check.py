"""Check of Dykman, Rastelli, Roukes, Weig, PRL 122, 254301 (2019), Suppl. Sec. II, Eqs. (10)-(21).
zeta = 1.  b = beta^(-1/3).  Ground truth: DOP853 integration of Suppl. Eq. (10) over one period + FFT."""
import numpy as np, os
from scipy.special import ellipj, ellipk, ellipkm1, ellipkinc
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
LOG = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s); LOG.append(s)

def jac(u, m, mp):
    """sn, cn, dn of complex u, parameter m (mp = 1-m): addition theorem + Jacobi imaginary transf. (A&S 16.21)"""
    u = np.asarray(u, complex)
    s, c, d, _ = ellipj(u.real, m)
    s1, c1, d1, _ = ellipj(u.imag, mp)
    den = c1**2 + m*s**2*s1**2
    return (s*d1 + 1j*c*d*s1*c1)/den, (c*c1 - 1j*s*d*s1*d1)/den, (d*c1*d1 - 1j*m*s*c*s1)/den

def stationary(b):
    r = np.roots([1, 0, -b, -1]); r = np.sort(r[abs(r.imag) < 1e-9].real)
    return r, r**4/4 - b*r**2/2 - r

class Orbit:
    def __init__(o, b, h):
        o.b, o.h = b, h
        r = np.roots([0.25, 0, -b/2, -1, -h])                    # Q-axis crossings, h(Q,0) = h
        q = np.sort(r[np.abs(r.imag) < 1e-7*max(1, abs(r).max())].real)
        if len(q) != 2: raise ValueError(f'{len(q)} real Q-axis crossings')
        for _ in range(5): q = q - (q**4/4 - b*q**2/2 - q - h)/(q**3 - b*q - 1)
        X = q**2 - b; i = np.argmin(X)
        o.a2, o.a1, o.Qs = X[i], X[1-i], q[i]                      # start point (Q(a2), 0): tau = 0
        c = b*b + 4*h; s_, p_ = o.a1 + o.a2, o.a1*o.a2
        o.a3 = -s_/2; o.a4 = np.sqrt(s_**2 - p_ - 2*c - o.a3**2)   # Vieta (X^2 coefficient)
        rr = np.roots([1, 0, -2*c, -16, c*c - 16*b])               # Eq. (14) directly
        o.root_err = max(np.min(abs(rr - z)) for z in [o.a1, o.a2, o.a3+1j*o.a4, o.a3-1j*o.a4])
        z3 = o.a3 + 1j*o.a4
        o.b1, o.b2 = abs(z3 - o.a1), abs(z3 - o.a2)
        o.m = ((o.a1-o.a2)**2 - (o.b1-o.b2)**2)/(4*o.b1*o.b2)       # Eq. (15)
        o.mp = ((o.b1+o.b2)**2 - (o.a1-o.a2)**2)/(4*o.b1*o.b2)      # 1 - m_h
        o.K, o.Kp = ellipkm1(o.mp), ellipk(o.mp)
        o.S = np.sqrt(o.b1*o.b2); o.T = 8*o.K/o.S                   # Eq. (16), period in tau
        o.q = np.exp(-np.pi*o.Kp/o.K)                               # nome
        o.A0, o.B0, o.C0, o.D0 = o.a1*o.b2 + o.a2*o.b1, o.a1*o.b2 - o.a2*o.b1, o.b1 + o.b2, o.b1 - o.b2
        o.cp = -o.C0/o.D0                                           # Eq. (18): cn(tau_p) = cp
        phi = np.arccos(1/o.cp)                                     # cn(iv|m) = nc(v|m') = cp
        o.v1 = ellipkinc(phi, o.mp) if phi <= np.pi/2 else 2*o.Kp - ellipkinc(np.pi - phi, o.mp)
        o.v2 = 4*o.Kp - o.v1
        o.tp1, o.tp2 = 1j*o.v1, 1j*o.v2                             # paper: |tp1| < |tp2|, 0 < Im tp2 < 4K'
        o.tstar = o.tp2 + 2*o.K - 2j*o.Kp                           # image of tp2 in cell (0,4K,6K+2iK',2K+2iK')

    def fields(o, tp):                                              # X, Q0, P0 of Eq. (15) at tau'
        sn, cn, dn = jac(tp, o.m, o.mp)
        den = o.C0 + o.D0*cn
        X = (o.A0 - o.B0*cn)/den
        dX = (o.B0*o.C0 + o.D0*o.A0)/den**2*sn*dn                   # dX/dtau'
        return X, (X**2 - o.b**2 - 4*o.h)/4, o.S/4*dX               # Q0 from (12), P0 = (1/2) dX/dtau

    def laurent(o, tp, k, which, eps=1e-2, n=64):                   # coefficient a_{-k} via circle average
        d = eps*np.exp(2j*np.pi*np.arange(n)/n)
        X, Q, P = o.fields(tp + d)
        return np.mean(d**k*(X if which == 'X' else Q + 1j*P))

    def ode(o, N):
        b = o.b
        def f(t, y):
            R = y[0]**2 + y[1]**2 - b
            return [y[1]*R, -y[0]*R + 1]
        ev = lambda t, y: y[1]; ev.direction = 1
        sol = solve_ivp(f, [0, 1.25*o.T], [o.Qs, 0.0], method='DOP853', rtol=1e-12, atol=1e-14,
                        dense_output=True, events=ev)
        te = sol.t_events[0]; Tn = te[te > 0.5*o.T][0]              # next upward P=0 crossing
        Q, P = sol.sol(np.arange(N)*Tn/N)
        Qa, Pa = sol.sol(np.arange(N)*o.T/N)                        # analytic-period grid, pointwise test
        R2 = Q**2 + P**2
        herr = np.max(abs(R2**2/4 - b*R2/2 - Q - o.h))
        area = 0.5*np.sum(Q*np.roll(P, -1) - P*np.roll(Q, -1))      # signed area: <0 = clockwise
        return dict(Tn=Tn, c=np.fft.fft(Q + 1j*P)/N, Qa=Qa, Pa=Pa, herr=herr, area=area)

    def cnfft(o, N):
        X, Q, P = o.fields(4*o.K*np.arange(N)/N)
        return np.fft.fft(Q + 1j*P)/N, X, Q, P

    def zf(o, m, kind):
        pre = -m*np.pi**2*o.b1*o.b2/(8*o.K**2)
        E = lambda t: np.exp(-1j*m*np.pi*t/(2*o.K))
        if kind == 'printed': return pre*E(o.tp2)/(1 - np.exp(2*m*np.pi*o.Kp/o.K))   # Eq. (21) as printed
        den = 1 - (-1.0)**m*np.exp(m*np.pi*o.Kp/o.K)                                      # user's denominator
        if kind == 'c1': return pre*E(o.tp2)/den
        if kind == 'c2': return pre*E(o.tstar)/den
        if kind == 'compact': return -pre*np.exp(-m*np.pi*o.v1/(2*o.K))/(1 - (-o.q)**m)

# ---------------------------------------------------------------- sanity of complex Jacobi functions
rng = np.random.default_rng(1)
m0 = 0.37; u = rng.normal(size=20) + 1j*rng.normal(size=20)
sn, cn, dn = jac(u, m0, 1 - m0)
hh = 1e-6
sn_p, _, _ = jac(u + hh, m0, 1 - m0); sn_m, _, _ = jac(u - hh, m0, 1 - m0)
sn_pi, _, _ = jac(u + 1j*hh, m0, 1 - m0); sn_mi, _, _ = jac(u - 1j*hh, m0, 1 - m0)
say('complex jac check: |sn^2+cn^2-1|max=%.1e |dn^2+m sn^2-1|max=%.1e |dsn/du-cn dn|max=%.1e (Cauchy-Riemann %.1e)' % (
    np.max(abs(sn**2 + cn**2 - 1)), np.max(abs(dn**2 + m0*sn**2 - 1)),
    np.max(abs((sn_p - sn_m)/(2*hh) - cn*dn)), np.max(abs((sn_p - sn_m)/(2*hh) - (sn_pi - sn_mi)/(2j*hh)))))

# ---------------------------------------------------------------- test cases
b_bi = (27/2)**(1/3)
Qst, hst = stationary(b_bi)
say('\nbeta=2/27, b=beta^(-1/3)=%.6f: stationary Q0 = %s, h = %s' % (b_bi, np.round(Qst, 5), np.round(hst, 5)))
say('  -> Q0=%.4f minimum (h_min=%.5f), Q0=%.4f saddle (h_s=%.5f), Q0=%.4f maximum (h_max=%.5f)' % (
    Qst[2], hst[2], Qst[0], hst[0], Qst[1], hst[1]))
hmin_bi, hsad = hst[2], hst[0]
cases = [('bi', b_bi, h) for h in [-3.0, -2.52, -2.10, -1.68, -1.26, -0.84, -0.30, -0.05]]
cases += [('bi-outer', b_bi, 1.0)]
for b, dhs in [(0.5, [0.01, 0.1, 0.5, 2.0, 10.0]), (0.1, [0.01, 0.3, 3.0]), (-1.0, [0.01, 0.5, 5.0])]:
    Qm, hm = stationary(b); assert len(Qm) == 1
    say('b=%.2f monostable: Q_min=%.5f h_min=%.6f' % (b, Qm[0], hm[0]))
    cases += [('mono', b, hm[0] + dh) for dh in dhs]

N = 8192; ms = np.arange(-4, 5); mnz = ms[ms != 0]
rows = []; agg = {k: {'pos': 0.0, 'neg': 0.0} for k in ['printed', 'c1', 'c2', 'compact', 'cnFFT']}
say('\n=== (a) Eqs. (13)-(16) and pole structure ===')
say('%-9s %6s %8s | %8s %8s %8s %8s | %8s %8s %8s %6s | %8s %8s %8s %8s %8s | %s' % (
    'case', 'b', 'h', 'a1', 'a2', 'a3', 'a4', 'b1', 'b2', 'm_h', 'q', 'rootErr', 'dT/T', 'X ptw', 'QP ptw', 'h drift', 'area'))
for lab, b, h in cases:
    o = Orbit(b, h); r = o.ode(N); cc, Xc, Qc, Pc = o.cnfft(N)
    dT = abs(r['Tn'] - o.T)/o.T
    Xode = r['Qa']**2 + r['Pa']**2 - b
    ex = np.max(abs(Xode - Xc.real)); eqp = np.max(abs(r['Qa'] + 1j*r['Pa'] - (Qc + 1j*Pc)))
    say('%-9s %6.3f %8.4f | %8.4f %8.4f %8.4f %8.4f | %8.4f %8.4f %8.5f %6.4f | %8.1e %8.1e %8.1e %8.1e %8.1e | %+.3f %s' % (
        lab, b, h, o.a1, o.a2, o.a3, o.a4, o.b1, o.b2, o.m, o.q, o.root_err, dT, ex, eqp, r['herr'], r['area'],
        'a1>|a2|' if o.a1 > abs(o.a2) else 'a1<=|a2| !'))
    zn = np.array([r['c'][m % N] for m in ms]); zc = np.array([cc[m % N] for m in ms])
    rows.append((lab, b, h, o, zn, zc))

say('\n=== (d) poles: Laurent coefficients (circle average, eps=1e-2) ===')
say('expect: X residue = +-i sqrt(b1 b2) [Eq. 19]; (Q0+iP0) a_-2 = -b1 b2/2 at double pole, 0 if regular; a_-1 = 0')
for lab, b, h, o, zn, zc in rows:
    say('%s b=%.3f h=%.4f  K=%.5f K\'=%.5f  v1=Im tp1=%.5f  v2=Im tp2=%.5f  sqrt(b1b2)=%.5f  -b1b2/2=%.5f  cn(i v1)-cp=%.1e' % (
        lab, b, h, o.K, o.Kp, o.v1, o.v2, o.S, -o.b1*o.b2/2, abs(jac(o.tp1, o.m, o.mp)[1] - o.cp)))
    for name, tp in [('tp1 (paper j=1)', o.tp1), ('tp2 (paper j=2)', o.tp2),
                     ('tp2+2K-2iK\' (cell)', o.tstar), ('tp2-2K-2iK\' (left edge)', o.tp2 - 2*o.K - 2j*o.Kp),
                     ('tp1+2K+2iK\' (right edge)', o.tp1 + 2*o.K + 2j*o.Kp)]:
        rX = o.laurent(tp, 1, 'X'); a2c = o.laurent(tp, 2, 'Z'); a1c = o.laurent(tp, 1, 'Z')
        say('   %-26s tau\'=%+8.4f%+8.4fi  cn-cp=%.1e  Res X=%+.6f%+.6fi  (Q0+iP0): a_-2=%+.6f%+.6fi a_-1=%.1e' % (
            name, tp.real, tp.imag, abs(jac(tp, o.m, o.mp)[1] - o.cp), rX.real, rX.imag, a2c.real, a2c.imag, abs(a1c)))
    if lab == 'bi': break  # one full example is enough; summary for all below
say('\nsummary over all cases: Res_X(tp1)/(i S), a_-2(tp1), Res_X(tp2)/(i S), a_-2(tp2)/(-b1b2/2), a_-2(t*)/(-b1b2/2)')
for lab, b, h, o, zn, zc in rows:
    v = [o.laurent(o.tp1, 1, 'X')/(1j*o.S), o.laurent(o.tp1, 2, 'Z'), o.laurent(o.tp2, 1, 'X')/(1j*o.S),
         o.laurent(o.tp2, 2, 'Z')/(-o.b1*o.b2/2), o.laurent(o.tstar, 2, 'Z')/(-o.b1*o.b2/2)]
    say('   %-9s b=%6.3f h=%8.4f : %s   0<Im t*<2K\': %s' % (lab, b, h, '  '.join('%+.8f' % x.real if abs(x.imag) < 1e-9 else '%.2e%+.2ei' % (x.real, x.imag) for x in v),
        0 < o.tstar.imag < 2*o.Kp))

say('\n=== (b),(c),(e) Fourier components z_m (zeta=1); all z_m real for the tau=0 turning-point origin ===')
say('relerr = |z_formula - z_ODE|/|z_ODE|;  ratio printed/true predicted = 1/(1+(-q)^m)')
tab = []
for lab, b, h, o, zn, zc in rows:
    say('\n%s b=%.3f h=%.4f  m_h=%.5f  K\'/K=%.4f  q=%.4e  T_tau=%.6f  z0=%+.6f' % (lab, b, h, o.m, o.Kp/o.K, o.q, o.T, zn[4].real))
    say('   %3s %14s %14s %14s %14s %14s | %9s %9s %9s %9s %9s | %10s %10s' % (
        'm', 'z_ODE', 'z_cnFFT', 'Eq21 printed', 'c1 (tp2)', 'c2 (cell)', 'err cnFFT', 'err print', 'err c1', 'err c2', 'err cmpct', 'print/true', '1/(1+(-q)^m)'))
    for j, m in enumerate(ms):
        if m == 0: continue
        z = zn[j]; f = {k: o.zf(m, k) for k in ['printed', 'c1', 'c2', 'compact']}
        e = {k: abs(f[k] - z)/abs(z) for k in f}; e['cnFFT'] = abs(zc[j] - z)/abs(z)
        sg = 'pos' if m > 0 else 'neg'
        for k in e: agg[k][sg] = max(agg[k][sg], e[k])
        say('   %+3d %+14.6e %+14.6e %+14.6e %+14.6e %+14.6e | %9.1e %9.1e %9.1e %9.1e %9.1e | %+10.4e %+10.4e' % (
            m, z.real, zc[j].real, f['printed'].real, f['c1'].real, f['c2'].real, e['cnFFT'], e['printed'], e['c1'], e['c2'], e['compact'],
            (f['printed']/z).real, 1/(1 + (-o.q)**m)))
        tab.append((lab, b, h, m, abs(z), abs(f['printed']), abs(f['c2']), e['printed'], e['c2']))
    say('   max |Im z_m| (ODE) = %.1e ;  |z_-1|/|z_+1| = %.3f' % (np.max(abs(zn.imag)), abs(zn[3])/abs(zn[5])))

say('\n=== max relative errors over all cases, m in [-4,4]\\{0} (raw, includes components at the noise floor) ===')
for k in agg: say('   %-8s  m>0: %.2e   m<0: %.2e' % (k, agg[k]['pos'], agg[k]['neg']))

say('\n=== noise-aware error summary (ODE abs. accuracy ~1e-11*max|z|, cnFFT ~1e-16*max|z|) ===')
st = {}
def upd(key, val): st[key] = max(st.get(key, 0.0), val)
for lab, b, h, o, zn, zc in rows:
    zmax = np.max(abs(zn))
    for j, m in enumerate(ms):
        if m == 0: continue
        sg = 'm>0' if m > 0 else 'm<0'; z, w = zn[j], zc[j]
        for k in ['printed', 'c1', 'c2', 'compact']:
            f = o.zf(m, k)
            upd((k, sg, 'abs/max|z| vs ODE'), abs(f - z)/zmax)
            if abs(z) > 1e-6*zmax: upd((k, sg, 'rel vs ODE, |z|>1e-6 max'), abs(f - z)/abs(z))
            if abs(w) > 1e-12*zmax: upd((k, sg, 'rel vs cnFFT, |z|>1e-12 max'), abs(f - w)/abs(w))
        if abs(z) > 1e-6*zmax:
            upd(('ratio', sg, '|printed/z - 1/(1+(-q)^m)|'), abs(o.zf(m, 'printed')/z - 1/(1 + (-o.q)**m)))
            upd(('ratio', sg, '|c1/z - (-q)^-m|/(q^-m)'), abs(o.zf(m, 'c1')/z - (-o.q)**(-m))/o.q**(-m))
        if abs(w) > 1e-12*zmax: upd(('cnFFT', sg, 'rel cnFFT vs ODE, |z|>1e-6 max'), abs(w - z)/abs(z) if abs(z) > 1e-6*zmax else 0)
for key in sorted(st): say('   %-8s %s  %-32s %.2e' % (key[0], key[1], key[2], st[key]))
ERR = st

# ---------------------------------------------------------------- asymptotic decay rates (Suppl. text after Eq. 21)
say('\n=== decay of |z_m|^2/m^2 per unit |m| (cnFFT, N=2^16): measured vs paper text vs corrected ===')
for lab, b, h, pairs in [('bi', b_bi, -1.26, [(3, 4), (8, 9)]), ('mono', 0.5, stationary(0.5)[1][0] + 2.0, [(2, 3)])]:
    o = Orbit(b, h); cc = o.cnfft(2**16)[0]
    rate = lambda m1, m2: -np.log((abs(cc[m2 % 2**16])/abs(m2))**2/(abs(cc[m1 % 2**16])/abs(m1))**2)/abs(m2 - m1)
    for m1, m2 in pairs:
        say('   %s b=%.3f h=%.4f m=%d,%d: measured %.5f | paper pi(4K\'-Im tp2)/K = %.5f' % (lab, b, h, m1, m2, rate(m1, m2), np.pi*(4*o.Kp - o.v2)/o.K))
        say('   %s b=%.3f h=%.4f m=%d,%d: measured %.5f | paper pi Im tp2/K = %.5f | corrected pi(Im tp2-2K\')/K = %.5f' % (
            lab, b, h, -m1, -m2, rate(-m1, -m2), np.pi*o.v2/o.K, np.pi*(o.v2 - 2*o.Kp)/o.K))

# ---------------------------------------------------------------- small orbits: extra harmonics vanish
say('\n=== small orbits (beta=2/27 and b=0.5, b=-1): harmonic ratios vs orbit size (cnFFT and corrected formula) ===')
for b in [b_bi, 0.5, -1.0]:
    hm = stationary(b)[1].max() if b == b_bi else stationary(b)[1][0]
    hm = hmin_bi if b == b_bi else hm
    for dh in [1e-1, 1e-2, 1e-3, 1e-4]:
        o = Orbit(b, hm + dh); cc = o.cnfft(4096)[0]; z = lambda m: abs(cc[m % 4096])
        zcf = lambda m: abs(o.zf(m, 'compact'))
        say('   b=%6.3f dh=%.0e a1-a2=%.3e q=%.2e | |z+1|/|z-1|=%.4f |z-2|/|z-1|=%.2e |z+2|/|z-1|=%.2e |z-3|/|z-1|=%.2e |z+3|/|z-1|=%.2e | formula |z-2|/|z-1|=%.2e' % (
            b, dh, o.a1 - o.a2, o.q, z(1)/z(-1), z(-2)/z(-1), z(2)/z(-1), z(-3)/z(-1), z(3)/z(-1), zcf(-2)/zcf(-1)))

with open(os.path.join(HERE, 'riff_supp_check_output.txt'), 'w') as fh: fh.write('\n'.join(LOG))
np.savetxt(os.path.join(HERE, 'riff_zm_table.csv'),
           np.array([(b, h, m, a, p, c, ep, ec) for (lab, b, h, m, a, p, c, ep, ec) in tab]),
           delimiter=',', header='b,h,m,|z_ODE|,|z_Eq21_printed|,|z_corrected|,relerr_printed,relerr_corrected', fmt='%.10g')
