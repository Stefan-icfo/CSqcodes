"""Part 2: pole identification.
 (a) complex-argument Jacobi functions (addition theorem + imaginary transformation): Laurent data of X and f=Q0+iP0
 (b) Jacobi-free: analytic continuation of Eq. (10) into complex time with complex DOP853 integration
 (c) argument-principle pole count, residue bookkeeping and contour integrals (paper rectangle shifted, user parallelogram)
"""
import numpy as np, os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from core import *

OUT = os.path.dirname(os.path.abspath(__file__))
LOG = open(os.path.join(OUT, 'part2_output.txt'), 'w')
def log(*a):
    s = ' '.join(str(x) for x in a); print(s); LOG.write(s + '\n'); LOG.flush()

b27 = (27 / 2) ** (1 / 3)
_, hb = crit(5.0)
orbits = [(b27, -3.0), (b27, -1.26), (b27, -0.05), (b27, -1e-4), (b27, 1.0), (0.5, 0.956), (-1.0, 0.105), (-3.0, 1.8362),
          (5.0, hb[0] - 1e-3)]
summary = dict()
rng = np.random.default_rng(1)
for (b, h) in orbits:
    E = ellparams(*xroots(b, h))
    K, Kp, m, mp, v1, v2, q = (E[k] for k in ('K', 'Kp', 'm', 'mp', 'v1', 'v2', 'q'))
    bb = E['b1'] * E['b2']; sb = np.sqrt(bb)
    log('\n=== b=%.4f h=%.6g  K=%.6f K\'=%.6f m=%.6g q=%.4e  v1=%.6f v2=%.6f (v1+v2-4K\'=%.1e; v1 in (K\',2K\'): %s)'
        % (b, h, K, Kp, m, q, v1, v2, v1 + v2 - 4 * Kp, Kp < v1 < 2 * Kp))
    # --- (a0) sanity of complex Jacobi implementation
    u = rng.uniform(-3 * K, 3 * K, 50) + 1j * rng.uniform(-3 * Kp, 3 * Kp, 50)
    sn, cn, dn = jac_c(u, m, mp)
    eps = 1e-5
    dcn = (jac_c(u + eps, m, mp)[1] - jac_c(u - eps, m, mp)[1]) / (2 * eps)
    dcn_i = (jac_c(u + 1j * eps, m, mp)[1] - jac_c(u - 1j * eps, m, mp)[1]) / (2j * eps)
    per = [np.abs(jac_c(u + w, m, mp)[1] - cn).max() / np.abs(cn).max() for w in (4 * K, 2 * K + 2j * Kp, 4j * Kp)]
    anti = np.abs(jac_c(u + 2j * Kp, m, mp)[1] + cn).max() / np.abs(cn).max()
    log('jacobi sanity: |sn^2+cn^2-1| %.1e |dn^2+m sn^2-1| %.1e  dcn/du=-sn dn: real step %.1e, imag step %.1e (rel)  '
        'periods 4K,2K+2iK\',4iK\' rel %.1e %.1e %.1e ; cn(u+2iK\')=-cn(u) %.1e'
        % (np.abs(sn ** 2 + cn ** 2 - 1).max(), np.abs(dn ** 2 + m * sn ** 2 - 1).max(),
           np.abs(dcn + sn * dn).max() / np.abs(sn * dn).max(), np.abs(dcn_i + sn * dn).max() / np.abs(sn * dn).max(), *per, anti))
    # (a1) f on real axis vs ODE
    A = groundA(b, h, [1])
    tp = sb * A['nodes'][::50] / 2
    Xr, fr = Xf(tp + 0j, E, b, h)
    log('real axis: max|X_cn - X_ode| %.1e  max|f_cn - f_ode| %.1e' % (np.abs(Xr - A['X'][::50]).max(),
        np.abs(fr - (A['Q'][::50] + 1j * A['P'][::50])).max()))
    # --- (a2) Laurent data at the candidate poles
    FX = lambda z: Xf(z, E, b, h)[0]
    Ff = lambda z: Xf(z, E, b, h)[1]
    cands = {'tau_p1=i v1': 1j * v1, 'tau_p2=i v2': 1j * v2,
             'edge -2K+i(v2-2K\')': -2 * K + 1j * (v2 - 2 * Kp), 'edge +2K+i(v2-2K\') = tau*': 2 * K + 1j * (v2 - 2 * Kp),
             'edge -2K+i(v1+2K\')': -2 * K + 1j * (v1 + 2 * Kp), 'edge +2K+i(v1+2K\')': 2 * K + 1j * (v1 + 2 * Kp),
             'cell copy i v1 + 4K': 4 * K + 1j * v1}
    r = 0.2 * min(v2 - v1, 2 * K, v1, 4 * Kp - v2, v2 - 2 * Kp)
    res = {}
    for name, p in cands.items():
        LX = laurent(FX, p, r); Lf = laurent(Ff, p, r)
        res[name] = (LX, Lf)
        log('  %-28s |cn-c_p|=%.1e  X: a_-1/(i sqrt(b1b2))=%+.10f%+.1ei  a_-2=%.1e a_0=%.1e | f: a_-2/(-b1b2/2)=%.10f%+.1ei  '
            'a_-1/(b1b2)=%.1e  a_-3=%.1e'
            % (name, abs(jac_c(np.array([p]), m, mp)[1][0] + E['C'] / E['D']), (LX[-1] / (1j * sb)).real, (LX[-1] / (1j * sb)).imag,
               abs(LX[-2]), abs(LX[0]), (Lf[-2] / (-bb / 2)).real, (Lf[-2] / (-bb / 2)).imag, abs(Lf[-1]) / bb, abs(Lf[-3])))
    # analytic residue of X from sn_p dn_p (no circles):  R = -(AD+BC)/(D^2 sn_p dn_p)
    for name in ('tau_p1=i v1', 'tau_p2=i v2'):
        p = cands[name]
        snp, cnp, dnp = (x[0] for x in jac_c(np.array([p]), m, mp))
        Ran = -(E['A'] * E['D'] + E['B'] * E['C']) / (E['D'] ** 2 * snp * dnp)
        log('  analytic residue of X at %s: R/(i sqrt(b1b2)) = %+.12f%+.1ei' % (name, (Ran / (1j * sb)).real, (Ran / (1j * sb)).imag))
    # --- (c1) argument principle: zeros of g = C + D cn in R_s = (-2K+s, 2K+s) x (0, 4K'), and in parallelogram
    s = 0.25 * K
    def winding(vertices, n=40000):
        tot = 0.
        for k in range(len(vertices)):
            z0, z1 = vertices[k], vertices[(k + 1) % len(vertices)]
            t = np.linspace(0, 1, n)
            g = E['C'] + E['D'] * jac_c(z0 + (z1 - z0) * t, m, mp)[1]
            tot += np.sum(np.diff(np.unwrap(np.angle(g))))
        return tot / (2 * np.pi)
    Rs = [-2 * K + s, 2 * K + s, 2 * K + s + 4j * Kp, -2 * K + s + 4j * Kp]
    Pg = [0, 4 * K, 6 * K + 2j * Kp, 2 * K + 2j * Kp]
    wR = winding(Rs); wP = winding(Pg)
    log('  argument principle: winding of C+D cn on shifted paper rectangle %.6f -> #poles of X = %.6f + 4 (cn poles iK\',3iK\',2K+iK\',2K+3iK\')'
        % (wR, wR))
    log('                      winding on user parallelogram (0,4K,6K+2iK\',2K+2iK\') %.6f -> #poles of X = %.6f + 2 (cn poles inside: 2K+iK\'(+?) )'
        % (wP, wP))
    # --- (c2) residue bookkeeping and contour integrals
    for mm in (1, 2, 3, 6, -1, -2, -3, -6):
        Fm = lambda z, mm=mm: Ff(z) * np.exp(-1j * mm * np.pi * z / (2 * K))
        rr = 0.5 * r
        Res = {nm: laurent(Fm, cands[nm], rr, ns=(-1,))[-1] for nm in ('tau_p1=i v1', 'tau_p2=i v2', 'edge +2K+i(v2-2K\') = tau*', 'edge +2K+i(v1+2K\')', 'cell copy i v1 + 4K')}
        bottom = gl_path(Fm, -2 * K + s, 2 * K + s)
        zt = bottom / (4 * K)
        loopR = sum(gl_path(Fm, Rs[k], Rs[(k + 1) % 4]) for k in range(4))
        loopP = sum(gl_path(Fm, Pg[k], Pg[(k + 1) % 4]) for k in range(4))
        sumR = 2j * np.pi * (Res['tau_p1=i v1'] + Res['tau_p2=i v2'] + Res['edge +2K+i(v2-2K\') = tau*'] + Res['edge +2K+i(v1+2K\')'])
        sumP = 2j * np.pi * (Res['edge +2K+i(v2-2K\') = tau*'] + Res['cell copy i v1 + 4K'])
        F = formulas(E, [mm])
        log('  m=%+d: z(bottom GL)=%+.10e | corrected %+.10e | Res: p1 %.1e p2 %.3e tau* %.3e (tau*/p2=%.6e vs (-q)^m=%.6e) p4 %.1e | '
            'rect loop vs 2pi i sumRes: %.1e rel; loop/((1-e^{2m pi K\'/K}) bottom)-1: %.1e | parallelogram loop vs 2pi i Res(tau*)+Res(iv1+4K): %.1e; '
            'loopP/((1-(-1)^m e^{m pi K\'/K}) bottom)-1: %.1e'
            % (mm, zt.real, F['corrected'][0].real, abs(Res['tau_p1=i v1']), abs(Res['tau_p2=i v2']), abs(Res['edge +2K+i(v2-2K\') = tau*']),
               (Res['edge +2K+i(v2-2K\') = tau*'] / Res['tau_p2=i v2']).real, (-q) ** mm, abs(Res['edge +2K+i(v1+2K\')']),
               abs(loopR - sumR) / abs(sumR), abs(loopR / ((1 - np.exp(2 * mm * np.pi * Kp / K)) * bottom) - 1),
               abs(loopP - sumP) / abs(sumP), abs(loopP / ((1 - (-1) ** mm * np.exp(mm * np.pi * Kp / K)) * bottom) - 1)))
    # --- (b) Jacobi-free: complex-time continuation of Eq. (10)
    st = 2 / sb                         # tau = st * tau'
    d = 0.3 * min(v2 - v1, v1, 2 * K) * st
    rhsF = lambda Q, P: np.array([P * (Q * Q + P * P - b), -Q * (Q * Q + P * P - b) + 1.0])
    def path(y0, z0, z1, **kw):
        f = lambda t, y: rhsF(*y) * (z1 - z0)
        return solve_ivp(f, [0, 1], np.asarray(y0, complex), method='DOP853', rtol=1e-12, atol=1e-12, **kw)
    def circle(y0, c, rad, N=256):
        f = lambda phi, y: rhsF(*y) * (1j * rad * np.exp(1j * phi))
        ph = 2 * np.pi * np.arange(N + 1) / N
        sol = solve_ivp(f, [0, 2 * np.pi], np.asarray(y0, complex), method='DOP853', rtol=1e-12, atol=1e-12, t_eval=ph)
        Q, P = sol.y[:, :-1]; ph = ph[:-1]
        X = Q * Q + P * P - b; w = Q + 1j * P
        co = lambda v, n: np.mean(v * np.exp(-1j * n * ph)) / rad ** n
        return dict(aX1=co(X, -1), aX2=co(X, -2), aX0=co(X, 0), aw2=co(w, -2), aw1=co(w, -1), aw3=co(w, -3),
                    closure=np.abs(sol.y[:, -1] - y0).max())
    y_d = A['sol'].sol(d)              # real trajectory at tau = d (start X=a2 at tau=0)
    Y = 4 * Kp * st
    up = path(y_d, d, d + 1j * Y, dense_output=True)
    ss = np.linspace(0, 1, 40001)
    Qp, Pp = up.sol(ss); Xp = np.abs(Qp * Qp + Pp * Pp - b)
    pk = [i for i in range(1, len(ss) - 1) if Xp[i] > Xp[i - 1] and Xp[i] > Xp[i + 1] and Xp[i] > 3 * np.median(Xp)]
    found = []
    for i in pk:
        c = 1j * ss[i] * Y
        C1 = circle(up.sol(ss[i]), c, d)
        p = c + C1['aX2'] / C1['aX1']            # refine pole location
        y_on = path(up.sol(ss[i]), c + d, p + d).y[:, -1]
        C2 = circle(y_on, p, d)
        found.append(p)
        log('  ODE continuation: pole at tau=%.10f%+.10fi (tau\' = %.10f i)  X residue (tau units)= %+.8f%+.8fi  '
            'a_-2(X) %.1e a_0(X) %.1e | w=Q0+iP0: a_-2=%+.8f%+.1ei  a_-1=%.1e a_-3=%.1e | circle closure %.1e'
            % (p.real, p.imag, (p / st).imag, C2['aX1'].real, C2['aX1'].imag, abs(C2['aX2']), abs(C2['aX0']), C2['aw2'].real, C2['aw2'].imag,
               abs(C2['aw1']), abs(C2['aw3']), C2['closure']))
    log('  Jacobi-based poles (tau\'): i v1 = %.10f i, i v2 = %.10f i; ODE-found Im(tau\') = %s'
        % (v1, v2, ', '.join('%.10f' % (p / st).imag for p in found)))
    summary['%.4f_%.6g' % (b, h)] = dict(v1=v1, v2=v2, ode=[(p / st).imag for p in found], wR=wR, wP=wP)
json.dump(summary, open(os.path.join(OUT, 'part2_results.json'), 'w'), indent=1, default=float)
