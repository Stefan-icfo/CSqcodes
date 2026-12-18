"""Part 2b: Jacobi-free pole identification. Analytic continuation of Eq. (10) into complex tau with complex DOP853.
Path: real trajectory to tau=d, then straight up Re tau = d. Poles located from |X| maxima, refined with circle Laurent data."""
import numpy as np, os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from core import *

OUT = os.path.dirname(os.path.abspath(__file__))
LOG = open(os.path.join(OUT, 'part2b_output.txt'), 'w')
def log(*a):
    s = ' '.join(str(x) for x in a); print(s); LOG.write(s + '\n'); LOG.flush()

b27 = (27 / 2) ** (1 / 3)
_, hb = crit(5.0); _, h27 = crit(b27)
orbits = [(b27, -3.0), (b27, -1.26), (b27, -0.05), (b27, -1e-4), (b27, h27[2] + 1e-4), (b27, 1.0), (0.5, 0.956), (-1.0, 0.105),
          (-3.0, 1.8362), (5.0, hb[0] - 1e-3), (1.85, -1.3312)]
out = {}
for (b, h) in orbits:
    E = ellparams(*xroots(b, h))
    K, Kp, v1, v2 = E['K'], E['Kp'], E['v1'], E['v2']
    sb = np.sqrt(E['b1'] * E['b2']); st = 2 / sb
    A = groundA(b, h, [1])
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
        return dict(aX1=co(X, -1), aX2=co(X, -2), aX0=co(X, 0), aw2=co(w, -2), aw1=co(w, -1), closure=np.abs(sol.y[:, -1] - y0).max())
    # use the ODE's own period for the search window; d small compared with the period
    T = A['T']
    d = 0.01 * T
    Y = 6.0 * T                        # search Im(tau) in [0, Y]; generous
    up = path(A['sol'].sol(d), d, d + 1j * Y, dense_output=True)
    ss = np.linspace(0, up.t[-1], 200001)
    Qp, Pp = up.sol(ss); Xp = np.abs(Qp * Qp + Pp * Pp - b)
    pk = [i for i in range(1, len(ss) - 1) if Xp[i] >= Xp[i - 1] and Xp[i] > Xp[i + 1] and Xp[i] > 1.0 / d]
    found = []
    for i in pk:
        c = 1j * ss[i] * Y
        C1 = circle(up.sol(ss[i]), c, d)
        p = c + C1['aX2'] / C1['aX1']
        y_on = path(up.sol(ss[i]), c + d, p + d).y[:, -1]
        C2 = circle(y_on, p, d)
        found.append(dict(p=p, R=C2['aX1'], aw2=C2['aw2'], aw1=C2['aw1'], aX2=C2['aX2'], aX0=C2['aX0'], cl=C2['closure']))
    log('b=%.4f h=%.6g  status=%d reached Im tau=%.4f of %.4f | Jacobi poles tau\'/i: v1=%.10f v2=%.10f (4K\'=%.6f)'
        % (b, h, up.status, up.t[-1] * Y, Y, v1, v2, 4 * Kp))
    for F in found:
        typ = 'DOUBLE pole of w' if abs(F['aw2'] + 2) < 1e-6 else ('removable for w' if abs(F['aw2']) < 1e-6 else '??')
        log('   pole tau\'=%.10f%+.10fi  X residue(tau units) %+.8f%+.8fi  w: a_-2 %+.8f%+.1ei a_-1 %.1e | a_-2(X) %.1e a_0(X) %.1e closure %.1e -> %s'
            % ((F['p'] / st).real, (F['p'] / st).imag, F['R'].real, F['R'].imag, F['aw2'].real, F['aw2'].imag, abs(F['aw1']),
               abs(F['aX2']), abs(F['aX0']), F['cl'], typ))
    out['%.4f_%.6g' % (b, h)] = dict(v1=v1, v2=v2, Kp=Kp, poles=[[(F['p'] / st).imag, F['R'].imag, F['aw2'].real] for F in found])
json.dump(out, open(os.path.join(OUT, 'part2b_results.json'), 'w'), indent=1, default=float)
