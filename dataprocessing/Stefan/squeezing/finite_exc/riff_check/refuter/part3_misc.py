"""Part 3: asymptotic rates, small-orbit scaling, a1>|a2| scan, m in (0,1), time-direction identity, 4-real-root region."""
import numpy as np, os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from core import *

OUT = os.path.dirname(os.path.abspath(__file__))
LOG = open(os.path.join(OUT, 'part3_output.txt'), 'w')
def log(*a):
    s = ' '.join(str(x) for x in a); print(s); LOG.write(s + '\n'); LOG.flush()

b27 = (27 / 2) ** (1 / 3)
# ---------------- asymptotic decay rates of |z_m|^2/m^2
log('=== asymptotic rates: -d/dm ln(|z_m|^2/m^2)')
_, hh05 = crit(0.5)
for (b, h) in [(b27, -1.26), (0.5, 0.956), (0.5, hh05[-1] + 2.0), (b27, -0.05), (-1.0, 0.105)]:
    E = ellparams(*xroots(b, h)); K, Kp, v1, v2 = E['K'], E['Kp'], E['v1'], E['v2']
    M = np.arange(-14, 15); M = M[M != 0]
    B = groundB(E, b, h, M)
    z = B['z']; L = np.log(np.abs(z) ** 2 / M ** 2)
    pos = {m: -(L[M == m + 1][0] - L[M == m][0]) for m in range(1, 14)}
    neg = {m: -(L[M == m - 1][0] - L[M == m][0]) for m in range(-1, -14, -1)}
    Mb = np.array([40, 41, -40, -41]); Fz = formulas(E, Mb)['corrected']
    Lb = np.log(np.abs(Fz) ** 2 / Mb ** 2)
    log('b=%.4f h=%.6g q=%.4e | m>0 local rates (truth B) m=1..: %s | formula m=40->41: %.6f | pi v1/K = pi(4K\'-v2)/K = %.6f (paper m>0)'
        % (b, h, E['q'], ' '.join('%.5f' % pos[m] for m in (1, 3, 6, 9, 12)), -(Lb[1] - Lb[0]), np.pi * v1 / K))
    log('      m<0 local rates (truth B) m=-1..: %s | formula -40->-41: %.6f | corrected pi(v2-2K\')/K = %.6f | paper pi v2/K = %.6f | |z_-12| truth %.2e'
        % (' '.join('%.5f' % neg[m] for m in (-1, -3, -6, -9, -12)), -(Lb[3] - Lb[2]), np.pi * (v2 - 2 * Kp) / K, np.pi * v2 / K, abs(z[M == -12][0])))
    zc = formulas(E, M)['corrected']
    sig = np.abs(z) > 1e-10 * np.abs(z).max()
    log('      corrected vs truth B for |m|<=14 (|z|>1e-10 max): max rel %.1e' % (np.abs(zc[sig] / z[sig] - 1).max()))

# ---------------- small orbit scaling
log('\n=== small-orbit scaling (truth B), linear limit |z+1/z-1| -> (w/X*-1)/(w/X*+1), w/X* = sqrt(1+2Q*^3)')
for b in (b27, 0.5, -1.0):
    r, hv = crit(b); Qs = r[-1]; hmin = hv[-1]
    lim = (np.sqrt(1 + 2 * Qs ** 3) - 1) / (np.sqrt(1 + 2 * Qs ** 3) + 1)
    for dh in ([1e-4, 1e-3, 1e-2, 0.1, 0.154] if b == b27 else [1e-4, 1e-2, 0.3]):
        h = hmin + dh
        rt = xroots(b, h); E = ellparams(*rt)
        M = np.array([-3, -2, -1, 1, 2, 3]); B = groundB(E, b, h, M); z = B['z']
        zz = dict(zip(M, z))
        log('b=%.4f dh=%.3g a1-a2=%.4f | |z-2/z-1|=%.4e |z+2/z-1|=%.4e |z-3/z-1|=%.3e |z+3/z-1|=%.3e |z+1/z-1|=%.5f (lin. limit %.5f)'
            % (b, dh, rt[0] - rt[1], abs(zz[-2] / zz[-1]), abs(zz[2] / zz[-1]), abs(zz[-3] / zz[-1]), abs(zz[3] / zz[-1]), abs(zz[1] / zz[-1]), lim))
# find h with a1-a2 = 1.21 for beta=2/27
from scipy.optimize import brentq
r, hv = crit(b27)
hs = brentq(lambda h: (lambda t: t[0] - t[1])(xroots(b27, h)) - 1.21, hv[-1] + 1e-6, -2.6)
for h in (hs, hv[-1] + 1e-4):
    rt = xroots(b27, h); E = ellparams(*rt); M = np.array([-3, -2, -1, 1, 2, 3]); z = dict(zip(M, groundB(E, b27, h, M)['z']))
    log('beta=2/27 h=%.6f a1-a2=%.4f: |z-2/z-1|=%.4f |z-3/z-1|=%.3e |z+3/z-1|=%.3e' % (h, rt[0] - rt[1], abs(z[-2] / z[-1]), abs(z[-3] / z[-1]), abs(z[3] / z[-1])))

# ---------------- a1 > |a2| / b1 > b2 / Vieta e3 / m in (0,1) scan
log('\n=== scan over b in [-6,12], h in (h_min, h_min+40]: two-real-root orbits only')
cnt = 0; four = 0; worst = dict(s=np.inf, e3=0, mlo=np.inf, mhi=-np.inf, a1min=np.inf)
for b in np.linspace(-6, 12, 91):
    r, hv = crit(b); hmin = hv[-1]
    for dh in np.concatenate([np.logspace(-6, 1.6, 120)]):
        h = hmin + dh
        rt = xroots(b, h)
        if rt is None:
            four += 1; continue
        a1, a2, a3, a4 = rt
        E = ellparams(*rt)
        cnt += 1
        worst['s'] = min(worst['s'], (a1 + a2) / (a1 - a2))
        worst['a1min'] = min(worst['a1min'], a1)
        worst['e3'] = max(worst['e3'], abs((a1 + a2) * (a3 ** 2 + a4 ** 2 - a1 * a2) - 16) / 16)
        worst['mlo'] = min(worst['mlo'], E['m']); worst['mhi'] = max(worst['mhi'], E['m'])
log('orbits: %d (four-real-root cases skipped: %d) | min (a1+a2)/(a1-a2) = %.3e (>0 <=> a1>|a2| <=> b1>b2) | min a1 = %.3e | '
    'max rel |(a1+a2)(a3^2+a4^2-a1 a2) - 16| = %.1e | m range [%.3e, %.12f]' % (cnt, four, worst['s'], worst['a1min'], worst['e3'], worst['mlo'], worst['mhi']))

# ---------------- time direction identity: beta^(1/3) d_omega = F/(2 zeta sqrt(omega_F)), gamma > 0, both signs of d_omega
log('\n=== time direction')
rng = np.random.default_rng(3)
mx = 0
for _ in range(1000):
    gam = 10 ** rng.uniform(-3, 3); F = 10 ** rng.uniform(-3, 3); wF = 10 ** rng.uniform(0, 3); dw = rng.choice([-1, 1]) * 10 ** rng.uniform(-3, 1)
    beta = 3 * gam * F ** 2 / (32 * wF ** 3 * dw ** 3)
    zeta = (4 * F / (3 * gam)) ** (1 / 3) * wF ** 0.5
    lhs = np.cbrt(beta) * dw; rhs_ = F / (2 * zeta * np.sqrt(wF))
    mx = max(mx, abs(lhs / rhs_ - 1))
    assert lhs > 0
log('gamma>0: beta^(1/3) d_omega = F/(2 zeta sqrt(w_F)) > 0 for both signs of d_omega: max rel dev %.1e over 1000 random sets' % mx)
# verify scaled EOM from the physical RWA Hamiltonian by finite differences (gamma>0 and gamma<0)
for gs in (1, -1):
    gam = 0.7 * gs; F = 1.3; wF = 5.0; dw = 0.4 * gs
    beta = 3 * gam * F ** 2 / (32 * wF ** 3 * dw ** 3); bpar = 1 / np.cbrt(beta)
    zeta = np.cbrt(4 * F / (3 * gam)) * wF ** 0.5
    H = lambda q0, p0: -0.5 * dw * (q0 ** 2 + p0 ** 2) + 3 * gam / (32 * wF ** 2) * (q0 ** 2 + p0 ** 2) ** 2 - F * q0 / (2 * np.sqrt(wF))
    Q, P = 0.8, -0.3; q0, p0 = zeta * Q, zeta * P; e = 1e-6
    q0dot = (H(q0, p0 + e) - H(q0, p0 - e)) / (2 * e); p0dot = -(H(q0 + e, p0) - H(q0 - e, p0)) / (2 * e)
    rate = np.cbrt(beta) * dw          # dtau/dt
    X = Q * Q + P * P - bpar
    log('gamma sign %+d: dtau/dt = %+.4f ; (dQ0/dt)/rate = %.8f vs P X = %.8f ; (dP0/dt)/rate = %.8f vs -Q X + 1 = %.8f'
        % (gs, rate, q0dot / zeta / rate, P * X, p0dot / zeta / rate, -Q * X + 1))

# ---------------- region where Eq. (14) has four real roots (Eq. (15) not applicable)
r, hv = crit(b27)
log('\n=== beta=2/27: h_min %.6f h_saddle %.6f h_max %.6f' % (hv[2], hv[0], hv[1]))
for h in (0.05, 0.1, 0.2):
    co = np.array([1., 0., -2 * (b27 ** 2 + 4 * h), -16., (b27 ** 2 + 4 * h) ** 2 - 16 * b27])
    log('h=%.3f roots of Eq.(14): %s' % (h, np.round(np.roots(co), 6)))
