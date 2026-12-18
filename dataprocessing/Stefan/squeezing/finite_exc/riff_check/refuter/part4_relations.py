"""Part 4: exact relations against the ODE-free truth B on all test orbits (significant components only),
plus reproduction of the earlier agent's monostable table rows at their exact h = h_min + dh."""
import numpy as np, os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from core import *

OUT = os.path.dirname(os.path.abspath(__file__))
LOG = open(os.path.join(OUT, 'part4_output.txt'), 'w')
def log(*a):
    s = ' '.join(str(x) for x in a); print(s); LOG.write(s + '\n'); LOG.flush()

R = json.load(open(os.path.join(OUT, 'part1_results.json')))
M = np.array(R['M']); Mf = M.astype(float)
W = dict(pr=0, up=0, cell=0, corr=0, imagA=0, imagF=0)
near = []
for r in R['rows']:
    b, h = r['b'], r['h']
    E = ellparams(*xroots(b, h)); q = E['q']
    B = groundB(E, b, h, M); z = B['z']; F = formulas(E, M)
    sig = np.abs(z) > 1e-6 * np.abs(z).max()
    W['pr'] = max(W['pr'], np.abs((F['printed'][sig] / z[sig]) * (1 + (-q) ** Mf[sig]) - 1).max())
    W['up'] = max(W['up'], np.abs((F['user_paper'][sig] / z[sig]) * (-q) ** Mf[sig] - 1).max())
    W['cell'] = max(W['cell'], np.abs(F['user_cell'][sig] / z[sig] - 1).max())
    W['corr'] = max(W['corr'], np.abs(F['corrected'][sig] / z[sig] - 1).max())
    W['imagA'] = max(W['imagA'], r['zA_imag']); W['imagF'] = max(W['imagF'], np.abs(F['corrected'].imag).max())
    if q > 0.3:
        i1 = np.where(M == -1)[0][0]; ip = np.where(M == 1)[0][0]
        near.append((r['lab'], b, h, q, abs(F['printed'][i1] / z[i1]), abs(F['printed'][i1] / F['printed'][ip]), abs(z[i1] / z[ip]),
                     np.sign(F['printed'][i1].real) != np.sign(z[i1].real)))
log('vs truth B, components |z_m| > 1e-6 max|z|, |m|<=6, all %d orbits:' % len(R['rows']))
log('  max |printed*(1+(-q)^m)/true - 1|      = %.1e' % W['pr'])
log('  max |userpaper*(-q)^m/true - 1|         = %.1e' % W['up'])
log('  max |user-cell-pole/true - 1|           = %.1e' % W['cell'])
log('  max |corrected/true - 1|                = %.1e' % W['corr'])
log('  max |Im z| truth A (rel. to max|z|) %.1e ; max |Im| corrected formula %.1e' % (W['imagA'], W['imagF']))
log('near-separatrix orbits (q>0.3): |printed z_-1|/|true z_-1| (claimed "too small by q"), printed |z_-1/z_+1|, true |z_-1/z_+1|, sign flipped')
for x in near:
    log('  %-6s b=%.3f h=%.3g q=%.3f : %.3f  %.3f  %.3f  %s' % x)

log('\nEarlier agent monostable table rows recomputed at exact h = h_min + dh (truth B):')
agent = {(0.5, 2.0): [0.1376, 0.5039, 1.383, 0.04688, 5.791e-4, 5.359e-6],
         (0.1, 0.3): [0.01935, 0.1231, 0.5853, 0.1465, 7.714e-3, 3.037e-4],
         (-1.0, 0.5): [0.01602, 0.1223, 0.7006, 0.05054, 6.368e-4, 6.015e-6]}
for (b, dh), vals in agent.items():
    _, hv = crit(b); h = hv[-1] + dh
    E = ellparams(*xroots(b, h)); Ms = np.array([-3, -2, -1, 1, 2, 3]); z = np.abs(groundB(E, b, h, Ms)['z'])
    log('  b=%.1f h=%.6f q=%.4e : %s | max rel dev from agent %.1e' % (b, h, E['q'], ' '.join('%.4g' % x for x in z),
        max(abs(a / c - 1) for a, c in zip(vals, z))))
