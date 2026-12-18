import numpy as np, os, re
HERE = os.path.dirname(os.path.abspath(__file__))
d = np.loadtxt(os.path.join(HERE, 'riff_zm_table.csv'), delimiter=',')
b, h, m, zo, zp, zc, ep, ec = d.T
keys = sorted(set(zip(b, h)), key=lambda t: (-t[0], t[1]))
big = []
for bb, hh in keys:
    s = (b == bb) & (h == hh); zmax = zo[s].max()
    big += list(ec[s & (zo > 1e-3*zmax)])
print('max rel err corrected vs ODE, components > 1e-3 max|z|: %.1e' % max(big))
log = open(os.path.join(HERE, 'riff_supp_check_output.txt')).read()
q = {(float(a), float(c)): float(e) for a, c, e in re.findall(r'^\S+ b=([-\d.]+) h=([-\d.]+)  m_h=\S+  K\'/K=\S+  q=(\S+)', log, re.M)}
r = re.findall(r'\|z_-1\|/\|z_\+1\| = (\S+)', log); print('|z-1|/|z+1| range:', min(map(float, r)), max(map(float, r)))
sel = [(2.381102, -3.0), (2.381102, -1.26), (2.381102, -0.05), (0.5, 0.9562), (0.1, -0.5017), (-1.0, 0.1046)]
lines = ['case(b=beta^-1/3,h) q | m: |z_ODE| / |Eq21 printed| / |corrected|']
for bb, hh in sel:
    s = (abs(b - bb) < 1e-3) & (abs(h - hh) < 1e-3)
    qq = [v for k, v in q.items() if abs(k[0] - bb) < 1e-3 and abs(k[1] - hh) < 1e-3][0]
    cells = ['%+d: %.4g/%.3g/%.4g' % (mm, a, p, c) for mm, a, p, c in zip(m[s], zo[s], zp[s], zc[s]) if abs(mm) <= 3]
    lines.append('b=%.3f h=%.3f q=%.3g | ' % (bb, hh, qq) + '; '.join(cells))
open(os.path.join(HERE, 'test_table.txt'), 'w').write('\n'.join(lines)); print('\n'.join(lines))
