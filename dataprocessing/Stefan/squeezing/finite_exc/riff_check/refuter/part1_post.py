import numpy as np, json, os
OUT = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(OUT, 'part1_results.json')))
M = np.array(R['M']); rows = R['rows']
LOG = open(os.path.join(OUT, 'part1_post_output.txt'), 'w')
def log(*a):
    s = ' '.join(str(x) for x in a); print(s); LOG.write(s + '\n')

log('case | q | max dev of printed/true from 1/(1+(-q)^m) [sig comps] | m=+1 printed relerr vs q/(1-q) | '
    'm<0 |printed|/|true| range | sign flips odd m<0 | userpaper/true vs (-q)^-m | usercell rel | a2<0')
allprdev = []; minrat = 1e9; maxrat = 0
for r in rows:
    zA = np.array(r['zA']); zp = np.array(r['zprinted']); zc = np.array(r['zcorr']); sig = np.array(r['sig']); q = r['q']
    pred = 1 / (1 + (-q) ** M.astype(float))
    dev = np.abs(zp[sig] / zA[sig] / pred[sig] - 1).max()
    allprdev.append(dev)
    neg = sig & (M < 0)
    absrat = np.abs(zp[neg] / zA[neg])
    flips = [int(m) for m in M[neg] if np.sign(zp[M == m][0]) != np.sign(zA[M == m][0])]
    log('%-20s b=%6.3f h=%12.8f q=%.4e | %.1e | %.4e vs %.4e | %.2e..%.2e | flips %s | a2<0 %s'
        % (r['lab'], r['b'], r['h'], q, dev, r['printed_relerr_p1'], r['q_over_1mq'], absrat.min(), absrat.max(), flips, r['a2'] < 0))
    minrat = min(minrat, r['ratio_m1_over_p1']); maxrat = max(maxrat, r['ratio_m1_over_p1'])
log('max over cases of |printed/true / (1/(1+(-q)^m)) - 1| on significant comps: %.2e' % max(allprdev))
log('|z-1|/|z+1| range over my test set: %.3g .. %.3g' % (minrat, maxrat))
log('all a1>|a2|:', all(r['a1_gt_abs_a2'] for r in rows), ' all b1>b2:', all(r['b1_gt_b2'] for r in rows),
    ' max|a3+(a1+a2)/2| %.1e' % max(abs(r['a3_vieta']) for r in rows), ' max|Xstart-a2| %.1e' % max(abs(r['Xstart_minus_a2']) for r in rows),
    ' max|m+mp-1| %.1e' % max(abs(r['m_plus_mp_minus1']) for r in rows), ' all area<0:', all(r['area'] < 0 for r in rows))
log('max T8 rel (vs ODE) %.1e ; max TB rel %.1e ; max Xcn-Xode %.1e' % (max(r['T8_rel'] for r in rows), max(r['TB_rel'] for r in rows), max(r['Xcn_maxdiff'] for r in rows)))
log('max |m_direct-m| %.1e' % max(abs(r['m_direct'] - r['m']) for r in rows))
# agent table reproduction
agent = {(-3.0, 'b27'): [1.160e-3, 2.076e-2, 0.2785, 0.1502, 6.042e-3, 1.821e-4],
         (-1.26, 'b27'): [0.2610, 0.6557, 1.188, 0.6239, 0.1808, 0.03779],
         (-0.05, 'b27'): [0.5984, 0.7354, 0.5282, 0.3090, 0.2517, 0.1198],
         (0.956, 'b=0.5'): [0.1376, 0.5039, 1.383, 0.04688, 5.791e-4, 5.359e-6],
         (-0.502, 'b=0.1'): [0.01935, 0.1231, 0.5853, 0.1465, 7.714e-3, 3.037e-4],
         (0.105, 'b=-1'): [0.01602, 0.1223, 0.7006, 0.05054, 6.368e-4, 6.015e-6]}
agent_pr = {(-3.0, 'b27'): [4.9e-13, 1.2e-8, 2.1e-4, 0.1503, 6.042e-3, 1.821e-4],
            (-1.26, 'b27'): [1.3e-5, 9.0e-4, 0.0457, 0.6480, 0.1806, 0.03779],
            (-0.05, 'b27'): [0.0040, 0.0249, 0.1217, 0.3802, 0.2432, 0.1206],
            (0.956, 'b=0.5'): [1.9e-10, 6.4e-7, 1.6e-3, 0.04693, 5.791e-4, 5.359e-6],
            (-0.502, 'b=0.1'): [4.0e-10, 9.3e-7, 1.6e-3, 0.1469, 7.714e-3, 3.037e-4],
            (0.105, 'b=-1'): [2.7e-12, 3.7e-8, 3.9e-4, 0.05057, 6.368e-4, 6.015e-6]}
sel = [-3, -2, -1, 1, 2, 3]
log('\nReproduction of the earlier agent test table (|z_m| ODE/true; |printed|):')
for r in rows:
    key = (round(r['h'], 3), r['lab'])
    if key in agent:
        zA = np.array(r['zA']); zp = np.array(r['zprinted'])
        mine = [abs(zA[M == m][0]) for m in sel]; minep = [abs(zp[M == m][0]) for m in sel]
        dev = max(abs(a / b - 1) for a, b in zip(agent[key], mine))
        devp = max(abs(a / b - 1) for a, b in zip(agent_pr[key], minep))
        log('%s h=%g q=%.4g' % (r['lab'], r['h'], r['q']))
        log('   mine |z|      ' + ' '.join('%10.4g' % x for x in mine) + '   max rel dev from agent table %.1e' % dev)
        log('   mine |printed|' + ' '.join('%10.4g' % x for x in minep) + '   max rel dev from agent table %.1e' % devp)
