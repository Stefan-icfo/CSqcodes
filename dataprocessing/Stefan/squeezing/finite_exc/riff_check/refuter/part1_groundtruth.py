"""Part 1: ground truths A (ODE + Gauss-Legendre on dense output) and B (ODE-free theta quadrature)
versus the closed forms, over a broad test set incl. hard cases. |m| <= 6."""
import numpy as np, json, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from core import *
from scipy.special import ellipj

OUT = os.path.dirname(os.path.abspath(__file__))
LOG = open(os.path.join(OUT, 'part1_output.txt'), 'w')
def log(*a):
    s = ' '.join(str(x) for x in a); print(s); LOG.write(s + '\n'); LOG.flush()

M = np.array([-6, -5, -4, -3, -2, -1, 1, 2, 3, 4, 5, 6])
b27 = (27 / 2) ** (1 / 3)
cases = []
r, hv = crit(b27); hmin, hsad, hmax = hv[2], hv[0], hv[1]
log('beta=2/27: b=%.12f  stationary Q=%s  h=%s' % (b27, r, hv))
for dh in [1e-6, 1e-4, 1e-2]:
    cases.append((b27, hmin + dh, 'b27 small dh=%g' % dh))
for h in [-3.0, -2.52, -2.10, -1.68, -1.26, -0.84, -0.30, -0.05, -1e-2, -1e-3, -1e-4, -1e-6]:
    cases.append((b27, h, 'b27'))
for dh in [1e-3, 0.05]:
    cases.append((b27, hmax + dh, 'b27 outer near hmax'))
for h in [0.5, 1.0, 5.0]:
    cases.append((b27, h, 'b27 outer'))
for b, hl in [(0.5, [1e-4, 0.5, None, 5.0]), (0.1, [1e-4, None, 2.0]), (-1.0, [1e-3, None, 3.0]),
              (-3.0, [0.1, 2.0, 20.0]), (1.85, [0.01, 1.0, 4.0]), (5.0, [0.5, 'sad-1e-3', 'sad-1e-6', 'max+0.01', 'max+5'])]:
    rr, hh = crit(b)
    for x in hl:
        if x is None:
            h = {0.5: 0.956, 0.1: -0.502, -1.0: 0.105}[b]
        elif isinstance(x, str):
            h = {'sad-1e-3': hh[0] - 1e-3, 'sad-1e-6': hh[0] - 1e-6, 'max+0.01': hh[1] + 0.01, 'max+5': hh[1] + 5}[x]
        else:
            h = hh[-1] + x
        cases.append((b, h, 'b=%g' % b))

rows = []
worst = dict(corrA=0, corrB=0, AB=0)
for (b, h, lab) in cases:
    t0 = time.time()
    rt = xroots(b, h)
    if rt is None:
        log('SKIP four real roots', b, h); continue
    E = ellparams(*rt)
    A = groundA(b, h, M)
    B = groundB(E, b, h, M)
    F = formulas(E, M)
    zA, zB = A['z'], B['z']
    scale = np.abs(zA).max()
    sig = np.abs(zA) > 1e-6 * scale            # "not negligible"
    relA = np.abs(F['corrected'] - zA) / np.abs(zA)
    relB = np.abs(F['corrected'] - zB) / np.abs(zB)
    absA = np.abs(F['corrected'] - zA).max() / scale
    dAB = np.abs(zA - zB).max() / scale
    # identities
    a1, a2, a3, a4 = rt
    Xs = A['Qstart'] ** 2 - b
    T8 = 8 * E['K'] / np.sqrt(E['b1'] * E['b2'])
    tp = np.sqrt(E['b1'] * E['b2']) * A['nodes'] / 2
    cn = ellipj(tp, E['m'])[1]
    Xcn = (E['A'] - E['B'] * cn) / (E['C'] + E['D'] * cn)
    q = E['q']
    with np.errstate(all='ignore'):
        rat_pr = (F['printed'] / zA).real
        pred_pr = 1 / (1 + (-q) ** M.astype(float))
        rat_up = (F['user_paper'] / zA).real
        pred_up = (-q) ** (-M.astype(float))
    row = dict(b=b, h=h, lab=lab, a1=a1, a2=a2, a3=a3, a4=a4, b1=E['b1'], b2=E['b2'], m=E['m'], mp=E['mp'],
               m_plus_mp_minus1=E['m'] + E['mp'] - 1, m_direct=E['m_direct'],
               K=E['K'], Kp=E['Kp'], q=q, v1=E['v1'], v2=E['v2'],
               a3_vieta=a3 + (a1 + a2) / 2, a1_gt_abs_a2=bool(a1 > abs(a2)), b1_gt_b2=bool(E['b1'] > E['b2']),
               Xstart_minus_a2=Xs - a2, T_A=A['T'], T_up_rel=abs(A['T_up'] - A['T']) / A['T'], T_B=B['T'],
               T8_rel=abs(T8 - A['T']) / A['T'], TB_rel=abs(B['T'] - A['T']) / A['T'],
               closure=A['closure'], r12=A['r12'], r13=A['r13'], hdrift=A['hdrift'],
               Xcn_maxdiff=np.abs(Xcn - A['X']).max(), area=A['area'], NB=B['N'], convB=B['conv'],
               dAB=dAB, corr_relA_max=relA[sig].max(), corr_relB_max=relB[sig].max(), corr_absA=absA,
               corr_imag=np.abs(F['corrected'].imag).max(), zA_imag=np.abs(zA.imag).max() / scale,
               ratio_m1_over_p1=abs(zA[M == -1][0] / zA[M == 1][0]),
               printed_ratio_dev=np.max(np.abs(rat_pr - pred_pr) / np.abs(pred_pr)),
               printed_relerr_p1=abs(F['printed'][M == 1][0] / zA[M == 1][0] - 1), q_over_1mq=q / (1 - q),
               printed_absrelerr_m1=abs(abs(F['printed'][M == -1][0]) / abs(zA[M == -1][0]) - 1),
               printed_signed_relerr_m1=abs(F['printed'][M == -1][0] / zA[M == -1][0] - 1),
               userpaper_ratio_dev=np.max(np.abs(rat_up / pred_up - 1)),
               usercell_rel=np.max(np.abs(F['user_cell'][sig] / zA[sig] - 1)),
               zA=[float(x) for x in zA.real], zB=[float(x) for x in zB.real], zcorr=[float(x) for x in F['corrected'].real],
               zprinted=[float(x) for x in F['printed'].real], sig=[bool(x) for x in sig], z0=float(A['z0'].real),
               time=time.time() - t0)
    rows.append(row)
    worst['corrA'] = max(worst['corrA'], row['corr_relA_max']); worst['corrB'] = max(worst['corrB'], row['corr_relB_max'])
    worst['AB'] = max(worst['AB'], dAB)
    log('%-22s b=%7.4f h=%12.8f a1=%8.4f a2=%8.4f a3=%8.4f a4=%9.2e m=%.6f q=%.4e | TA-T8 %.1e TB %.1e Tup %.1e | '
        'clos %.0e r12 %.0e r13 %.0e Xcn %.0e | A-B %.1e NB=%d | corr relA %.1e relB %.1e absA %.1e | '
        'pr/true dev %.1e up dev %.1e cell %.1e | area %.3f | z-1/z+1 %.3g'
        % (lab, b, h, a1, a2, a3, a4, E['m'], q, row['T8_rel'], row['TB_rel'], row['T_up_rel'], row['closure'],
           row['r12'], row['r13'], row['Xcn_maxdiff'], dAB, B['N'], row['corr_relA_max'], row['corr_relB_max'], absA,
           row['printed_ratio_dev'], row['userpaper_ratio_dev'], row['usercell_rel'], A['area'], row['ratio_m1_over_p1']))
    log('     m:      ' + ' '.join('%10d' % x for x in M))
    log('     |zA|    ' + ' '.join('%10.3e' % abs(x) for x in zA))
    log('     relcorr ' + ' '.join('%10.1e' % x for x in relA))
    log('     printed ' + ' '.join('%10.3e' % x for x in F['printed'].real))
    log('     true    ' + ' '.join('%10.3e' % x for x in zA.real))

log('\nWORST over test set (significant components |z|>1e-6 max|z|): corrected vs A %.2e, vs B %.2e; A vs B (abs/max) %.2e'
    % (worst['corrA'], worst['corrB'], worst['AB']))
json.dump(dict(rows=rows, worst=worst, M=M.tolist()), open(os.path.join(OUT, 'part1_results.json'), 'w'), indent=1, default=float)
