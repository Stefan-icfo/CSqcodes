"""Entry point: independent refutation checks of PRL 122, 254301 Suppl. Eqs. (10)-(21) (zeta = 1).
core.py                      : roots, elliptic parameters, closed forms, ground truths A/B, complex Jacobi
part1_groundtruth.py         : truth A (DOP853 + Gauss-Legendre on dense output) and B (ODE-free theta quadrature) vs formulas, 41 orbits, |m|<=6
part1_post.py                : printed/true relations, m=+1 errors, sign flips, earlier-agent table reproduction
part2_poles.py               : complex-argument Jacobi Laurent data, argument-principle pole counts, residues, contour integrals
part2b_ode_continuation.py   : Jacobi-free pole identification by complex-time continuation of Eq. (10)
part3_misc.py                : asymptotic rates, small-orbit scaling, a1>|a2| scan, time direction, four-real-root band
part4_relations.py           : exact relations vs truth B on all orbits; earlier-agent monostable rows at exact h
Outputs: part*_output.txt, part*_results.json in this folder."""
import runpy, os
here = os.path.dirname(os.path.abspath(__file__))
for f in ['part1_groundtruth.py', 'part1_post.py', 'part2_poles.py', 'part2b_ode_continuation.py', 'part3_misc.py', 'part4_relations.py']:
    print('\n######## ' + f); runpy.run_path(os.path.join(here, f), run_name='__main__')
