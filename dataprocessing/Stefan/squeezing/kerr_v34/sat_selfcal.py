"""Thermal calibration from the satellites alone, [H] SM Eqs. S15/S26 (weak damping): I+ - I- = A0 cosh2phi, I+ + I- = A0 cosh^2 2phi,
so A0 = (I+ - I-)^2/(I+ + I-) is the undriven thermal area the driven row implies, and cosh2phi = (I+ + I-)/(I+ - I-) needs no f0.
With omega_j: u = omega_j sinh2phi, dw = omega_j (2 sinh2phi - cosh2phi).  Per row of SQ/rowdata (own references); everything
here is a ratio to the pipeline, so independent of the assumed temperature."""
import os, re, numpy as np, pandas as pd
SQ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
S = pd.read_csv(os.path.join(SQ, "kerr_summary.csv")).set_index("label")
print("%-12s %4s | %-21s | %-21s | %-26s | %-18s | %s" % ("ladder", "rows", "R meas / R pred", "A0(sat)/A_th(ref)",
                                                         "slope of A0(sat) vs drive", "dw: thermal | sat", "K(sat-cal)/K"))
for lab in S.index:
    p = os.path.join(SQ, "rowdata", "rows_%s.csv" % lab.replace(" ", "_"))
    G, dw, f0, A, nb = [float(v) for v in re.findall(r"=([-0-9.e+]+)", open(p).readline())]
    d = pd.read_csv(p, skiprows=1)
    r = d[(d.valid == 1) & (d.n_sidebands == 2) & (d.I_minus_fW > 0) & (d.I_plus_fW > 0)].copy()
    if len(r) < 2:
        print("%-12s %4d | too few two-sided rows" % (lab, len(r))); continue
    ap, am = np.pi * r.I_plus_fW * r.Gsat_kHz * 1e3, np.pi * r.I_minus_fW * r.Gsat_kHz * 1e3     # areas, fW
    hi, lo = np.maximum(ap, am), np.minimum(ap, am)
    A0 = (hi - lo) ** 2 / (hi + lo)
    c2 = (hi + lo) / (hi - lo); s2 = np.sqrt(c2 ** 2 - 1)
    usat, dwsat = r.wsat_kHz * s2, r.wsat_kHz * (2 * s2 - c2)
    ksat = usat / (r.area_tone_fW / A0 * nb)                    # same (nbar+1/2) as the pipeline row
    kpipe = r.u_kHz / r.n_d
    sl = np.polyfit(np.log(r.drive_uV), np.log(A0), 1)[0]
    print("%-12s %4d | %5.2f-%5.2f / %5.1f-%5.1f | %6.2f (%.2f-%.2f)    | %+5.2f (A0 x%4.1f over ladder) | %+6.2f | %+6.1f..%+6.1f | %.2f (%.2f-%.2f)" % (
        lab, len(r), (hi / lo).min(), (hi / lo).max(), r.R_pred.replace(0, np.nan).min(), r.R_pred.replace(0, np.nan).max(),
        np.median(A0 / A), (A0 / A).min(), (A0 / A).max(), sl, A0.max() / A0.min(), dw, dwsat.min(), dwsat.max(),
        np.median(ksat / kpipe), (ksat / kpipe).min(), (ksat / kpipe).max()))
