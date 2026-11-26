"""Each satellite against [H]'s absolute prediction I(upper/lower) = (A_th/2) cosh2phi (cosh2phi +/- 1), cosh2phi = (a+b)/(2 sqrt(ab)),
a = u - dw, b = 3u - dw, with u, dw and A_th as the pipeline uses them (thermal reference, rows that set K, both satellites)."""
import os, re, numpy as np, pandas as pd
SQ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for lab in ("7 v8 1074", "8 v8 1381", "9 v8 1708", "10 v11 2948", "1 v2 951", "6 v5 66"):
    p = os.path.join(SQ, "rowdata", "rows_%s.csv" % lab.replace(" ", "_"))
    G, dw, f0, A, nb = [float(v) for v in re.findall(r"=([-0-9.e+]+)", open(p).readline())]
    d = pd.read_csv(p, skiprows=1)
    r = d[(d.in_K_mean == 1) & (d.n_sidebands == 2)]
    if r.empty:
        r = d[(d.valid == 1) & (d.n_sidebands == 2)]
    a, b = r.u_kHz - dw, 3 * r.u_kHz - dw
    c = (a + b) / (2 * np.sqrt(a * b))
    up_m, lo_m = np.pi * r.I_plus_fW * r.Gsat_kHz * 1e3, np.pi * r.I_minus_fW * r.Gsat_kHz * 1e3
    up_p, lo_p = A / 2 * c * (c + 1), A / 2 * c * (c - 1)
    print("%-12s rows %2d | upper: measured/predicted %5.2f (%.2f-%.2f) | lower: %6.2f (%.2f-%.2f) | ratio upper/lower measured %5.1f, predicted %5.1f" % (
        lab, len(r), np.median(up_m / up_p), (up_m / up_p).min(), (up_m / up_p).max(), np.median(lo_m / lo_p), (lo_m / lo_p).min(),
        (lo_m / lo_p).max(), np.median(up_m / lo_m.replace(0, np.nan)), np.median(up_p / lo_p)))
