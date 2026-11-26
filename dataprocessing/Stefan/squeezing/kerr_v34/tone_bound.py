"""Bound on the drive-tone dilution by FFT bin averaging (avg_num = n), for the rows that set K+.  The stored PSD is
(mean |FFT| over n native bins)^2/(50 rbw); a Hann line on a native bin (|X| = 0.5, 1, 0.5) then comes out
(sum|X|)^2/(n sum|X|^2) = 2.67/n of its power, the thermal line pi/4 of its own, so a fully coherent tone makes n_d too
small and K too large by D = (pi/4) n/2.67 = 0.29 n (0.27 n half a bin off).  Only the tone power in the central averaged
bin can be such a line: C_max = 1 + f_c (D - 1), f_c = central-bin power / tone power used for n_d; C_mid takes the
neighbour level as skirt inside the central bin.  Also: satellite/foldover K with the same thermal run (foldover_summary)."""
import os, sys, sqlite3, numpy as np, pandas as pd
W = os.path.dirname(os.path.abspath(__file__)); SQ = os.path.dirname(W); sys.path.insert(0, SQ)
import kerr_fit as K

FOLD = {"7 v8 1074": ("B v8 1160", 9.13), "8 v8 1381": ("G v8 1297", 19.42), "10 v11 2948": ("A v11 3034", 3.49)}
S = pd.read_csv(os.path.join(SQ, "kerr_summary.csv")).set_index("label")


def avg_num(db, rid):
    c = sqlite3.connect("file:%s?mode=ro" % db.replace("\\", "/"), uri=True)
    t = c.execute("SELECT result_table_name FROM runs WHERE run_id=?", (rid,)).fetchone()[0]
    q = lambda col: np.array(c.execute('SELECT freq_param, %s FROM "%s" WHERE %s IS NOT NULL' % (col, t, col)).fetchall(), float)
    p, v = q("avg_avg_psd_nodrive"), q("V_fft_avg_avg")
    p, v = p[np.argsort(p[:, 0])], v[np.argsort(v[:, 0])]
    return np.median(np.diff(p[:, 0])) / np.median(v[:, 1] ** 2 / (50 * p[:, 1]))


print("%-12s %5s %6s | %-34s | %5s %5s %5s | %4s | %9s %9s | %s" % ("ladder", "n", "D", "tone profile, bins -2..+2 (median)",
                                                                    "f_c", "f_nb", "P3/Pn", "rows", "C_mid", "C_max", "satellite/foldover K"))
for lab in ("1 v2 951", "7 v8 1074", "8 v8 1381", "9 v8 1708", "10 v11 2948"):
    d = [x for x in K.DATASETS if x[0] == lab][0]
    x, spec, drives, x_th, y_th, ts = K.cached(os.path.basename(d[1])[:-3], d[1], d[2], list(d[3]), d[4])
    r = pd.read_csv(os.path.join(SQ, "rowdata", "rows_%s.csv" % lab.replace(" ", "_")), skiprows=1)
    r = r[r.in_K_mean == 1]
    n = avg_num(d[1], list(d[3])[len(d[3]) // 2])
    Dk = 0.2945 * n
    fF, _ = K.find_tone(x, spec); i0 = int(np.argmin(abs(x - fF))); df = np.median(np.diff(x)) * 1e6
    yth = y_th[:len(x)] if len(y_th) >= len(x) else np.pad(y_th, (0, len(x) - len(y_th)), mode="edge")
    prof, fc, fnb, p3 = [], [], [], []
    for _, q in r.iterrows():
        z = (spec[int(np.argmin(abs(drives - q.drive_uV)))] - yth) * 1e15
        w = z[i0 - 2:i0 + 3]; prof.append(w / w[2])
        Pn = q.area_tone_fW
        fc.append(z[i0] * df / Pn); fnb.append(max(z[i0] - 0.5 * (z[i0 - 1] + z[i0 + 1]), 0) * df / Pn); p3.append(z[i0 - 1:i0 + 2].sum() * df / Pn)
    fc, fnb = np.median(fc), np.median(fnb)
    fo = FOLD.get(lab)
    print("%-12s %5.1f %6.2f | %-34s | %5.2f %5.2f %5.2f | %4d | %9.2f %9.2f | %s" % (
        lab, n, Dk, " ".join("%6.3f" % v for v in np.median(prof, 0)), fc, fnb, np.median(p3), len(r),
        1 + fnb * (Dk - 1), 1 + fc * (Dk - 1), "%.1f / %.2f = %.1f (run %s)" % (S.K_hz[lab], fo[1], S.K_hz[lab] / fo[1], fo[0]) if fo else ""))
