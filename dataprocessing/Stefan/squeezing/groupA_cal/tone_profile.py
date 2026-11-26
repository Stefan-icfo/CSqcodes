"""bg- and thermal-subtracted drive-tone profile around fF, bin by bin, for the rows that enter K
usage: python tone_profile.py "5 v5 4" 4   (dataset label, half-width in bins)"""
import os, sys, re, numpy as np, pandas as pd
SQ = r"C:\Users\sforstner\csqcodes\dataprocessing\Stefan\squeezing"
sys.path.insert(0, SQ)
import kerr_fit as K
lab, nb = sys.argv[1], int(sys.argv[2])
d = [x for x in K.DATASETS if x[0] == lab][0]
x, spec, drives, x_th, y_th, ts = K.cached(os.path.basename(d[1])[:-3], d[1], d[2], list(d[3]), d[4])
r = pd.read_csv(os.path.join(SQ, "rowdata", "rows_%s.csv" % lab.replace(" ", "_")), skiprows=1)
use = set(r.drive_uV[r.in_K_mean == 1].round())
fF, g = K.find_tone(x, spec); i0 = int(np.argmin(abs(x - fF)))
yth = (y_th[:len(x)] if len(y_th) >= len(x) else np.pad(y_th, (0, len(x) - len(y_th)), mode="edge"))
print("%s  bin %.3f Hz  fF %.6f MHz  (columns: bins -%d..+%d, as fraction of the peak bin; then sum/peak over +-%d and +-200 bins)" % (lab, np.median(np.diff(x)) * 1e6, fF, nb, nb, nb))
for k in range(len(drives)):
    if round(drives[k]) not in use and k % 6:
        continue
    z = (spec[k] - yth) * 1e15
    w = z[i0 - nb:i0 + nb + 1]; pk = z[i0]
    big = z[i0 - 200:i0 + 201].sum()
    print("%6d uV %s %s  peak %9.4g fW/Hz  sum/peak %.2f  wide %.2f" % (drives[k], "*" if round(drives[k]) in use else " ",
          " ".join("%5.2f" % v for v in w / pk), pk, w.sum() / pk, big / pk))
