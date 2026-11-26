import os, numpy as np
from scipy.signal import find_peaks
import kerr_fit as K
d = [x for x in K.DATASETS if x[0] == "10 v11 2948"][0]
x, spec, drives, x_th, y_th, _ = K.cached(os.path.basename(d[1])[:-3], d[1], d[2], list(d[3]), d[4])
fF, gt = K.find_tone(x, spec)
y_th_fW = (y_th[:len(x)] if len(y_th) >= len(x) else np.pad(y_th, (0, len(x) - len(y_th)), mode="edge")) * 1e15
spec, y_th_fW = K.notch_fixed_lines(x, spec, y_th_fW, fF, **d[6]["notch_lines"])
df = (x - fF) * 1e3; db = abs(df[1] - df[0]); nsm = int(0.4 / db)
print("span %.1f kHz, edge used %.1f" % (df[-1] - df[0], (df[-1] - df[0]) * 0.5 - 1))
for k in np.argsort(drives)[::-1][:6]:
    sm = np.convolve(spec[k] * 1e15 - y_th_fW, np.ones(nsm) / nsm, "same")
    m = np.abs(df) > 1.0
    pk, pr = find_peaks(np.where(m, sm, -1e9), prominence=1.0, distance=int(1.0 / db))
    top = pk[np.argsort(sm[pk])[::-1][:4]]
    print("%6.0f uV:" % drives[k], "  ".join("%+6.2f kHz (%.1f)" % (df[i], sm[i]) for i in top))
