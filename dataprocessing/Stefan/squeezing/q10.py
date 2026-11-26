import numpy as np, os
import kerr_fit as K
lab, db, bg, ids, th_id, grp, opts = [d for d in K.DATASETS if d[0].startswith("7 ")][0]
x, spec, drives, x_th, y_th, ts = K.cached(os.path.basename(db)[:-3], db, bg, list(ids), th_id)
fF, gt = K.find_tone(x, spec)
df = (x - fF) * 1e3
print("background-subtracted rows, dataset 7: level far from the mode (fW/Hz)")
print("%9s %14s %14s" % ("drive_uV", "median(all)", "median(|df|>50kHz)"))
far = np.abs(df) > 50
for k in range(0, len(drives), max(1, len(drives)//8)):
    r = spec[k] * 1e15
    print("%9d %14.4g %14.4g" % (drives[k], np.median(r), np.median(r[far])))
pk = np.max(spec[len(drives)//2]) * 1e15
print("\npeak of a mid-ladder row for scale: %.4g fW/Hz" % pk)
