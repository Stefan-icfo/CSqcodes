import numpy as np, os, kerr_fit as K
lab, db, bg, ids, th_id, grp, opts = [d for d in K.DATASETS if d[0].startswith("8 ")][0]
x, spec, drives, x_th, y_th, ts = K.cached(os.path.basename(db)[:-3], db, bg, ids, th_id)
th = K.fit_thermal_kerr(x_th, y_th)
f0, G = th["f0"]/1e6, th["Gamma"]/1e3
fF, gt = K.find_tone(x, spec)
dw = (fF - f0)*1e3
y_th_fW = (y_th[:len(x)] if len(y_th) >= len(x) else np.pad(y_th,(0,len(x)-len(y_th)),mode="edge"))*1e15
df = (x - fF)*1e3
print("fF=%.6f f0=%.6f dw=%.2f kHz  Gamma=%.3f kHz  gtone=%.3f kHz" % (fF, f0, dw, G, gt))
print("%9s %6s %8s  %s" % ("drive", "ncand", "sig", "candidate positions (kHz, by height)"))
for k in np.argsort(drives):
    if drives[k] < opts.get("drive_min_uV", 0): continue
    pos, ht, nz = K.detect_satellites(df, spec[k]*1e15, gt, y_th_fW, -dw, G, 5.0)
    s = ht[0]/nz if len(pos) else 0.0
    print("%9.0f %6d %8.1f  %s" % (drives[k], len(pos), s,
          " ".join("%+.1f" % p for p in pos[:6])))
