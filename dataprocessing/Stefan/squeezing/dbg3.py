import numpy as np, os, kerr_fit as K
lab, db, bg, ids, th_id, grp, opts = [d for d in K.DATASETS if d[0].startswith("3 ")][0]
x, spec, drives, x_th, y_th, ts = K.cached(os.path.basename(db)[:-3], db, bg, ids, th_id)
th = K.fit_thermal_kerr(x_th, y_th); f0, G = th["f0"]/1e6, th["Gamma"]/1e3
fF, gt = K.find_tone(x, spec); dw = (fF-f0)*1e3; df = (x-fF)*1e3
y_th_fW = (y_th[:len(x)] if len(y_th) >= len(x) else np.pad(y_th,(0,len(x)-len(y_th)),mode="edge"))*1e15
print("fF=%.6f f0=%.6f dw=%+.2f kHz Gamma=%.3f gtone=%.3f" % (fF, f0, dw, G, gt))
print("%9s %8s  %s" % ("drive", "sig", "top candidates (kHz)"))
for k in np.argsort(drives):
    pos, ht, nz = K.detect_satellites(df, spec[k]*1e15, gt, y_th_fW, -dw, G, 5.0)
    print("%9.0f %8.1f  %s" % (drives[k], (ht[0]/nz if len(pos) else 0),
          " ".join("%+.1f" % p for p in pos[:7])))
