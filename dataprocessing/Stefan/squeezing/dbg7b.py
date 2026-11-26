import numpy as np, os, kerr_fit as K
lab, db, bg, ids, th_id, grp, opts = [d for d in K.DATASETS if d[0].startswith("7 ")][0]
x, spec, drives, x_th, y_th, ts = K.cached(os.path.basename(db)[:-3], db, bg, ids, th_id)
th = K.fit_thermal_kerr_cached(lab, x_th, y_th); f0, G = th["f0"]/1e6, th["Gamma"]/1e3
fF, gt = K.find_tone(x, spec); dw = (fF-f0)*1e3; df = (x-fF)*1e3
y_th_fW = (y_th[:len(x)] if len(y_th) >= len(x) else np.pad(y_th,(0,len(x)-len(y_th)),mode="edge"))*1e15
print("opts", opts)
print("fF=%.6f f0=%.6f dw=%+.3f kHz Gamma=%.4f gtone=%.4f" % (fF, f0, dw, G, gt))
print("%9s %6s %8s  %s" % ("drive", "log10", "sig", "top candidates (kHz), height/noise"))
det = {}
for k in np.argsort(drives):
    if drives[k] < opts.get("drive_min_uV", 0):
        continue
    pos, ht, nz = K.detect_satellites(df, spec[k]*1e15, gt, y_th_fW, -dw, G, opts.get("snr", 5.0))
    det[k] = (pos, ht, nz)
    print("%9.0f %6.2f %8.1f  %s" % (drives[k], np.log10(drives[k]), (ht[0]/nz if len(pos) else 0),
          " ".join("%+.1f(%.0f)" % (p, h/nz) for p, h in list(zip(pos, ht))[:8])))

# where does the walk break?
sig = {k: (v[1][0]/v[2] if len(v[0]) else 0.0) for k, v in det.items()}
order = [k for k in np.argsort(drives) if k in det]
seed = max(sig, key=lambda k: sig[k])
print("\nseed row: drive=%.0f log10=%.2f pos=%+.2f sig=%.1f"
      % (drives[seed], np.log10(drives[seed]), det[seed][0][0], sig[seed]))
for direction in (+1, -1):
    ref = abs(det[seed][0][0]); i = order.index(seed) + direction
    print("  walking %s from seed:" % ("up" if direction > 0 else "down"))
    while 0 <= i < len(order):
        k = order[i]
        got = K._pick(det[k][0], det[k][1], ref, growing=(direction > 0), by="height")
        w = np.abs(det[k][0])
        lo, hi = (ref*0.6, ref*2.2) if direction > 0 else (ref*(-0.2), ref*1.4)
        if got is None:
            print("     BREAK at drive=%.0f log10=%.2f  ref=%.2f  window=[%.2f,%.2f]  cands=%s"
                  % (drives[k], np.log10(drives[k]), ref, max(lo, 0), hi,
                     " ".join("%.2f" % v for v in w[:8])))
            break
        print("     drive=%9.0f log10=%.2f  ref=%6.2f -> pick %+7.2f" % (drives[k], np.log10(drives[k]), ref, got[0]))
        ref = abs(got[0]); i += direction
