import os, numpy as np
import kerr_fit as K
for lab in ("1", "7"):
    d = [x for x in K.DATASETS if x[0].startswith(lab + " ")][0]
    _, db, bg, ids, th_id, grp, opts = d
    x, spec, drives, x_th, y_th, ts = K.cached(os.path.basename(db)[:-3], db, bg, list(ids), th_id)
    th = K.fit_thermal_kerr_cached(d[0], x_th, y_th)
    fF, gt = K.find_tone(x, spec)
    f0, G = th["f0"]/1e6, th["Gamma"]/1e3
    d0 = (x - f0)*1e3
    yth = (y_th[:len(x)] if len(y_th) >= len(x) else np.pad(y_th,(0,len(x)-len(y_th)),mode="edge"))*1e15
    o = np.argsort(drives)
    a, b = int(o[0]), int(o[1])            # two weakest drives, adjacent in time
    band = np.abs(d0) < 5*G
    r1 = np.median(np.abs(spec[a]*1e15 - yth)[band])
    r2 = np.median(np.abs(spec[a]*1e15 - spec[b]*1e15)[band])
    pk = yth[band].max()
    print("#%-3s Gamma=%.3f kHz  thermal peak=%.3g fW/Hz" % (lab, G, pk))
    print("     |driven(%duV) - THERMAL RUN| median in band = %.4g fW/Hz  (%.1f%% of peak)"
          % (drives[a], r1, 100*r1/pk))
    print("     |driven(%duV) - driven(%duV)|  median in band = %.4g fW/Hz  (%.1f%% of peak)"
          % (drives[a], drives[b], r2, 100*r2/pk))
    print("     ratio = %.1f" % (r1/r2))
