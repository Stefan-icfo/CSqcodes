"""pinned thermal fit of one dataset with the eta limit raised (default 15): is K_th at the limit?"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import kerr_fit as K
lab, G, cap = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
d = [x for x in K.DATASETS if x[0] == lab][0]
x, spec, drives, x_th, y_th, ts = K.cached(os.path.basename(d[1])[:-3], d[1], d[2], list(d[3]), d[4])
x_th, y_th = K.thermal_override(lab, x_th, y_th)
for kw in ({}, {"eta_max": cap}):
    th = K.fit_thermal_kerr_cached(lab, x_th, y_th, G_fix_kHz=G, **kw)
    print(lab, kw, "f0 %.6f MHz eta %.3f beta %.3f kHz K_th(50 mK) %.1f Hz area %.4g fW rss %.4g" % (
        th["f0"] / 1e6, th["eta"], th["beta"] / 1e3, th["beta"] * K.h * th["f0"] / (K.kB * 0.05), th["area_W"] * 1e15, th["rss"]), flush=True)
