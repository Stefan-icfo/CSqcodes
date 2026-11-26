"""pre-compute a pinned thermal fit (label, Gamma in kHz) so the table scripts find it in the cache"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import kerr_fit as K
lab, G = sys.argv[1], float(sys.argv[2])
d = [x for x in K.DATASETS if x[0] == lab][0]
x, spec, drives, x_th, y_th, ts = K.cached(os.path.basename(d[1])[:-3], d[1], d[2], list(d[3]), d[4])
th = K.fit_thermal_kerr_cached(lab, *K.thermal_override(lab, x_th, y_th), G_fix_kHz=G)
print(lab, G, "f0 %.6f MHz eta %.3f area %.4g fW" % (th["f0"] / 1e6, th["eta"], th["area_W"] * 1e15))
