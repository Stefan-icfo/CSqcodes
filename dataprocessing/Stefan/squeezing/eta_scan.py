import numpy as np, os, time, kerr_fit as K
lab, db, bg, ids, th_id, grp, opts = K.DATASETS[0]
x, spec, drives, x_th, y_th, ts = K.cached(os.path.basename(db)[:-3], db, bg, ids, th_id)
T = .5 * sum(K.temp_range_K(ts))
print("eta_max   Gamma(Hz)     eta      beta(Hz)    area(W)      K_th(Hz)      rss     secs", flush=True)
for em in (15, 30, 60, 120):
    t0 = time.time()
    r = K.fit_thermal_kerr(x_th, y_th, eta_max=em, G_fix_kHz=0.444)
    kth = r["beta"] * K.h * r["f0"] / (K.kB * T)
    print("%7d  %9.1f  %8.3f  %10.1f  %.5g  %9.1f  %8.4g  %6.0f"
          % (em, r["Gamma"], r["eta"], r["beta"], r["area_W"], kth, r["rss"], time.time() - t0), flush=True)
