"""Can a dataset calibrate itself?  At low drive the driven spectrum away from the tone is the
undriven spectrum, so fitting the thermal lineshape to the lowest-drive rows (tone masked) gives an
Area_th, Gamma and f0 that belong to the same acquisition as the driven data -- no separate thermal
run, no drift between them.  Compared here against the dedicated thermal run."""
import os, sys, numpy as np
import kerr_fit as K

SEEDS = (-2.5, 0.0, 2.5)

for lab in (sys.argv[1:] or ["7", "1"]):
    d = [x for x in K.DATASETS if x[0].startswith(lab + " ")][0]
    _, db, bg, ids, th_id, grp, opts = d
    x, spec, drives, x_th, y_th, ts = K.cached(os.path.basename(db)[:-3], db, bg, list(ids), th_id)
    th = K.fit_thermal_kerr_cached(d[0], x_th, y_th)
    fF, gt = K.find_tone(x, spec)
    df = (x - fF) * 1e3
    G0 = th["Gamma"] / 1e3
    print("\n=== %s ===" % d[0])
    print("  dedicated thermal run %d: f0=%.6f MHz  Gamma=%.1f Hz  Area=%.5g W"
          % (th_id, th["f0"] / 1e6, th["Gamma"], th["area_W"]))
    print("%9s %14s %10s %12s %9s %9s" %
          ("drive_uV", "f0 (MHz)", "Gamma(Hz)", "Area (W)", "dArea/A", "df0 (Hz)"))
    for k in np.argsort(drives)[:4]:
        y = spec[k].copy()
        # mask the tone AND its mirror image about f0, so the cut is symmetric in (f - f0) and
        # cannot by itself bias the asymmetry the fit is trying to measure
        w = max(6 * gt, 4 * G0)
        d_f0 = (x - th["f0"] / 1e6) * 1e3
        off = (fF - th["f0"] / 1e6) * 1e3             # tone offset from f0, kHz
        m = (np.abs(d_f0 - off) > w) & (np.abs(d_f0 + off) > w)
        if m.sum() < 500:
            print("  too few points after masking"); break
        try:
            t2 = K.fit_thermal_kerr_cached("%s_self%d" % (d[0], drives[k]), x[m], y[m], seeds=SEEDS)
        except Exception as e:
            print("%9d  failed %r" % (drives[k], e)); continue
        print("%9d %14.6f %10.1f %12.5g %9.3f %9.1f"
              % (drives[k], t2["f0"] / 1e6, t2["Gamma"], t2["area_W"],
                 t2["area_W"] / th["area_W"] - 1, t2["f0"] - th["f0"]))
