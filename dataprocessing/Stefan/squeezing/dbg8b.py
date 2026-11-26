import numpy as np, os, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, kerr_fit as K
from scipy.optimize import curve_fit
lab, db, bg, ids, th_id, grp, opts = [d for d in K.DATASETS if d[0].startswith("8 ")][0]
x, spec, drives, x_th, y_th, ts = K.cached(os.path.basename(db)[:-3], db, bg, ids, th_id)
th = K.fit_thermal_kerr(x_th, y_th); f0, G = th["f0"]/1e6, th["Gamma"]/1e3
fF, gt = K.find_tone(x, spec); dw = (fF-f0)*1e3; df = (x-fF)*1e3
sel = [k for k in np.argsort(drives) if drives[k] >= 6310][:6]
fig, axs = plt.subplots(2, 3, figsize=(16, 7))
for ax, k in zip(np.ravel(axs), sel):
    row = spec[k]*1e15
    win = min(max(3*(81+G), 30*max(gt, abs(df[1]-df[0]))), (df[-1]-df[0])*0.5)
    m = np.abs(df) < win
    ax.plot(df[m], row[m], lw=.6, color="0.5")
    ax.set_title("drive %.0f uV   win=%.0f kHz" % (drives[k], win), fontsize=8)
    ax.set_yscale("log"); ax.tick_params(labelsize=7)
print("span=%.1f kHz  win=%.1f kHz  Gamma=%.2f  gtone=%.3f" % (df[-1]-df[0], win, G, gt))
plt.tight_layout(); plt.savefig("figs/dbg8_rows.png", dpi=110)
print("wrote figs/dbg8_rows.png")
