"""Raw driven-ladder heatmap, same colour scale as kerr_fit.plot_ridge, no fit markers -> heatmaps/heatmap_<label>.png
usage: python heatmap_raw.py [dataset number, default 10]"""
import os, sys, numpy as np, matplotlib.pyplot as plt
import kerr_fit as kf

n = sys.argv[1] if len(sys.argv) > 1 else "10"
label, db, bg, ids, th, g, o = [d for d in kf.DATASETS if d[0].split()[0] == n][0]
ids = list(ids)
z = np.load(os.path.join(kf.CACHE, "%s_%d-%d_bg%d_psd.npz" % (os.path.basename(db)[:-3], ids[0], ids[-1], bg)))
x, spec, drives = z["x"], z["spec"], z["drives"]
fF = kf.find_tone(x, spec)[0]
s = spec * 1e15
k = max(1, s.shape[1] // 1200)
s = s[:, :s.shape[1] // k * k].reshape(s.shape[0], -1, k).mean(2)
fig, ax = plt.subplots(figsize=(12, 8))
im = ax.imshow(s, aspect="auto", origin="lower", cmap="plasma", vmin=0, vmax=np.percentile(s, 99.5), interpolation="nearest",
               extent=[(x[0] - fF) * 1e3, (x[-1] - fF) * 1e3, np.log10(drives.min()), np.log10(drives.max())])
fig.colorbar(im, ax=ax, pad=0.015, extend="max").set_label("PSD (fW/Hz)")
lo, hi = kf.temp_range_K(float(z["th_ts"]))
ax.set(xlabel="f - f$_F$ (kHz)", ylabel="log10(drive uV)", title="Dataset #%s, T = %.0f mK" % (n, 1e3 * (lo + hi) / 2))
plt.tight_layout()
os.makedirs(os.path.join(kf.HERE, "heatmaps"), exist_ok=True)
plt.savefig(os.path.join(kf.HERE, "heatmaps", "heatmap_%s.png" % label.replace(" ", "_")), dpi=140)
