"""Thermal spectra (bg-subtracted, running mean to about equal relative noise, no fit) of the Kerr datasets -> thermal_spectra/thermal_spectra.pdf"""
import os, csv, numpy as np, matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import kerr_fit as kf

G = {r["label"].split()[0]: float(r["Gamma_kHz"]) for r in csv.DictReader(open(os.path.join(kf.HERE, "kerr_summary.csv")))}
RUNS = {}
for label, db, bg, ids, th, g, o in kf.DATASETS:
    ids = list(ids)
    z = np.load(os.path.join(kf.CACHE, "%s_%d-%d_bg%d_psd.npz" % (os.path.basename(db)[:-3], ids[0], ids[-1], bg)))
    RUNS.setdefault((db, th), [z["x_th"], z["y_th"] * 1e15, float(z["th_ts"]), []])[3].append("#" + label.split()[0])


def smooth(y, k):
    return np.convolve(y, np.ones(k) / k, mode="same")


def rel_noise(y):                                   # point-to-point scatter on the line / line height
    ys = smooth(y, max(5, len(y) // 300))
    h = ys.max() - np.median(ys)
    on = ys - np.median(ys) > 0.3 * h
    return 1.4826 * np.median(np.abs(np.diff(y)[on[1:] & on[:-1]])) / np.sqrt(2) / h


tgt = min(rel_noise(r[1]) for r in RUNS.values())
with PdfPages(os.path.join(kf.HERE, "thermal_spectra", "thermal_spectra.pdf")) as pdf:
    for x, y, ts, labs in RUNS.values():
        b = np.median(np.diff(x)) * 1e6
        kmax = max(1, int(1e3 * min(G[l[1:]] for l in labs) / b))   # window <= Gamma
        k = min(int(np.ceil((rel_noise(y) / tgt) ** 2)), kmax)
        n0 = rel_noise(y)
        y = smooth(y, k)[k:len(y) - k]; x = x[k:len(x) - k]
        print(labs, "bin %.0f Hz, k %d (%.0f Hz, cap %d), noise %.4f -> %.4f (target %.4f)" % (b, k, k * b, kmax, n0, n0 / np.sqrt(k), tgt))
        i = np.argmax(y)
        d = (x - x[i]) * 1e3
        fl = np.median(np.r_[y[:len(y) // 10], y[-len(y) // 10:]])
        m = np.where(y - fl > 0.03 * (y[i] - fl))[0]
        w = max(d[m].max() - d[m].min(), 4.0)
        zoom = (max(d[m].min() - 0.6 * w, d[0]), min(d[m].max() + 0.6 * w, d[-1]))
        fig = plt.figure(figsize=(11.7, 8.3))
        a = fig.add_axes((0.5 - 0.2 * 8.3 / 11.7, 0.25, 0.4 * 8.3 / 11.7, 0.4))
        a.plot(d, y, color="C0", lw=0.8, rasterized=True)
        a.set(xlim=zoom, ylim=(min(y.min(), 0), 1.08 * y.max()), xlabel="f - f$_0$ (kHz)", ylabel="PSD (fW/Hz)")
        lo, hi = kf.temp_range_K(ts)
        fig.suptitle("Dataset %s,  f$_0$ = %.2f MHz,  T = %.0f mK" % (" & ".join(labs), x[i], 1e3 * (lo + hi) / 2), x=0.5, y=0.7)
        pdf.savefig(fig, dpi=200); plt.close(fig)
