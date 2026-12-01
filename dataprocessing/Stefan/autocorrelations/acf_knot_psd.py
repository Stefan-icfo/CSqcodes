# -*- coding: utf-8 -*-
"""True-sample (1716.6 Sa/s) spectra and field ACFs of the demod-4 trace runs.  The demod bandwidth is ~1 MHz, so a
mechanical line anywhere within it folds into the +-858 Hz band of the true samples.  Per run: knot series per burst
(clock phase of max variance), Hann-windowed PSD (NS knots per segment) normalised to the variance, complex ACF.
Cache acf_knot_psd.npz."""
import os, sys, numpy as np
import acf_core as A

FK, NB, NS, NC = 109863.28125 / 64, 64, 256, 40
SETS = {"v3 380-385 autocorr 138 MHz": ("CD12_B5_F4v3.db", range(380, 386)),
        "v3 388-391 backg 130 MHz": ("CD12_B5_F4v3.db", range(388, 392)),
        "v6 301-310 'backg' (d4 136.4 MHz)": ("CD12_B5_F4v6.db", range(301, 311)),
        "v7 45-54 'backg' (d4 136.4 MHz)": ("CD12_B5_F4v7.db", range(45, 55))}
CACHE = "acf_knot_psd.npz"
MAXS = int(sys.argv[1]) if len(sys.argv) > 1 else 1200000


def knots(d):
    for i, j in d["bursts"]:
        z = d["x"][i:j] + 1j * d["y"][i:j]
        b = ((np.arange(j - i) * d["dt"] * FK) % 1 * NB).astype(int)
        p = np.bincount(b, np.abs(z - z.mean()) ** 2, NB) / np.bincount(b, None, NB)
        kn = np.round((np.arange(int((j - i) * d["dt"] * FK) - 1) + (np.argmax(p) + .5) / NB) / (FK * d["dt"])).astype(int)
        zk = z[kn[kn < j - i]]
        if len(zk) >= NS:
            yield zk - zk.mean()


def per_run(db, r):
    d = A.load(db, r, maxsamp=MAXS)
    w = np.hanning(NS); P, C, n, v = 0, 0, 0, []
    for zk in knots(d):
        v.append(np.mean(np.abs(zk) ** 2))
        for s in range(0, len(zk) - NS + 1, NS // 2):
            P = P + np.abs(np.fft.fft(zk[s:s + NS] * w)) ** 2; n += 1
        C = C + np.array([np.mean(np.conj(zk[:len(zk) - k]) * zk[k:]) for k in range(NC)]) * len(zk)
    P = np.fft.fftshift(P / n) / (w ** 2).sum() / FK
    C = C / C[0]
    return dict(P=P / np.mean(v), C=C, var=np.mean(v), nseg=n)


Z = dict(np.load(CACHE)) if os.path.exists(CACHE) and __name__ == "__main__" else {}
for lab, (db, runs) in (SETS.items() if __name__ == "__main__" else ()):
    for r in runs:
        k = "%s_%d" % (db, r)
        if k + "_P" in Z:
            continue
        try:
            o = per_run(db, r)
        except Exception as ex:
            print(k, "skipped:", ex, flush=True); continue
        Z.update({k + "_" + q: v for q, v in o.items()})
        np.savez(CACHE, **Z)
        print(k, "var %.3g  segs %d  |rho_1| %.3f  rho_1 %s  P min/max %.3f %.3f" % (
            o["var"], o["nseg"], abs(o["C"][1]), np.round(o["C"][1], 3), o["P"].min() / np.median(o["P"]), o["P"].max() / np.median(o["P"])), flush=True)
