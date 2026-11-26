# -*- coding: utf-8 -*-
"""Is the 15 kHz driven-branch peak a satellite or a spur?

[H] Eq. (5): omega_j = sqrt(w1 w2) with w1,w2 proportional to gamma A^2, so a genuine satellite
moves with the drive, omega_j ~ A^2 ~ P^(1/3).  An instrumental spur sits at a fixed frequency
whatever the drive.  This finds, for every ring-up/ring-down run, the peak of the driven-branch
complex spectrum in 4-30 kHz and plots its frequency against the coherent drive power A^2/v_th.

Also records the peak asymmetry I(+)/I(-).  For a satellite pair [H] Eq. (12) gives
1/tanh^2(phi); for a single lab-frame spur offset from the drive the peak is one-sided.
"""
import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import acf_core as A

SMOOTH_MS, TRIM, NSIG, SEG = 20.0, 0.30, 5.0, 1 << 15
FLO, FHI = 4000.0, 30000.0
OUT = "acf_ring_peakscale.json"


def driven_segments(db, run):
    d = A.load_fast(db, run, maxsamp=2000000)
    z = d["x"] + 1j * d["y"]
    n = max(1, int(SMOOTH_MS * 1e-3 / d["dt"]))
    a = np.convolve(np.abs(z), np.ones(n) / n, "same")
    thr = 0.5 * (np.percentile(a, 5) + np.percentile(a, 95))
    hi = a > thr
    e = np.flatnonzero(np.diff(hi.astype(int)) != 0) + 1
    dr, un, amp = [], [], []
    for s, t in zip(np.r_[0, e], np.r_[e, len(z)]):
        if t - s < SEG:
            continue
        w = int((t - s) * TRIM)
        zz = z[s + w:t - w]
        if len(zz) < SEG:
            continue
        mu = zz.mean()
        dz = (zz - mu) * (np.exp(-1j * np.angle(mu)) if abs(mu) > 0 else 1.0)
        for _ in range(3):
            k = np.abs(dz) < NSIG * np.sqrt(np.mean(np.abs(dz) ** 2))
            dz = dz[k]
        (dr if hi[(s + t) // 2] else un).append(dz - dz.mean())
        if hi[(s + t) // 2]:
            amp.append(abs(mu))
    return d["dt"], dr, un, (np.mean(amp) if amp else np.nan)


def cpsd(vs, dt):
    w = np.hanning(SEG)
    P, n = np.zeros(SEG), 0
    for v in vs:
        for i in range(len(v) // SEG):
            P += np.abs(np.fft.fft(v[i * SEG:(i + 1) * SEG] * w)) ** 2
            n += 1
    if n == 0:
        return None, None
    P /= n * (w ** 2).sum() / dt
    f = np.fft.fftfreq(SEG, dt)
    o = np.argsort(f)
    return f[o], P[o]


groups = {k: v for k, v in json.load(open("acf_groups.json")).items() if "ringupringdown" in k}
rows = []
print("%-24s %-30s %6s %10s %10s %9s %9s"
      % ("db", "group", "run", "A^2/vth", "f_peak(Hz)", "I+/I-", "contrast"))
for key, runs in sorted(groups.items()):
    db = key.split("|", 1)[0]
    for run in runs:
        try:
            dt, dr, un, amp = driven_segments(db, run)
        except Exception:
            continue
        if not dr or not un or not np.isfinite(amp):
            continue
        vth = np.mean([np.mean(np.abs(u) ** 2) for u in un]) / 2.0
        f, D = cpsd([v / np.sqrt(vth) for v in dr], dt)
        _, U = cpsd([v / np.sqrt(vth) for v in un], dt)
        if D is None or U is None:
            continue
        sm = lambda P: np.convolve(P, np.ones(5) / 5, "same")
        D, U = sm(D), sm(U)
        band = (np.abs(f) > FLO) & (np.abs(f) < FHI)
        i = int(np.argmax(D[band]))
        fp = float(f[band][i])
        wj = abs(fp)
        pk = lambda P, fc, bw=400.0: float(P[(f > fc - bw) & (f < fc + bw)].max())
        ip, im = pk(D, +wj), pk(D, -wj)
        rows.append(dict(db=db, group=key.split("|", 1)[1], run=run, A2=float(amp ** 2 / vth),
                         f_peak=fp, wj=wj, Ip=ip, Im=im, ratio=float(ip / im) if im > 0 else np.nan,
                         contrast=float(pk(D, wj) / pk(U, wj))))
        print("%-24s %-30s %6d %10.3f %10.1f %9.2f %9.1f"
              % (db[:24], key.split("|", 1)[1][:30], run, rows[-1]["A2"], fp,
                 rows[-1]["ratio"], rows[-1]["contrast"]))
json.dump(rows, open(OUT, "w"), indent=1)

a = np.array([r["A2"] for r in rows])
w = np.array([r["wj"] for r in rows])
fig, ax = plt.subplots(1, 2, figsize=(12, 4.4))
for key in sorted({r["group"] for r in rows}):
    m = [i for i, r in enumerate(rows) if r["group"] == key]
    ax[0].plot(a[m], w[m] * 1e-3, "o", ms=5, label=key[:30])
ax[0].set_xlabel(r"coherent drive power $A^2/v_{\rm th}$", fontsize=11)
ax[0].set_ylabel(r"peak frequency (kHz)", fontsize=11)
ax[0].set_title(r"satellite would scale as $A^2$; a spur does not", fontsize=10)
ax[0].legend(fontsize=6); ax[0].grid(alpha=0.3)
ax[1].hist(w * 1e-3, bins=40)
ax[1].set_xlabel("peak frequency (kHz)", fontsize=11)
ax[1].set_ylabel("runs", fontsize=11)
ax[1].set_title("distribution of peak frequency over %d runs" % len(rows), fontsize=10)
ax[1].grid(alpha=0.3)
fig.tight_layout(); fig.savefig("acf_ring_peakscale.png", dpi=150)
print("\n%d runs: f_peak = %.1f .. %.1f Hz, median %.1f, spread %.1f Hz"
      % (len(w), w.min(), w.max(), np.median(w), w.std()))
print("A^2 spans %.3g .. %.3g (factor %.1f)" % (a.min(), a.max(), a.max() / max(a.min(), 1e-9)))
print("wrote acf_ring_peakscale.png, %s" % OUT)
