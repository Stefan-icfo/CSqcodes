"""Group A (#1, #3-#6): is there an outward shoulder beyond the strong sideband? Per tracked row (kerr_v37 rowdata): excess over the
far floor, aligned at the strong-sideband peak, normalised to it. Indicators: (outer - inner)/peak at +-(1.5..2.5) sideband widths,
level/peak at +3..6 and +6..10 kHz beyond the sideband (fixed spurious lines excluded). Writes sb_shoulder_A.png."""
import os, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sb_dk_fit as SB
LABS = ["1 v2 951", "3 v4 29", "4 v4 152", "5 v5 4", "6 v5 66"]
fig, ax = plt.subplots(1, len(LABS), figsize=(3.6 * len(LABS), 3.8), sharey=True)
for a, LAB in zip(ax, LABS):
    x, spec, drives, fF, gt, excl = SB.load(LAB); hd, rd = SB.rows_csv(LAB)
    df = (x - fF) * 1e3; far = np.abs((x - hd["f0"]) * 1e3) > 90
    ok = np.ones_like(df, bool)
    for lo, hi in excl:
        ok &= ~((df > lo - 0.3) & (df < hi + 0.3))
    print("%s (Gamma %.2f kHz)" % (LAB, hd["Gamma"]))
    sel = {}
    for r in rd:
        w, G, k = float(r["wsat_kHz"]), max(float(r["Gsat_kHz"]), 0.1), int(np.argmin(np.abs(drives - float(r["drive_uV"]))))
        y = spec[k] * 1e15; y = y - np.nanmedian(y[far])
        pk = lambda c: df[np.argmax(np.where((np.abs(df - c) < max(1.2, 2 * G)) & ok, y, -np.inf))]
        pu, pl = pk(w), pk(-w); s = 1 if np.interp(pu, df, y) >= np.interp(pl, df, y) else -1; p = pu if s > 0 else pl
        h = np.interp(p, df, y); xo = s * (df - p)                                    # outward coordinate from the strong sideband
        lv = lambda a_, b_: np.nanmean(y[(xo > a_) & (xo < b_) & ok]) / h
        S1 = lv(1.5 * G, 2.5 * G) - lv(-2.5 * G, -1.5 * G)
        print("  %6s uV w %5.2f G %.2f %s | (outer-inner)/peak %+.3f | level/peak +3..6 kHz %.3f, +6..10 %.3f | inside -2.5..-1.5 G %.3f" % (
            r["drive_uV"], w, G, "upper" if s > 0 else "LOWER", S1, lv(3, 6), lv(6, 10), lv(-2.5 * G, -1.5 * G)))
        for t in (3, 6, 9):
            if abs(w - t) < 1.2 and (t not in sel or abs(w - t) < abs(sel[t][0] - t)):
                sel[t] = (w, xo, y / h, ok)
    for i, t in enumerate(sorted(sel)):
        w, xo, yn, o = sel[t]; m = o & (xo > -8) & (xo < 25)
        a.plot(xo[m], yn[m], lw=0.7, color="C%d" % i, label=r"$\omega_j$ %.1f kHz" % w)
    a.set(yscale="log", ylim=(1e-3, 1.5), xlim=(-8, 25), xlabel="outward from the strong sideband (kHz)", title="#" + LAB.split()[0])
    a.legend(fontsize=7)
ax[0].set_ylabel("excess / sideband peak")
fig.tight_layout(); fig.savefig(os.path.join(SB.HERE, "sb_shoulder_A.png"), dpi=120); plt.close(fig)
