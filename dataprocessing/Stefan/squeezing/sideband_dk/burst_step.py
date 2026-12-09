"""#1 3.42 mV (run 1014): the step inside the run at burst ~83 (~58 s). Mean spectra before (bursts 10-79) and after (88-139), both sidebands
and the fixed 15 kHz line, against |f - f_tone|; difference before - after. usage: python burst_step.py [3418] -> burst_step_3418.png"""
import sys, os, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import burst_view as BV
drv = int(sys.argv[1]) if len(sys.argv) > 1 else 3418
D = BV.bursts(drv); df, Sg, w = D["df"], D["Sg"], D["w"]
Ab, Aa = Sg[10:80].mean(0), Sg[88:].mean(0); eb, ea = Sg[10:80].std(0) / np.sqrt(70), Sg[88:].std(0) / np.sqrt(52)
fig, ax = plt.subplots(2, 2, figsize=(13, 8.5)); ax = ax.flat
for a, (lo, hi), ttl in ((ax[0], (5.5, 10), "sidebands"), (ax[2], (13.5, 17), "the fixed 15 kHz line")):
    for s, ls, nm in ((1, "-", "upper"), (-1, "--", "lower")):
        m = (s * df > lo) & (s * df < hi); o = np.argsort(s * df[m])
        for y, c, lab in ((Ab, "C3", "before (bursts 10-79)"), (Aa, "C0", "after (88-139)")):
            a.plot((s * df[m])[o], y[m][o], ls, color=c, lw=1.1, label="%s, %s" % (nm, lab))
    a.set(xlabel="|f - f_tone| (kHz)", ylabel="signal (fW/Hz)", yscale="log", title="#1 %.2f mV: mean spectra, %s" % (drv / 1e3, ttl))
for a, (lo, hi) in ((ax[1], (5.5, 10)), (ax[3], (13.5, 17))):
    for s, c, nm in ((1, "C3", "upper"), (-1, "C0", "lower")):
        m = (s * df > lo) & (s * df < hi); o = np.argsort(s * df[m])
        a.errorbar((s * df[m])[o], (Ab - Aa)[m][o], np.hypot(eb, ea)[m][o], fmt=".-", color=c, ms=3, lw=0.8, elinewidth=0.6, label="%s side" % nm)
    a.axhline(0, color="0.6", lw=0.8); a.set(xlabel="|f - f_tone| (kHz)", ylabel="before - after (fW/Hz)", title="power lost at the step")
for a in ax:
    for x, c, lab in ((w, "k", r"$\omega_j$"), (15.035 / 2, "C2", "15.035/2"), (15.035, "C2", "15.035"), (2 * w, "k", r"2$\omega_j$")):
        if a.get_xlim()[0] < x < a.get_xlim()[1]:
            a.axvline(x, color=c, ls=":", lw=1, label=lab)
    a.legend(fontsize=7)
fig.suptitle("#1 (v2 951), fridge 34 mK, %.2f mV (run %d): step at burst ~83 of 140" % (drv / 1e3, D["rid"]))
fig.tight_layout(); fig.savefig(os.path.join(BV.HERE, "burst_step_%d.png" % drv), dpi=110); plt.close(fig)
