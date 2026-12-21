"""#1: is the drive only moving the weight of the undriven line (run 1185) around, or adding/removing weight? Driven rows and the undriven
line, background run subtracted, floor = median at |f - f0| = 90..110 kHz; weight = integral of (PSD - floor) over f - f0 = -80..+80 kHz (+-40 in filter mode),
tone core (|f - fF| < 0.3 kHz) left out. Segments relative to the sidebands. Writes sb1_tail.png, sb1_tail.json."""
import os, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sb_dk_fit as SB
LAB = "1 v2 951"
x, spec, drives, fF, gt, excl = SB.load(LAB)
_, db, bg, ids, tid, _, _ = [d for d in SB.KF.DATASETS if d[0] == LAB][0]
x_th, y_th = SB.KF.cached(os.path.basename(db)[:-3], db, bg, ids, tid)[3:5]
hd, rd = SB.rows_csv(LAB); f0 = hd["f0"]
import sys
d = (x - f0) * 1e3; dF = (fF - f0) * 1e3; bw = np.median(np.diff(d)) * 1e3          # kHz grid, bin width in Hz
REF = sys.argv[1] if len(sys.argv) > 1 else "1185"                                 # "1185" (reference run) or a ladder drive in uV
yu = (np.interp(d, (np.asarray(x_th) - f0) * 1e3, np.asarray(y_th)) if REF == "1185" else spec[int(np.argmin(np.abs(drives - float(REF))))]) * 1e15
LU = "undriven (run 1185)" if REF == "1185" else "ladder row %s µV" % REF
print("reference:", LU)
far, B = (np.abs(d) > 90), SB.SUMW or 80                                           # B: weight range (kHz), +-40 in filter mode
W = (np.abs(d) < B) & (np.abs(d - dF) > 0.3)


def excess(y):
    return np.where(W, y - np.nanmedian(y[far]), 0.0)


eu = excess(yu)
J = json.load(open(os.path.join(SB.HERE, "sb1_local.json")))["rows"]
segs = lambda w: [("below weak", -B, dF - w - 1), ("weak sb", dF - w - 1, dF - w + 1), ("between weak and tone", dF - w + 1, dF),
                  ("between tone and strong", dF, dF + w - 1), ("strong sb", dF + w - 1, dF + w + 1),
                  ("beyond, 1-10 kHz", dF + w + 1, dF + w + 10), ("beyond, >10 kHz", dF + w + 10, B)]
area = lambda e, a, b: float(np.sum(e[(d >= a) & (d < b)]) * bw)                   # fW
out = []
for r in J:
    k = int(np.argmin(np.abs(drives - r["V"] * 1e3))); ed = excess(spec[k] * 1e15); w = r["w0"]
    S = [(nm, area(ed, a, b), area(eu, a, b)) for nm, a, b in segs(w)]
    tot_d, tot_u = sum(s[1] for s in S), sum(s[2] for s in S)
    out.append(dict(V=r["V"], w=w, segs=S, tot_d=tot_d, tot_u=tot_u))
    print("%.2f mV w %5.2f | total driven/undriven %.3f (%.0f / %.0f fW) | " % (r["V"], w, tot_d / tot_u, tot_d, tot_u)
          + " | ".join("%s %+.0f" % (nm.split(",")[0][:12], (a_d - a_u)) for nm, a_d, a_u in S))
# ---- figure: four rows, spectra and cumulative weight ----
sel = [o for o in out if round(o["V"], 2) in (0.8, 1.65, 2.85, 4.92) or abs(o["V"] - 0.795) < 1e-3]
fig, ax = plt.subplots(2, len(sel), figsize=(4.2 * len(sel), 7.4), squeeze=False)
for j, o in enumerate(sel):
    k = int(np.argmin(np.abs(drives - o["V"] * 1e3))); y = spec[k] * 1e15; ed = excess(y); m = (d > -40) & (d < 60)
    a = ax[0, j]
    a.plot(d[m], np.where(np.abs(d[m] - dF) > 0.3, yu[m], np.nan), color="0.55", lw=0.7, label=LU)
    a.plot(d[m], np.where(np.abs(d[m] - dF) > 0.3, y[m], np.nan), color="C3", lw=0.7, label="driven")
    a.set(yscale="log", ylim=(0.2, 300), xlabel=r"$f-f_0$ (kHz)", title="#1 %.2f mV" % o["V"]); a.legend(fontsize=7)
    a = ax[1, j]
    a.plot(d, np.cumsum(eu) * bw / 1e3, color="0.55", label=LU)
    a.plot(d, np.cumsum(ed) * bw / 1e3, color="C3", label="driven")
    for xx in (dF - o["w"], dF, dF + o["w"]):
        a.axvline(xx, color="0.8", lw=0.8, ls=":")
    a.set(xlim=(-40, 60), xlabel=r"$f-f_0$ (kHz)", ylabel=r"cumulative weight ($10^3$ fW)" if j == 0 else None,
          title="total driven/undriven %.2f" % (o["tot_d"] / o["tot_u"])); a.legend(fontsize=7)
ax[0, 0].set_ylabel("PSD (fW/Hz)")
fig.tight_layout(); fig.savefig(os.path.join(SB.HERE, "sb1_tail_%s.png" % REF), dpi=120); plt.close(fig)
json.dump(out, open(os.path.join(SB.HERE, "sb1_tail_%s.json" % REF), "w"), indent=1)
