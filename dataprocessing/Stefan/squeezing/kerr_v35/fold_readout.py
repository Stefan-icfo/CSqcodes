"""Readout linearity from the foldover traces.  On the backbone the frequency pull df = f_pk - f0 = K n is a measure of the
squared amplitude that needs no readout, so V_pk/sqrt(df) is the readout gain: constant while the charge sensor is linear,
falling once it compresses.  Compared with the pull u = K n_d that the satellite ladders reach at the same gates.
Reads foldover_rows.json / foldover_summary.csv (foldover_fit.py) and SQ/rowdata (satellite ladders)."""
import os, json, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

W = os.path.dirname(os.path.abspath(__file__)); SQ = os.path.dirname(W)
R = json.load(open(os.path.join(SQ, "foldover_rows.json")))
F = pd.read_csv(os.path.join(SQ, "foldover_summary.csv")).set_index("label")
PAIR = [("A v11 3034", ["10 v11 2948"], "D, v11: foldover gcs 0.95748 V, ladder 0.95685 V"),
        ("B v8 1160", ["7 v8 1074"], "B, v8: foldover gcs 0.82187 V, ladder 0.82192 V"),
        ("G v8 1297", ["8 v8 1381", "9 v8 1708"], "C, v8: foldover gcs 0.87177 V, ladders 0.87164/0.87160 V"),
        ("P v4 1", ["3 v4 29", "4 v4 152", "5 v5 4", "6 v5 66", "1 v2 951"], "A, v4: foldover gcs 0.96666 V, ladders 0.96664-0.96666 V")]
lad = {l: pd.read_csv(os.path.join(SQ, "rowdata", "rows_%s.csv" % l.replace(" ", "_")), skiprows=1) for p in PAIR for l in p[1]}
fig, ax = plt.subplots(1, 4, figsize=(18, 4.6))
for a, (fl, labs, t) in zip(ax, PAIR):
    d = R[fl]; df = (np.array(d["fpk"]) - F.f0_bb[fl]) / 1e3; v = np.array(d["Rpk"]) * 1e6; amp = np.array(d["amp"])
    ok = df > 0.02 * df.max()
    x = np.sqrt(np.clip(df, 0, None))
    lo = ok & (x <= np.quantile(x[ok], 0.4))                      # gain from the lowest 40 % of the pulls
    g = np.median(v[lo] / x[lo])
    comp = v / (g * x)
    on = df[ok & (comp < 0.8)]
    sat = on.min() if on.size else np.nan
    print("%-11s traces %2d  pull %.2f-%.1f kHz  V_pk %.0f-%.0f uV  gain/linear at max pull %.2f  20%% compression from pull %.1f kHz" % (
        fl, len(df), df[ok].min(), df.max(), v.min(), v.max(), comp[ok][np.argmax(df[ok])], sat))
    for l in labs:
        r = lad[l]; u = r.u_kHz[r.in_K_mean == 1]; uv = r.u_kHz[r.valid == 1]
        print("      %-12s satellite pull u: rows that set K %.1f-%.1f kHz, all valid rows %.1f-%.1f kHz" % (l, u.min(), u.max(), uv.min(), uv.max()))
        a.axvspan(u.min(), u.max(), color="0.85", lw=0)
    a.semilogx(df[ok], comp[ok], "o", color="#2a78d6", ms=6, mec="white", mew=0.6)
    a.axhline(1, color="0.4", lw=0.8, ls="--"); a.axhline(0.8, color="C3", lw=0.8, ls=":")
    a.set(xlabel="backbone pull $f_{pk}-f_0$ (kHz), $\\propto$ amplitude$^2$", ylabel=r"readout gain $V_{pk}/\sqrt{f_{pk}-f_0}$, relative",
          ylim=(0, 1.6), xlim=(1, 1000), title="%s\ncryostat %.0f mK" % (t, F["T"][fl] * 1e3))
    a.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: "%g" % v))
    a.title.set_fontsize(8.5)
ax[0].text(0.02, 0.03, "grey band: pull u of the satellite rows that set K", transform=ax[0].transAxes, fontsize=7.5, color="0.35")
fig.suptitle("Foldover traces: peak response V_pk against the backbone pull (readout-independent); 1 = linear readout", fontsize=11)
fig.tight_layout(); fig.savefig(os.path.join(W, "fold_readout.png"), dpi=130)
print("wrote", os.path.join(W, "fold_readout.png"))
