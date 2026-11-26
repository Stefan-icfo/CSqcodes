# -*- coding: utf-8 -*-
"""Energy ACF of same-configuration demodtimetrace blocks, out to long lags.

Over 0-2 ms C_E drops from 1 to ~0.34 between the first lags (white noise through the demod
filter) and then sits on a flat plateau, so a 1/e time fires on the step and means nothing.  The
reproducible structure is the plateau: its level P and its decay time tau_p, fitted here as

    C_E(t)/C_E(lag 1) = P exp(-t/tau_p) + c      for t > 0.1 ms

per run, then compared across the runs of each block.
"""
import json, sys, time, warnings, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import acf_core as A
warnings.filterwarnings("ignore")

CFG, OUT = "acf_configs.json", "acf_energy_long.json"
NBLOCK, NRUN, TLONG = 3, 15, 100e-3


def plateau(t, P, s, c):
    return P * np.exp(-t / abs(s)) + c


cfgs = json.load(open(CFG))[:NBLOCK]
fig, axs = plt.subplots(2, NBLOCK, figsize=(5.2 * NBLOCK, 8.0))
axs = np.atleast_2d(axs)
out = {}
for bi, cfg in enumerate(cfgs):
    db = cfg["db"]
    runs = cfg["runs"][:: max(1, len(cfg["runs"]) // NRUN)][:NRUN]
    rows, curves, t0 = [], [], time.time()
    for run in runs:
        try:
            d = A.load_fast(db, run)
        except Exception:
            continue
        nl = int(TLONG / d["dt"])
        E = d["x"] ** 2 + d["y"] ** 2
        ce = A.acf_stack(E, d["bursts"], nl).mean(0).real
        if not np.isfinite(ce[1]) or ce[1] <= 0:
            continue
        lag = np.arange(nl) * d["dt"]
        y = ce / ce[1]
        m = lag > 0.1e-3
        k = max(1, int(m.sum()) // 1500)
        try:
            p, _ = curve_fit(plateau, lag[m][::k], y[m][::k], p0=(0.3, 0.02, 0.0), maxfev=20000)
        except Exception:
            continue
        rows.append(dict(run=run, P=float(p[0]), tau_p=float(abs(p[1])), c=float(p[2]),
                         step=float(y[2])))
        curves.append((lag, y))
    if not rows:
        continue
    P = np.array([r["P"] + r["c"] for r in rows])
    tp = np.array([r["tau_p"] for r in rows])
    st = np.array([r["step"] for r in rows])
    print("\n=== %s  ch06=%.5f  osc0=%.4f MHz  %d runs  (%.1f min)"
          % (db, cfg["ch06"], cfg["osc0"] / 1e6, len(rows), (time.time() - t0) / 60))
    print("   level just after the step : %.3f +- %.3f   (%.1f%% spread)"
          % (st.mean(), st.std(), 100 * st.std() / st.mean()))
    print("   plateau decay time tau_p  : %.2f +- %.2f ms  (%.1f%% spread)"
          % (tp.mean() * 1e3, tp.std() * 1e3, 100 * tp.std() / tp.mean()))
    out["%s:%s" % (db, cfg["ch06"])] = dict(nrun=len(rows), step=float(st.mean()),
                                            step_sd=float(st.std()), tau_p=float(tp.mean()),
                                            tau_p_sd=float(tp.std()), per_run=rows)
    lab = "%s  ch06=%.5f V\nosc0=%.3f MHz, %d runs" % (
        db.split("_F4")[1][:4].strip("."), cfg["ch06"], cfg["osc0"] / 1e6, len(rows))
    ax = axs[0, bi]
    for lag, y in curves:
        ax.plot(lag * 1e3, y, "-", color="0.7", lw=0.5)
    L = min(len(c[0]) for c in curves)
    mean = np.mean([c[1][:L] for c in curves], 0)
    ax.plot(curves[0][0][:L] * 1e3, mean, "-", color="C3", lw=1.8, label="mean")
    ax.set_xscale("log"); ax.set_xlim(curves[0][0][1] * 1e3, TLONG * 1e3)
    ax.set_ylim(-0.25, 1.05); ax.axhline(0, color="0.6", lw=0.8)
    ax.set_xlabel("lag (ms, log)", fontsize=10); ax.set_ylabel(r"$C_E$ / $C_E$(lag 1)", fontsize=10)
    ax.set_title(lab, fontsize=9); ax.legend(fontsize=8); ax.grid(alpha=0.3, which="both")
    ax = axs[1, bi]
    ax.plot(st, tp * 1e3, "o", ms=5)
    ax.set_xlabel("level after the step", fontsize=10)
    ax.set_ylabel(r"plateau decay $\tau_p$ (ms)", fontsize=10)
    ax.set_title(r"$\tau_p$ = %.1f $\pm$ %.1f ms, level %.3f $\pm$ %.3f"
                 % (tp.mean() * 1e3, tp.std() * 1e3, st.mean(), st.std()), fontsize=9)
    ax.grid(alpha=0.3)
    sys.stdout.flush()
json.dump(out, open(OUT, "w"), indent=1)
fig.tight_layout(); fig.savefig("acf_energy_long.png", dpi=150)
print("\nwrote acf_energy_long.png,", OUT)
