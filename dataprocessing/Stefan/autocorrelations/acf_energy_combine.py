# -*- coding: utf-8 -*-
"""Combine all demodtimetraces taken in the SAME configuration: is C_E consistent?

Configuration = the seven gate voltages plus the two mechanical oscillator frequencies, read from
the snapshot (acf_configs.py).  Within such a block every run is a repeat of the same
measurement, so the per-run energy ACFs should agree within their own scatter.  For each block
this computes, per run, the burst-averaged energy ACF C_E and field ACF |C_z|, normalises at the
first lag, and reports the run-to-run spread and the distribution of 1/e decay times.

A per-run PSD peak contrast is printed too: a block with no mechanical signal can still give a
beautifully consistent C_E (it is then just the detection chain), so consistency alone proves
nothing without it.
"""
import json, sys, time, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import acf_core as A

CFG = "acf_configs.json"
NLAG, OUT = 3000, "acf_energy_combine.json"
BLOCKS = 3          # how many of the largest configurations to process

cfgs = json.load(open(CFG))[:BLOCKS]
out, fig = {}, None
fig, axs = plt.subplots(2, len(cfgs), figsize=(5.2 * len(cfgs), 8.0))
axs = np.atleast_2d(axs)
for bi, cfg in enumerate(cfgs):
    db, runs = cfg["db"], cfg["runs"]
    lab = "%s  %d runs\nch06=%.5f V, osc0=%.4f MHz" % (
        db.split("_F4")[1][:4].strip("."), len(runs), cfg["ch06"], cfg["osc0"] / 1e6)
    print("\n=== %s  runs %d..%d  (%d)  ch06=%.5f  osc0=%.4f MHz"
          % (db, min(runs), max(runs), len(runs), cfg["ch06"], cfg["osc0"] / 1e6))
    CE, CZ, t1e, snr, dt = [], [], [], [], None
    t0 = time.time()
    for run in runs:
        try:
            d = A.load_fast(db, run, maxsamp=1200000)
        except Exception:
            continue
        z = d["x"] + 1j * d["y"]
        E = d["x"] ** 2 + d["y"] ** 2
        ce = A.acf_stack(E, d["bursts"], NLAG).mean(0).real
        cz = np.abs(A.acf_stack(z, d["bursts"], NLAG).mean(0))
        if not np.isfinite(ce[1]) or ce[1] <= 0:
            continue
        dt = d["dt"]
        lag = np.arange(NLAG) * dt
        CE.append(ce / ce[1]); CZ.append(cz / cz[1])
        t1e.append(A.t_1e(lag, ce, ref=1))
        f, P = A.psd(z - z.mean(), dt)
        S = np.convolve(P, np.ones(9) / 9, "same")
        snr.append(float(S.max() / np.median(S)))
    if not CE:
        print("   no usable runs"); continue
    CE, CZ, t1e, snr = np.array(CE), np.array(CZ), np.array(t1e), np.array(snr)
    lag = np.arange(NLAG) * dt
    mu, sd = CE.mean(0), CE.std(0)
    k = (lag > 0) & (lag < 2e-3)
    rel = float(np.median(sd[k] / np.maximum(np.abs(mu[k]), 1e-12)))
    good = np.isfinite(t1e)
    print("   %d runs used, %.1f min" % (len(CE), (time.time() - t0) / 60))
    print("   C_E 1/e time: %.4f +- %.4f ms  (spread %.1f%% of mean)"
          % (np.nanmean(t1e) * 1e3, np.nanstd(t1e) * 1e3,
             100 * np.nanstd(t1e) / np.nanmean(t1e)))
    print("   run-to-run scatter of C_E over 0-2 ms: %.1f%% of the mean" % (100 * rel))
    print("   PSD peak/median per run: median %.1f, range %.1f..%.1f  (>~100 = real signal)"
          % (np.median(snr), snr.min(), snr.max()))
    out["%s:%d-%d" % (db, min(runs), max(runs))] = dict(
        nrun=int(len(CE)), ch06=cfg["ch06"], osc0=cfg["osc0"],
        t1e_mean_s=float(np.nanmean(t1e)), t1e_std_s=float(np.nanstd(t1e)),
        scatter_frac=rel, snr_median=float(np.median(snr)),
        snr_min=float(snr.min()), snr_max=float(snr.max()))
    ax = axs[0, bi]
    for c in CE:
        ax.plot(lag * 1e3, c, "-", color="0.75", lw=0.5)
    ax.plot(lag * 1e3, mu, "-", color="C3", lw=2.0, label="mean of %d runs" % len(CE))
    ax.fill_between(lag * 1e3, mu - sd, mu + sd, color="C3", alpha=0.25, label=r"$\pm1\sigma$")
    ax.set_xlim(0, 2.0); ax.set_ylim(-0.2, 1.1)
    ax.axhline(0, color="0.6", lw=0.8)
    ax.set_xlabel("lag (ms)", fontsize=10); ax.set_ylabel(r"$C_E$ (normalised)", fontsize=10)
    ax.set_title(lab, fontsize=9); ax.legend(fontsize=8); ax.grid(alpha=0.3)
    ax = axs[1, bi]
    ax.hist(t1e[good] * 1e3, bins=14, color="C0", alpha=0.8)
    ax.axvline(np.nanmean(t1e) * 1e3, color="C3", lw=1.8)
    ax.set_xlabel(r"$C_E$ 1/e time (ms)", fontsize=10)
    ax.set_ylabel("runs", fontsize=10)
    ax.set_title("spread %.1f%%  |  PSD pk/med %.0f"
                 % (100 * np.nanstd(t1e) / np.nanmean(t1e), np.median(snr)), fontsize=9)
    ax.grid(alpha=0.3)
    sys.stdout.flush()
json.dump(out, open(OUT, "w"), indent=1)
fig.tight_layout(); fig.savefig("acf_energy_combine.png", dpi=150)
print("\nwrote acf_energy_combine.png,", OUT)
