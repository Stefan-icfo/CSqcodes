"""Softening: thermal spectra against sensor-gate (ch06) position across the Coulomb peak, as 2D maps."""
import os, re, json, sqlite3, datetime, sys, multiprocessing, pickle
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt, qcodes as qc
from matplotlib.colors import LogNorm
from kerr_fit import load_psd, temp_range_K, fit_thermal_kerr_cached
from scipy.constants import h, k as kB

R = r"D:\databases CD12_B5_F4"
SNR_MIN, W_KHZ, FIT_KHZ = 10, 30, 30
SEEDS = (-5, -2.5, -1.2, -0.5, 0.0, 0.5, 1.2, 2.5, 5)
HERE = os.path.dirname(os.path.abspath(__file__))
# (db, first, last, background, sb[, notch MHz]): sb = "all", or search only sb kHz and more below the carrier at the window centre
SERIES = [("v2", 416, 446, 469, "all"), ("v2", 471, 513, 469, "all"),
          ("v3", 132, 192, 130, 5), ("v3", 196, 256, 194, 5),
          ("v3", 260, 320, 258, 5), ("v3", 324, 372, 322, 5),
          ("v7", 742, 780, 740, 60),
          ("v8", 1323, 1371, 1321, "all"), ("v8", 1490, 1640, 1488, "all"), ("v8", 1976, 2230, 1974, "all")]
V39 = ("CD12_B5_F4v39_29_11_25.db", "thermalV_gcs%1Dg2%")          # v39: five g2 values, 1D spectra named ..._1Dg2...
SERIES += [("v39", r0, r1, bg, "all", (), *V39, 6) for r0, r1, bg in         # 8.4 Hz bins averaged by 6
           ((16, 161, 15), (174, 319, 173), (332, 477, 331), (490, 635, 489), (646, 747, 645))]
# the same g2 = -2.49 V series with the background subtracted in voltage, as the acquisition did it and stored it
SERIES += [("v39v", 490, 635, 489, "all", (), *V39, 6, True, 0.0)]          # ... and the fitted floor held >= 0
# upper line, g2 alone (f0_vs_gate.py): -2.922 V (155.3 MHz, driven foldover softens), -2.74 V (153.6), -1.30 V (151.8)
SERIES += [("v40", 84, 231, 83, "all", (), "CD12_B5_F4v40_30_11_25.db", "thermalV_gcs%1Dg2%", 6)]
SERIES += [("v41", r0, r1, bg, "all", (), "CD12_B5_F4v41_01_12_25_repaired.db", "thermalV_gcs%1Dg2%", 6) for r0, r1, bg in
           ((126, 273, 125), (285, 412, 284))]

NPROC = 6


def _fit(job):
    try:
        return fit_thermal_kerr_cached(*job[:3], seeds=SEEDS, **({} if job[3] is None else dict(floor_min=job[3])))
    except Exception:
        return None


def soft(ver, r0, r1, bg, sb, notch=(), dbf=None, pat="thermalV_gcs%1Dcs%", nbin=1, vsub=False, fmin=None):
    # vsub: use the acquisition's own (V - V_bg)^2 / (50 RBW) (avg_avg_psd_nodrive_substracted) instead of P - P_bg
    bn = lambda a: a[:len(a) // nbin * nbin].reshape(-1, nbin).mean(1)
    db = os.path.join(R, dbf or "CD12_B5_F4%s.db" % ver)
    qc.initialise_or_create_database_at(db)
    con = sqlite3.connect("file:%s?mode=ro" % db.replace("\\", "/"), uri=True)
    ids = [r for r, in con.execute("select r.run_id from runs r join experiments e on r.exp_id=e.exp_id "
                                   "where r.run_id between ? and ? and e.name like ?", (r0, r1, pat))]
    x_bg, y_bg, _ = load_psd(bg); x_bg, y_bg = bn(x_bg), bn(y_bg)
    V, rows, x, ts = [], [], None, None
    for rid in ids:
        xr, yr, ds = load_psd(rid); xr, yr = bn(xr), bn(yr)
        if len(yr) < 100:
            continue
        n = min(len(yr), len(y_bg))
        if vsub:
            p = ds.get_parameter_data()["avg_avg_psd_nodrive_substracted"]
            xs, ys = np.ravel(p["freq_param"]) / 1e6, np.ravel(p["avg_avg_psd_nodrive_substracted"])
            ys = bn(ys[np.argsort(xs)])
        V.append(float(re.search(r"gcs_?=\s*([\d.]+)", ds.exp_name).group(1))); rows.append(ys[:n] if vsub else yr[:n] - y_bg[:n])
        x, ts = xr[:n], ts or ds.run_timestamp_raw
    m = min(map(len, rows)); x = x[:m]
    V, Z = np.array(V), np.array([r[:m] for r in rows]) * 1e15
    o = np.argsort(V, kind="stable"); V, Z = V[o], Z[o]

    gv = None   # sensor Coulomb peak: last ch06 conductance sweep before the series covering its range
    for rid, desc in con.execute("select run_id, run_description from runs where run_id < ? order by run_id desc", (r0,)):
        ps = [p["name"] for p in json.loads(desc)["interdependencies"]["paramspecs"]]
        if ps[:2] == ["QDAC_ch06_dc_constant_V", "G"]:
            d = qc.load_by_id(rid).get_parameter_data()["G"]
            vg, g = np.ravel(d["QDAC_ch06_dc_constant_V"]) * 1e3, np.ravel(d["G"])
            if len(vg) and vg.min() < V.min() and vg.max() > V.max():
                gv = (rid, vg, g); break

    # spurs: lines still present in the quietest rows (far from the peak the sensor sees no mode);
    # rows smoothed over 0.4 kHz, the mode is the peak of the smoothed row
    q = np.percentile(Z, 10, 0)
    spur = q - np.median(q) > 6 * 1.4826 * np.median(abs(q - np.median(q)))
    spur = np.convolve(spur, np.ones(9), "same") > 0
    for fn in notch:      # lines that only appear near the peak, so the quiet-row test misses them
        spur |= abs(x - fn) < 3e-3
    Zm = np.where(spur, np.nan, Z)
    ns = max(3, int(round(0.4e-3 / np.diff(x).mean())))
    sm = np.array([np.convolve(np.nan_to_num(z, nan=np.nanmedian(z)), np.ones(ns) / ns, "same") for z in Zm])
    noise = (np.array([1.4826 * np.nanmedian(abs(z - s - np.nanmedian(z - s))) for z, s in zip(Zm, sm)]) / np.sqrt(ns))[:, None]
    xs = (x[0] + x[-1]) / 2
    lsb = sb != "all"
    win = x < xs - sb * 1e-3 if lsb else np.ones_like(x, bool)
    # continuity tracking: start at the strongest row, follow the mode row by row within +-W
    snr_all = (sm - np.median(sm[:, win], 1)[:, None]) / noise * win
    f0, snr = np.full(len(V), np.nan), np.zeros(len(V))
    k0 = np.argmax(snr_all.max(1))
    for rng in (range(k0, len(V)), range(k0, -1, -1)):
        fc = x[np.argmax(snr_all[k0])]
        for k in rng:
            w = win & (abs(x - fc) < W_KHZ * 1e-3)
            i = np.argmax(np.where(w, snr_all[k], -np.inf)); snr[k] = snr_all[k, i]
            if snr[k] > SNR_MIN:
                f0[k] = fc = x[i]
    fref = np.nanmedian(f0) if np.isfinite(f0).any() else xs
    lo, hi = temp_range_K(ts)
    T = 0.5 * (lo + hi)
    # thermal Kerr fit per tracked slice, as for the datasets (kerr_fit.fit_thermal_kerr): K_th = beta*h*f0/(kB*T)
    kth = np.full((len(V), 5), np.nan)     # K_th, dK_th (Hz), Gamma (Hz), f0 (MHz), area (fW)
    ks = np.where(np.isfinite(f0))[0]
    jobs = []
    for k in ks:
        m = np.isfinite(Zm[k]) & win & (abs(x - f0[k]) < FIT_KHZ * 1e-3)
        jobs.append(("soft_%s_%d_%d" % (ver, r0, k), x[m], Zm[k][m] * 1e-15))
    with open(os.path.join(HERE, "cache", "softjobs_%s_%d.pkl" % (ver, r0)), "wb") as fh:   # exact fit inputs, for plotting
        pickle.dump(dict(zip(ks, jobs)), fh)
    with multiprocessing.Pool(NPROC) as pool:
        res = pool.map(_fit, [j + (fmin,) for j in jobs])
    for k, th in zip(ks, res):
        if th is None:
            continue
        c = h * th["f0"] / (kB * T)
        kth[k] = th["beta"] * c, th["perr"][2] * th["Gamma"] * c, th["Gamma"], th["f0"] / 1e6, th["area_W"] * 1e15
    ins = json.loads(con.execute("select snapshot from runs where run_id=?", (ids[0],)).fetchone()[0])["station"]["instruments"]
    sm_ = ins[next(k for k in ins if "dac" in k.lower())]["submodules"]
    g = [sm_["ch%02d" % i]["parameters"]["dc_constant_V"]["value"] for i in range(1, 8)]

    fig, ax = plt.subplots(1, 4, figsize=(19, 5.2), gridspec_kw=dict(width_ratios=[1.6, 1, 1, 1]))
    dV = np.median(np.diff(V)) if len(V) > 1 else 0.1
    vmin = np.nanpercentile(sm[sm > 0], 30)
    im = ax[0].imshow(np.clip(sm, vmin, None), aspect="auto", origin="lower", interpolation="nearest", cmap="Greens",
                      extent=[(x[0] - fref) * 1e3, (x[-1] - fref) * 1e3, V[0] - dV / 2, V[-1] + dV / 2],
                      norm=LogNorm(vmin, np.nanmax(sm)))
    ax[0].plot((f0 - fref) * 1e3, V, ".", color="C3", ms=3)
    if lsb:
        ax[0].axvline((xs - fref) * 1e3, color="k", ls=":", lw=0.8)
        ax[0].set_xlim((x[0] - fref) * 1e3, (xs - fref) * 1e3 + 5)
    ax[0].set(xlabel="f - %.4f MHz (kHz)" % fref, ylabel="V_ch06 (mV)",
              title="thermal PSD vs sensor position" + (" (dotted: carrier)" if lsb else ""))
    plt.colorbar(im, ax=ax[0], label="fW/Hz (smoothed, spurs masked)")
    ax[1].plot((f0 - fref) * 1e3, V, "o-", ms=3)
    ax[1].set(xlabel="f0 - %.4f MHz (kHz)" % fref, ylabel="V_ch06 (mV)", title="mode position (peak of smoothed row)")
    ok = np.isfinite(kth[:, 0]) & (kth[:, 1] < 3 * abs(kth[:, 0]) + 50) & (kth[:, 2] < 1e4)     # failed fits: huge error or Gamma
    ax[3].errorbar(kth[ok, 0], V[ok], xerr=kth[ok, 1], fmt="o", ms=3, color="C3", ecolor="0.6", lw=0.8)
    ax[3].axvline(0, color="0.6", lw=0.6)
    ax[3].set_ylim(ax[1].get_ylim())
    if ok.sum() > 2:
        q1, q9 = np.percentile(kth[ok, 0], [5, 95]); pad = 0.15 * (q9 - q1) + 5
        ax[3].set_xlim(q1 - pad, q9 + pad)
    ax[3].set(xlabel="K_th (Hz)", ylabel="V_ch06 (mV)", title="thermal Kerr fit per slice (T = %.0f mK)" % (T * 1e3))
    if gv:
        ax[2].plot(gv[1], gv[2] * 1e6, color="0.3")
        ax[2].set_xlim(V.min() - 1, V.max() + 1)
        ax[2].set(xlabel="V_ch06 (mV)", ylabel="G (uS)", title="sensor peak (run %d)" % gv[0])
        for v in V:
            ax[2].axvline(v, color="C2", lw=0.5, alpha=0.6)
    else:
        ax[2].set_axis_off()
        ax[2].text(0.5, 0.5, "no conductance sweep\ncovering the range", ha="center", transform=ax[2].transAxes)
    fig.suptitle("softening: %s runs %d-%d (bg %d)   T = %.0f-%.0f mK   %s" % (ver, ids[0] - 1, ids[-1], bg, lo * 1e3, hi * 1e3,
                 datetime.datetime.fromtimestamp(ts).strftime("%Y-%m-%d %H:%M")))
    gtxt = ", ".join("ch%02d = %s" % (i + 1, "%.3f-%.3f mV (swept)" % (V.min(), V.max()) if i == 5 else "%.4g V" % v)
                     for i, v in enumerate(g) if v is not None)
    fig.text(0.5, 0.01, "gates: " + gtxt, ha="center", fontsize=10)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    tag = "softening_%s_%d" % (ver, r0)
    fig.savefig(os.path.join(HERE, "figs", tag + ".png"), dpi=150); plt.close(fig)
    np.savetxt(os.path.join(HERE, "rowdata", tag + ".csv"), np.c_[V, f0, snr, kth], delimiter=",",
               header="V_ch06_mV,f0_MHz,snr,K_th_Hz,dK_th_Hz,Gamma_Hz,f0_fit_MHz,area_fW", fmt="%.10g")
    os.makedirs(os.path.join(HERE, "cache"), exist_ok=True)       # the map itself, for the per-configuration overview
    np.savez_compressed(os.path.join(HERE, "cache", tag + "_map.npz"), x=x, V=V, sm=sm, f0=f0, fref=fref, xs=xs,
                        lsb=lsb, sb=0 if sb == "all" else sb, T=T)
    sh = (np.nanmax(f0) - np.nanmin(f0)) * 1e3
    print("%s %d-%d  n=%d  f0=%.4f MHz  shift range %.1f kHz  gv=%s  T=%.0f-%.0f  gates %s"
          % (ver, r0, r1, len(V), fref, sh, gv and gv[0], lo * 1e3, hi * 1e3, g))


if __name__ == "__main__":
    sel = sys.argv[1:]
    for s in SERIES:
        if not sel or "%s_%d" % (s[0], s[1]) in sel:
            try:
                soft(*s)
            except Exception as e:
                print(s, "FAILED", repr(e))
