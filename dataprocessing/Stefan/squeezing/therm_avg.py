# -*- coding: utf-8 -*-
"""A better undriven spectrum, built from the low-drive rows of the ladder itself.

Below the drive at which satellites first appear the mode is not yet dragged to the tone: each of
those rows shows the bare thermal line, sitting at the mode frequency rather than at the drive.  They
can therefore be averaged -- but the mode frequency wanders between rows, so averaging them raw would
broaden the line.  Each row is first aligned to a reference by cross-correlation, refined to
sub-bin by a parabola through the correlation peak, and the shifted rows are then averaged onto a
grid three times finer than the raw bin.  The drift is not a nuisance here: because it is random on
the scale of a bin it dithers the sampling, so the average resolves the line better than any single
row can.

Writes therm_avg.png (old single run vs new average, with fits) and therm_avg.json."""
import os, csv, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import kerr_fit as K

ROW = os.path.join(K.HERE, "rowdata")
SUM = {r["label"]: r for r in csv.DictReader(open(os.path.join(K.HERE, "kerr_summary.csv")))}
SETS = ["7 v8 1074", "6 v5 66", "4 v4 152", "3 v4 29"]


def lowest_tracked(lab):
    p = os.path.join(ROW, "rows_%s.csv" % lab.replace(" ", "_"))
    r = list(csv.DictReader(open(p).readlines()[1:]))
    return min(float(q["drive_uV"]) for q in r) if r else np.inf


def shift_of(a, b, lo, hi):
    """sub-bin shift of b relative to a, from the peak of their cross-correlation"""
    a, b = a - a.mean(), b - b.mean()
    c = np.correlate(a, b, mode="full")
    n = len(a) - 1
    k0 = max(lo + n, 0)
    k1 = min(hi + n, len(c) - 1)
    k = int(np.argmax(c[k0:k1 + 1])) + k0
    if 0 < k < len(c) - 1:                       # parabolic refinement
        d = c[k - 1] - 2 * c[k] + c[k + 1]
        k = k + (0.5 * (c[k - 1] - c[k + 1]) / d if d != 0 else 0.0)
    return k - n


out, SPEC = {}, {}
fig, ax = plt.subplots(len(SETS), 2, figsize=(14, 3.4 * len(SETS)), squeeze=False)
for i, lab in enumerate(SETS):
    d = [x for x in K.DATASETS if x[0] == lab][0]
    x, spec, drives, x_th, y_th, ts = K.cached(os.path.basename(d[1])[:-3], d[1], d[2],
                                               list(d[3]), d[4])
    fF, gtone = K.find_tone(x, spec)
    df = (x - fF) * 1e3
    dbin = df[1] - df[0]
    G = float(SUM[lab]["Gamma_kHz"])
    dw = float(SUM[lab]["delta_omega_kHz"])
    sel = drives < lowest_tracked(lab)
    js = np.where(sel)[0]

    # The window must be the one the old fit actually uses, not a multiple of Gamma: these lines are
    # Kerr-skewed and run tens of linewidths to one side, so 40*Gamma clips the tail asymmetrically
    # and biases the very skew we are trying to measure.  Take the span from the old fitted curve.
    th0 = K.fit_thermal_kerr_cached(lab, x_th, y_th, G_fix_kHz=round(G, 3))
    xo0 = (x_th * 1e6 - th0["pivot"]) / 1e3
    ff0 = np.linspace(xo0.min(), xo0.max(), 3000)
    lo0, hi0 = K._curve_span(ff0, K._kerr_scaled(ff0, *th0["popt_scaled"]), pad=0.15)
    off = (th0["pivot"] - fF * 1e6) / 1e3               # old pivot, as an offset from the tone
    keep = (df > lo0 + off) & (df < hi0 + off) & (np.abs(df) > 12 * max(gtone, dbin))
    for lo_, hi_ in (d[6].get("excl_kHz") or []):
        keep &= ~((df > lo_) & (df < hi_))
    idx = np.where(keep)[0]
    zz = spec[np.ix_(js, idx)] * 1e15
    # reference = the row with the most power in the window (best SNR)
    ref = int(np.argmax(zz.sum(axis=1)))
    # the search range has to cover the drift that is actually there, so take it from the spread of
    # the per-row peak positions rather than from a fixed multiple of the linewidth
    pk = np.array([df[idx][int(np.argmax(np.convolve(zz[k], np.ones(9) / 9, mode="same")))]
                   for k in range(len(js))])
    mx = int(np.ceil((pk.max() - pk.min()) / dbin)) + int(round(2 * G / dbin)) + 5
    sh = np.array([shift_of(zz[ref], zz[k], -mx, mx) for k in range(len(js))])

    # sub-bin dithering only helps where the raw sampling is coarse compared with the linewidth;
    # #4 and #6 already have ~240 bins per FWHM, so there a finer grid buys nothing and costs a lot
    nper = 2 * G / dbin                                  # raw bins per FWHM (both in kHz)
    fac = 3.0 if nper < 20 else 1.0
    step = dbin / fac
    fine = np.arange(df[idx][0], df[idx][-1], step)
    if len(fine) > 6000:                                 # keep the fit tractable
        fine = np.linspace(df[idx][0], df[idx][-1], 6000)
    acc = np.zeros_like(fine)
    for k in range(len(js)):
        acc += np.interp(fine, df[idx] - sh[k] * dbin, zz[k])
    avg = acc / len(js)
    raw = np.interp(fine, df[idx], zz.mean(axis=0))      # unaligned, for comparison

    # fit both the old single thermal run and the new average, Gamma pinned as the table does.
    # The old fit's eta is a good starting point, so a few seeds around it replace the 13-seed sweep.
    gp = round(G, 3)
    th_old = K.fit_thermal_kerr_cached(lab, x_th, y_th, G_fix_kHz=gp)
    th_oldfree = K.fit_thermal_kerr_cached(lab, x_th, y_th)
    e0 = float(th_old["popt_scaled"][2])
    sd = tuple(sorted({round(v, 3) for v in (e0, 0.5 * e0, 2 * e0, 0.0, -e0)}))
    fa = fF * 1e6 + fine * 1e3
    th_new = K.fit_thermal_kerr_cached("avg_%s" % lab, fa / 1e6, avg * 1e-15,
                                       G_fix_kHz=gp, seeds=sd)
    th_free = K.fit_thermal_kerr_cached("avgfree_%s" % lab, fa / 1e6, avg * 1e-15, seeds=sd)
    print("   %-13s %d pts (x%.0f grid), %.1f raw bins/FWHM, search +-%.2f kHz, shifts %.2f..%.2f kHz,"
          " %d seeds" % (lab, len(fine), fac, nper, mx * dbin, sh.min() * dbin, sh.max() * dbin,
                         len(sd)))

    SPEC["%s_x" % lab.replace(" ", "_")] = fa / 1e6          # MHz, as kerr_fit expects
    SPEC["%s_y" % lab.replace(" ", "_")] = avg * 1e-15       # W/Hz
    r = K.h * th_new["f0"] / (K.kB * float(SUM[lab]["T_mid_mK"]) * 1e-3)
    out[lab] = dict(n_rows=int(len(js)), drives=[float(v) for v in drives[js]],
                    drift_kHz=float((sh.max() - sh.min()) * dbin),
                    K_th_old=float(SUM[lab]["K_th_hz"]),
                    K_th_new=float(th_new["beta"] * r),
                    G_free_old=float(th_oldfree["Gamma"] / 1e3),
                    G_free_new=float(th_free["Gamma"] / 1e3),
                    beta_old=float(th_old["beta"]), beta_new=float(th_new["beta"]))

    a = ax[i, 0]
    xo = (x_th * 1e6 - th_old["f0"]) / 1e3              # both panels relative to their own fitted f0
    ff = np.linspace(xo.min(), xo.max(), 3000)
    sh_o = (th_old["f0"] - th_old["pivot"]) / 1e3
    sh_n = (th_new["f0"] - th_new["pivot"]) / 1e3
    a.plot(xo, y_th * 1e15, ".", ms=1.5, color="0.6", label="single thermal run")
    a.plot(ff, K._kerr_scaled(ff + sh_o, *th_old["popt_scaled"]), "-", lw=1.4, color="C0",
           label="fit")
    lo, hi = K._curve_span(ff, K._kerr_scaled(ff + sh_o, *th_old["popt_scaled"]))
    a.set_xlim(lo, hi)
    a.set_title("%s  OLD: one thermal run, free $\\Gamma$=%.0f Hz, $K_{th}$=%.0f Hz"
                % (lab, out[lab]["G_free_old"] * 1e3, out[lab]["K_th_old"]), fontsize=9)

    b = ax[i, 1]
    xn = (fa - th_new["f0"]) / 1e3
    fn = np.linspace(xn.min(), xn.max(), 3000)
    b.plot(xn, raw, "-", lw=0.6, color="C3", alpha=0.6,
           label="%d rows, unaligned" % len(js))
    b.plot(xn, avg, ".", ms=1.5, color="0.6", label="%d rows, aligned" % len(js))
    b.plot(fn, K._kerr_scaled(fn + sh_n, *th_new["popt_scaled"]), "-", lw=1.4, color="C0",
           label="fit")
    lo, hi = K._curve_span(fn, K._kerr_scaled(fn + sh_n, *th_new["popt_scaled"]))
    b.set_xlim(lo, hi)
    b.set_title("%s  NEW: %d low-drive rows aligned (drift %.2f kHz), free $\\Gamma$=%.0f Hz, "
                "$K_{th}$=%.0f Hz" % (lab, len(js), out[lab]["drift_kHz"],
                                      out[lab]["G_free_new"] * 1e3, out[lab]["K_th_new"]), fontsize=9)
    for q in (a, b):
        q.set_xlabel("f - f0 of that fit (kHz)", fontsize=8)
        q.set_ylabel("fW/Hz", fontsize=8)
        q.legend(fontsize=7)

fig.suptitle("Undriven spectrum: the single thermal run (left) against the aligned average of the "
             "unlocked low-drive rows (right)", fontsize=11)
fig.tight_layout(rect=(0, 0, 1, 0.97))
p = os.path.join(K.FIGS, "therm_avg.png")
fig.savefig(p, dpi=130)
print("wrote", p)
json.dump(out, open(os.path.join(K.HERE, "therm_avg.json"), "w"), indent=1)
# the averaged spectra themselves, for kerr_fit to use in place of the dedicated thermal runs
np.savez_compressed(os.path.join(K.HERE, "therm_avg.npz"), **SPEC)
print("wrote", os.path.join(K.HERE, "therm_avg.npz"))
for lab in SETS:
    o = out[lab]
    print("\n%-13s %d rows (%.0f-%.0f uV), drift %.2f kHz" %
          (lab, o["n_rows"], min(o["drives"]), max(o["drives"]), o["drift_kHz"]))
    print("   free Gamma  old %.0f Hz -> new %.0f Hz" % (o["G_free_old"] * 1e3, o["G_free_new"] * 1e3))
    print("   K_th        old %.4g Hz -> new %.4g Hz" % (o["K_th_old"], o["K_th_new"]))
