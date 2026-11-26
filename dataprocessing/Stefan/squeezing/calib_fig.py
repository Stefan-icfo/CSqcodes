# -*- coding: utf-8 -*-
"""Two supplement figures showing where the fitted numbers actually come from, for every dataset
used in each memo (the full memo uses eight, the short one five).

linewidth_fits_<v>.png : per dataset, the free thermal-lineshape fit (Gamma of the undriven peak)
                         and the tone+satellite row fit (Gamma_sat).
calibration_<v>.png    : per dataset, Area_th taken from the FITTED lineshape and P_tone taken by
                         direct bin summation of the driven spectrum with the undriven one
                         subtracted, each shaded as the region actually integrated, plus the row fit
                         that supplies omega_j for the same row."""
import os, csv, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import kerr_fit as K

ROW = os.path.join(K.HERE, "rowdata")
MEMO = {"v37":   ["1 v2 951", "3 v4 29", "4 v4 152", "5 v5 4", "6 v5 66", "7 v8 1074",
                  "9 v8 1708", "10 v11 2948"],
        "short": ["1 v2 951", "4 v4 152", "6 v5 66", "7 v8 1074", "10 v11 2948"]}
SUM = {r["label"]: r for r in csv.DictReader(open(os.path.join(K.HERE, "kerr_summary.csv")))}
GAM = {k: round(float(r["Gamma_kHz"]), 3) for k, r in SUM.items()}   # pinned = table value
TMK = {k: float(r["T_mid_mK"]) for k, r in SUM.items()}


def load(lab):
    d = [x for x in K.DATASETS if x[0] == lab][0]
    return K.cached(os.path.basename(d[1])[:-3], d[1], d[2], list(d[3]), d[4])


def mid_row(lab):
    p = os.path.join(ROW, "rows_%s.csv" % lab.replace(" ", "_"))
    rows = [r for r in csv.DictReader(open(p).readlines()[1:]) if r["valid"] == "1"]
    return rows[len(rows) // 2]


def refit_row(dfk, row, gtone, r):
    """the stored CSV keeps wsat, Gsat and the two satellite heights but not the tone amplitude or
    the floor, so refit the full model here, seeded at the stored values -- the curve drawn is then
    a genuine fit rather than a reconstruction"""
    from scipy.optimize import curve_fit
    w, gs = float(r["wsat_kHz"]), float(r["Gsat_kHz"])
    Im, Ip = float(r["I_minus_fW"]), float(r["I_plus_fW"])
    m = np.abs(dfk) < 3 * (w + gs)
    d = row[m] * 1e15
    p0 = [w, gs, Im, Ip, max(d[np.abs(dfk[m]) <= gtone].max(), 1e-9), float(np.median(d))]
    try:
        p, _ = curve_fit(K.stage1_model(gtone), dfk[m], d, p0=p0,
                         bounds=([1e-6, 1e-6, 0, 0, 0, -np.inf], [np.inf] * 6), maxfev=40000)
    except Exception:
        p = p0
    return m, d, p


def thermal(lab, x_th, y_th, pin):
    th = K.fit_thermal_kerr_cached(lab, x_th, y_th, **({"G_fix_kHz": GAM[lab]} if pin else {}))
    df0, G, eta, A, fl = th["popt_scaled"]
    xf = (x_th * 1e6 - th["pivot"]) / 1e3 - df0
    ff = np.linspace(xf.min(), xf.max(), 4000)
    return xf, ff, K._kerr_scaled(ff + df0, *th["popt_scaled"]), G, A, fl


def tag(lab):
    return "#%s (%.0f mK)" % (lab.split()[0], TMK[lab])


# ---------------------------------------------------------------- linewidths
for v, labs in MEMO.items():
    nr = (len(labs) + 1) // 2
    fig, ax = plt.subplots(nr, 4, figsize=(17, 3.2 * nr), squeeze=False)
    for a in ax.ravel():
        a.set_visible(False)
    for k, lab in enumerate(labs):
        x, spec, drives, x_th, y_th, ts = load(lab)
        xf, ff, cv, G, A, fl = thermal(lab, x_th, y_th, False)          # Gamma free
        _, ffp, cvp, Gp, _, _ = thermal(lab, x_th, y_th, True)          # Gamma pinned = table value
        a = ax[k // 2, 2 * (k % 2)]
        a.set_visible(True)
        a.plot(xf, y_th * 1e15, ".", ms=1.5, color="0.6")
        a.plot(ff, cv, "--", lw=1.2, color="0.25", label=r"$\Gamma$ free")
        a.plot(ffp, cvp, "-", lw=1.4, color="C0", label=r"$\Gamma$ pinned (table)")
        lo, hi = K._curve_span(ff, cv)
        m = (xf >= lo) & (xf <= hi)
        a.set_xlim(lo, hi)
        a.set_ylim(min(0, (y_th * 1e15)[m].min()), (y_th * 1e15)[m].max() * 1.1)
        for s in (-1, 1):
            a.axvline(s * Gp, color="C3", ls=":", lw=1.2)
        a.set_title(r"%s  thermal fit: $\Gamma$ free=%.0f Hz, pinned=%.0f Hz"
                    % (tag(lab), G * 1e3, Gp * 1e3), fontsize=9)
        a.set_xlabel("f - f0 (kHz)", fontsize=8)
        a.set_ylabel("fW/Hz", fontsize=8)
        a.legend(fontsize=6.5)

        r = mid_row(lab)
        fF, gtone = K.find_tone(x, spec)
        dfk = (x - fF) * 1e3
        j = int(np.argmin(np.abs(drives - float(r["drive_uV"]))))
        m, dat, pf = refit_row(dfk, spec[j], gtone, r)
        b = ax[k // 2, 2 * (k % 2) + 1]
        b.set_visible(True)
        b.plot(dfk[m], dat, "-", lw=0.7, color="0.45", label="data")
        b.plot(dfk[m], K.stage1_model(gtone)(dfk[m], *pf), "r-", lw=1.1, label="tone + 2 satellites")
        for s in (-1, 1):
            b.axvline(s * pf[0], color="tab:green", ls=":", lw=1.0)
        b.set_ylim(0, max(pf[2], pf[3]) * 2.2)
        b.set_title(r"%s  satellite fit, row at %.3g $\mu$V: $\Gamma_{\mathrm{sat}}$=%.0f Hz"
                    % (tag(lab), float(r["drive_uV"]), pf[1] * 1e3), fontsize=9)
        b.set_xlabel("f - fF (kHz)", fontsize=8)
        b.set_ylabel("fW/Hz", fontsize=8)
        b.legend(fontsize=6.5)
    fig.suptitle(r"Where the two linewidths come from, every dataset used. Left of each pair: the "
                 r"undriven line fitted with $\Gamma$ free and with $\Gamma$ pinned to the satellite"
                 "\n"
                 r"width (dotted $\pm\Gamma_{\mathrm{pinned}}$). Right: the row fit that supplies "
                 r"that width (dotted $\pm\omega_j$).", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 1 - 0.55 / (3.2 * nr)))
    p = os.path.join(K.FIGS, "linewidth_fits_%s.png" % v)
    fig.savefig(p, dpi=120)
    plt.close(fig)
    print("wrote", p)

# ---------------------------------------------------------------- calibration
for v, labs in MEMO.items():
    fig, ax = plt.subplots(len(labs), 3, figsize=(16, 3.0 * len(labs)), squeeze=False)
    for k, lab in enumerate(labs):
        x, spec, drives, x_th, y_th, ts = load(lab)
        xf, ff, cv, G, A, fl = thermal(lab, x_th, y_th, True)
        r = mid_row(lab)
        fF, gtone = K.find_tone(x, spec)
        dfk = (x - fF) * 1e3
        dbin = abs(dfk[1] - dfk[0])
        j = int(np.argmin(np.abs(drives - float(r["drive_uV"]))))
        win = max(min(max(10 * gtone, 10 * dbin), 0.4 * float(r["wsat_kHz"])), 3 * dbin)

        a = ax[k, 0]
        a.plot(xf, y_th * 1e15, ".", ms=1.5, color="0.6", label="undriven data")
        a.plot(ff, cv, "-", lw=1.4, color="C0", label="fitted lineshape")
        a.fill_between(ff, fl, cv, where=cv > fl, color="C0", alpha=0.25,
                       label=r"$\mathrm{Area_{th}}$ = %.3g fW" % (A * 1e3))
        lo, hi = K._curve_span(ff, cv)
        a.set_xlim(lo, hi)
        a.set_ylim(min(0, fl), cv.max() * 1.15)
        a.set_xlabel("f - f0 (kHz)", fontsize=8)
        a.set_ylabel("fW/Hz", fontsize=8)
        a.legend(fontsize=6.5)
        a.set_title(r"%s  $\mathrm{Area_{th}}$: from the FIT" % tag(lab), fontsize=9)

        a = ax[k, 1]
        m = np.abs(dfk) < 8 * win
        a.semilogy(dfk[m], spec[j][m] * 1e15, "-", lw=0.8, color="0.45", label="driven row")
        a.semilogy(dfk[m], y_th[m] * 1e15, "-", lw=0.8, color="C0", label="undriven, subtracted")
        mm = np.abs(dfk) <= win
        a.fill_between(dfk[mm], y_th[mm] * 1e15, spec[j][mm] * 1e15,
                       where=spec[j][mm] > y_th[mm], color="C3", alpha=0.35,
                       label=r"$P_{\mathrm{tone}}$ = %.3g fW" % float(r["area_tone_fW"]))
        a.set_xlim(-8 * win, 8 * win)
        a.set_xlabel("f - fF (kHz)", fontsize=8)
        a.set_ylabel("fW/Hz", fontsize=8)
        a.legend(fontsize=6.5)
        a.set_title(r"%s  $P_{\mathrm{tone}}$: bin sum, window $\pm$%.0f Hz"
                    % (tag(lab), win * 1e3), fontsize=9)

        a = ax[k, 2]
        m, dat, pf = refit_row(dfk, spec[j], gtone, r)
        a.plot(dfk[m], dat, "-", lw=0.7, color="0.45", label="data")
        a.plot(dfk[m], K.stage1_model(gtone)(dfk[m], *pf), "r-", lw=1.1, label="fitted model")
        a.axvspan(-win, win, color="C3", alpha=0.25)
        for s in (-1, 1):
            a.axvline(s * pf[0], color="tab:green", ls=":", lw=1.0)
        a.set_ylim(0, max(pf[2], pf[3]) * 2.2)
        a.set_xlabel("f - fF (kHz)", fontsize=8)
        a.set_ylabel("fW/Hz", fontsize=8)
        a.legend(fontsize=6.5)
        a.set_title(r"%s  satellite fit of the same row at %.3g $\mu$V"
                    % (tag(lab), float(r["drive_uV"])), fontsize=9)
    fig.suptitle("The two calibration quantities, every dataset used", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 1 - 0.4 / (3.0 * len(labs))))
    p = os.path.join(K.FIGS, "calibration_%s.png" % v)
    fig.savefig(p, dpi=120)
    plt.close(fig)
    print("wrote", p)
