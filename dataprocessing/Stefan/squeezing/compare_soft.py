"""Per gate configuration, 2x2 on one axis (position on the sensor peak, V_rel = V_ch06 - V_top):
thermal softening | driven softening (one ladder), K_th per thermal slice | K per driven trace (Kerr/Duffing lineshape
fit of each upward sweep, duffing_fit.py, calibrated with the thermal area at the same V_rel).  Example positions
("ex", driven V_rel) are marked a-d; their fits are on the next page (example_fits.py)."""
import os, csv, sys, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from scipy.constants import h, k as kB
import driven_map as D, backbone_soft as B, duffing_fit as DF
from overview_soft import strip

HERE = os.path.dirname(os.path.abspath(__file__))
PTS = {r["tag"]: r for r in csv.DictReader(open(os.path.join(HERE, "rowdata", "thermal_points.csv")))}
COL = ["C0", "C1", "C2", "C4"]
# key: title, thermal series (tag, T) or single spectra, driven group and ladder, area scale and T for the calibration
CONF = {
    "B": dict(title="group B (ch01 1, ch02 0.3, ch03 -4.7, ch04-05 0.3 V)", th=("softening_v8_1976", 0.1395),
              drv=("v8_grpB", 2), scale="B_v8_1156", xl=((-40, 40), (-40, 40)), ex_th=(-0.317, -0.293, 0.340, 0.364), kxl=(-2, 32)),
    "C": dict(title="group C (ch01 0.3, ch02 -3.725, ch03-05 0.3 V)", th=("softening_v8_1490", 0.1365),
              drv=("v8_grpC", 0), xl=((-200, 100), (-200, 100)), ex=(-0.42, -0.22, 0.17, 0.37), kxl=(-10, 185),
              vr=(871.2, 872.4)),                  # thermal slices outside this V_ch06 range have barely a line
    "A": dict(title="group A (ch01 -1.88, ch02 -3, ch03-05 0.6 V)", th=("softening_v3_132", 0.0335),
              drv=("v7_grpA", 0), xl=((-90, 25), (-90, 25)), ex_drv=(-1.27, -1.17, -1.08, -0.98)),
    "g2": dict(title="ch02 -3.735 V (ch01, ch03-05 0.3 V)", pts=["g2_v8_225", "g2_v8_253"], top_pts=864.74,
               strips=[("v8", 225, 255, 864.5), ("v8", 253, 255, 864.9)], drv=("v8_g2-3.735", 0), xl=((-60, 60), (-400, 300))),
}


def nfac(f0, T):
    return 1 / np.expm1(h * f0 / (kB * T)) + 0.5


def calib(c, th, Vr, d):
    """uV^2 per phonon at each driven position: 50 Ohm * thermal area at the same V_rel / (nbar + 1/2)"""
    if "th" in c:
        s, T = 1.0, c["th"][1]
        if "scale" in c:            # same-day thermal reference (group B): area profile scaled to it
            P = PTS[c["scale"]]; s = float(P["area_fW"]) / B.at(th, "A", float(P["V_mV"]) - 822.15)[0]
            T = float(P["T_mK"]) * 1e-3
        A = s * B.at(th, "A", Vr)
    else:
        A = np.full(len(Vr), np.nan); T = float(PTS[c["pts"][0]]["T_mK"]) * 1e-3
        for tag in c["pts"]:
            P = PTS[tag]; k = int(np.argmin(abs(Vr - (float(P["V_mV"]) - c["top_pts"]))))
            A[k] = float(P["area_fW"])
    return 50 * A * 1e-15 * 1e12 / nfac(np.nanmedian(d["fpk"]), T)


def pick(c, th, Vr, d):
    """examples: "ex" = driven targets (the driven trace nearest to each, then the well-fitted thermal slice nearest to it);
    "ex_th" = thermal targets (the slice nearest to each, then the nearest driven trace not yet taken)"""
    tag = c["th"][0]
    z = np.loadtxt(os.path.join(HERE, "rowdata", tag + ".csv"), delimiter=",")
    Vt = z[:, 0] - th["top"]
    okt = np.isfinite(z[:, 3]) & (z[:, 4] < 3 * abs(z[:, 3]) + 50) & (z[:, 5] < 1e4)
    okd = d["snr"] > 8
    if "ex" in c:
        kd = [int(np.argmin(np.where(okd, abs(Vr - t), np.inf))) for t in c["ex"]]
        kt = [int(np.nanargmin(np.where(okt, abs(Vt - Vr[k]), np.nan))) for k in kd]
    else:
        kt = [int(np.nanargmin(np.where(okt, abs(Vt - t), np.nan))) for t in c["ex_th"]]
        kd = []
        for k in kt:
            kd.append(next(j for j in np.argsort(abs(Vr - Vt[k])) if okd[j] and j not in kd))
    return kt, Vt[kt], kd


def figure(key):
    c = CONF[key]
    fig, ax = plt.subplots(2, 2, figsize=(13, 10), sharey=True)
    # thermal softening
    a = ax[0, 0]
    if "th" in c:
        tag, T = c["th"]
        th = B.thermal(tag, T)
        m = np.load(os.path.join(HERE, "cache", tag + "_map.npz"))
        x, V, sm, f0, fref = m["x"], m["V"] - th["top"], m["sm"], m["f0"], float(m["fref"])
        dV = np.median(np.diff(V)); vmin = np.nanpercentile(sm[sm > 0], 30)
        im = a.imshow(np.clip(sm, vmin, None), aspect="auto", origin="lower", interpolation="nearest", cmap="Greens",
                      norm=LogNorm(vmin, np.nanmax(sm)), extent=[(x[0] - fref) * 1e3, (x[-1] - fref) * 1e3, V[0] - dV / 2, V[-1] + dV / 2])
        a.plot((f0 - fref) * 1e3, V, ".", color="C3", ms=3)
        a.set_title("thermal PSD vs sensor position: %s %s, peak at %.2f mV" % tuple(tag.split("_")[1:] + [th["top"]]), fontsize=9)
        plt.colorbar(im, ax=a, label="fW/Hz (smoothed)")
        yr = [V[0], V[-1]]
    else:
        th = None
        sts = [(s, strip(*s[:3])) for s in c["strips"]]
        fref = np.mean([xx[np.argmax(zz)] for s, (xx, zz) in sts]); vmax = max(zz.max() for s, (xx, zz) in sts)
        for s, (xx, zz) in sts:
            vr = s[3] - c["top_pts"]
            im = a.imshow(np.clip(zz, vmax * 3e-3, None)[None, :], aspect="auto", cmap="Greens", norm=LogNorm(vmax * 3e-3, vmax),
                          extent=[(xx[0] - fref) * 1e3, (xx[-1] - fref) * 1e3, vr - 0.04, vr + 0.04])
            a.text((xx[0] - fref) * 1e3, vr + 0.06, " run %d" % s[1], fontsize=8)
        a.set_title("thermal: two single spectra (no ladder), peak at %.2f mV" % c["top_pts"], fontsize=9)
        plt.colorbar(im, ax=a, label="fW/Hz (smoothed)")
        yr = []
    a.set(xlabel="f - %.4f MHz (kHz)" % fref, ylabel=r"position on the sensor peak, $V_{ch06}-V_{top}$ (mV)", xlim=c["xl"][0])
    # driven softening
    g, j = c["drv"]
    ver, L = D.load(g)
    (r0, r1), d = L[j]
    top = D.top(d["V"], np.where(d["snr"] > 8, d["Rpk"], 0))
    du = DF.fit_ladder(ver, (r0, r1), d)
    o = np.argsort(d["V"]); Vr, r, f = d["V"][o] - top, d["r"][o] * 1e6, d["f"][o]
    ok = d["snr"][o] > 8
    fdr = np.nanmedian(d["fpk"][o][ok])
    dV = np.median(np.diff(Vr)); vmin = max(np.nanpercentile(r, 20), 1e-3)
    a = ax[0, 1]
    im = a.imshow(np.clip(r, vmin, None), aspect="auto", origin="lower", interpolation="nearest", cmap="Reds", norm=LogNorm(vmin, np.nanmax(r)),
                  extent=[(np.nanmin(f) - fdr) / 1e3, (np.nanmax(f) - fdr) / 1e3, Vr[0] - dV / 2, Vr[-1] + dV / 2])
    a.plot((d["fpk"][o][ok] - fdr) / 1e3, Vr[ok], ".", color="k", ms=3, label="foldover peak")
    a.plot((du["f0"][o] - fdr) / 1e3, Vr, "o", mfc="none", color="C0", ms=3, label="fitted $f_0$")
    a.legend(fontsize=7, loc="lower right")
    a.set_title("%s runs %d-%d, %.3g mV drive, peak at %.2f mV" % (ver, r0, r1, np.median(d["amp"]), top), fontsize=9)
    a.set(xlabel="drive frequency - %.4f MHz (kHz)" % (fdr / 1e6), xlim=c["xl"][1])
    plt.colorbar(im, ax=a, label="|V_r| (uV)")
    yr += [Vr[0], Vr[-1]]
    # K_th per thermal slice
    a = ax[1, 0]
    if "th" in c:
        a.errorbar(th["K"], th["VrK"], xerr=th["dK"], fmt="o", color="C3", ecolor="0.6", ms=3, elinewidth=0.8)
        a.set_title("thermal Kerr fit per slice (T = %.0f mK)" % (c["th"][1] * 1e3), fontsize=9)
        Kall = list(th["K"][th["dK"] < np.maximum(abs(th["K"]), 10)])     # axis range from well-determined points
    else:
        Kall = []
        for tag in c["pts"]:
            P = PTS[tag]
            a.plot(float(P["K_th_Hz"]), float(P["V_mV"]) - c["top_pts"], "o", color="C3", ms=5)
            Kall.append(float(P["K_th_Hz"]))
        a.set_visible(False)                                   # two single spectra: not useful, left out
    a.set(xlabel=r"$K_{th}$ (Hz)", ylabel=r"position on the sensor peak, $V_{ch06}-V_{top}$ (mV)")
    # K per driven trace: kap from the Duffing fit, times the thermal area at the same position
    a = ax[1, 1]
    Vr_all = d["V"] - top
    c2 = calib(c, th, Vr_all, d)
    K, dK = du["kap"] * c2, du["dkap"] * c2
    good = np.isfinite(K) & np.isfinite(dK) & (dK < 3 * abs(K) + 5)
    a.errorbar(K[good], Vr_all[good], xerr=dK[good], fmt="o", color="C3", ecolor="0.6", ms=3, elinewidth=0.8)
    a.plot(K[~good & np.isfinite(K)], Vr_all[~good & np.isfinite(K)], "o", mfc="none", color="0.6", ms=3)
    a.set_title("driven Kerr fit per trace (Duffing lineshape, %.3g mV)" % np.median(d["amp"]), fontsize=9)
    a.set(xlabel=r"$K$ (Hz)")
    if len(Kall) < 4:                      # no thermal ladder: let the driven values set the range too
        Kall += list(K[good & (dK < np.maximum(abs(K), 10))])
    md = np.median(Kall); sg = 1.4826 * np.median(abs(np.array(Kall) - md)) if len(Kall) > 2 else abs(md) + 10
    xl = (min(md - 4 * sg, 0) - 5, max(md + 4 * sg, 0) + 5)                 # robust: median +- 4 sigma (MAD)
    for a in ax[1]:
        a.set_xlim(*xl)
    out = np.isfinite(K) & ((K < xl[0]) | (K > xl[1]))          # off-scale driven fits: marked at the edge
    a.plot(np.where(K[out] < xl[0], xl[0], xl[1]), Vr_all[out], ">", color="0.5", ms=5, mfc="none", label="off scale")
    if out.any():
        a.legend(fontsize=7, loc="lower right")
    if "ex" in c or "ex_th" in c:          # example positions a-d, fitted on the next page
        kt, Vt, kd = pick(c, th, Vr_all, d)
        z = np.loadtxt(os.path.join(HERE, "rowdata", c["th"][0] + ".csv"), delimiter=",")
        for i, col in enumerate(COL[:len(kd)]):
            for a, v in ((ax[0, 0], Vt[i]), (ax[1, 0], Vt[i]), (ax[0, 1], Vr_all[kd[i]]), (ax[1, 1], Vr_all[kd[i]])):
                a.axhline(v, color=col, lw=1.1)
            for a, x0, v in ((ax[0, 0], c["xl"][0][0], Vt[i]), (ax[0, 1], c["xl"][1][0], Vr_all[kd[i]])):
                a.text(x0 + (0.01 + 0.045 * i) * (c["xl"][0][1] - c["xl"][0][0]), v + 0.02, "%s" % "abcd"[i], color=col, fontsize=12, fontweight="bold")
            ax[1, 0].errorbar(z[kt[i], 3], Vt[i], xerr=z[kt[i], 4], fmt="o", color=col, ms=7, capsize=3)
            ax[1, 1].errorbar(K[kd[i]], Vr_all[kd[i]], xerr=dK[kd[i]], fmt="o", color=col, ms=7, capsize=3)
    for i, (v, col) in enumerate(zip(c.get("ex_drv", ()), COL)):      # driven-only examples (fits_A_positive.py)
        k = int(np.nanargmin(np.where(np.isfinite(K), abs(Vr_all - v), np.nan)))
        for a in ax[:, 1]:
            a.axhline(Vr_all[k], color=col, lw=1.1)
        ax[0, 1].text(c["xl"][1][0] + (0.01 + 0.045 * i) * (c["xl"][1][1] - c["xl"][1][0]), Vr_all[k] + 0.02, "abcd"[i],
                      color=col, fontsize=12, fontweight="bold")
        if xl[0] < K[k] < xl[1]:
            ax[1, 1].errorbar(K[k], Vr_all[k], xerr=dK[k], fmt="o", color=col, ms=7, capsize=3)
        else:
            ax[1, 1].plot(xl[1] if K[k] > xl[1] else xl[0], Vr_all[k], ">" if K[k] > xl[1] else "<", color=col, ms=9)
    for a in ax.ravel():
        a.axhline(0, color="0.4", ls="--", lw=0.8)
    for a in ax[1]:
        a.axvline(0, color="0.7", lw=0.6)
    ax[0, 0].set_ylim(max(min(yr), -1.6), min(max(yr), 1.6))
    fig.suptitle(c["title"] + ": thermal (left) and driven (right) softening, and K from each" +
                 ("; examples a-d fitted on the next page" if ("ex" in c or "ex_th" in c) else "") +
                 ("; driven traces a-d fitted on the next page" if "ex_drv" in c else ""), fontsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "figs", "compare_%s.png" % key), dpi=130); plt.close(fig)
    print("wrote compare_%s.png" % key, " ".join("%+.2f:%.1f+-%.1f" % t for t in zip(Vr_all[good], K[good], dK[good])))


MEMO = {"B": ["7 v8 1074"], "C": ["8 v8 1381", "9 v8 1708"]}


def figure_forced(key, hide=False, src=""):  # hide: leave out the fits whose free K was negative; src: positive_<key><src>.npz
    """maps on top; below, K held >= 0 (positive_soft.py): per thermal slice, per driven trace, and both together with the
    memo datasets.  Open symbols: the free fit was negative, the value is the forced one.  Examples a-d marked."""
    from overview_soft import memo_points
    c = CONF[key]; z = dict(np.load(os.path.join(HERE, "rowdata", "positive_%s%s.npz" % (key, src))))
    z["tK"] = np.where(z["tR"] < 1, z["tKp"], z["tK"])          # free fit in a local minimum: the K >= 0 solution is better
    if "vr" in c:
        tp = B.thermal(*c["th"])["top"]
        k = (z["tV"] + tp >= c["vr"][0]) & (z["tV"] + tp <= c["vr"][1])
        z.update({q: z[q][k] for q in ("tV", "tK", "tKp", "tR")})
    fig = plt.figure(figsize=(15, 10.5))
    gs = fig.add_gridspec(2, 6)
    am, ad = fig.add_subplot(gs[0, :3]), None
    ad = fig.add_subplot(gs[0, 3:], sharey=am)
    kt_, kd_, kb_ = (fig.add_subplot(gs[1, 2 * i:2 * i + 2], sharey=am) for i in range(3))
    # thermal map
    tag, T = c["th"]
    th = B.thermal(tag, T)
    m = np.load(os.path.join(HERE, "cache", tag + "_map.npz"))
    x, V, sm, f0, fref = m["x"], m["V"] - th["top"], m["sm"], m["f0"], float(m["fref"])
    dV = np.median(np.diff(V)); vmin = np.nanpercentile(sm[sm > 0], 30)
    im = am.imshow(np.clip(sm, vmin, None), aspect="auto", origin="lower", interpolation="nearest", cmap="Greens",
                   norm=LogNorm(vmin, np.nanmax(sm)), extent=[(x[0] - fref) * 1e3, (x[-1] - fref) * 1e3, V[0] - dV / 2, V[-1] + dV / 2])
    am.plot((f0 - fref) * 1e3, V, ".", color="C3", ms=3)
    am.set_title("thermal PSD vs sensor position: %s %s, peak at %.2f mV" % tuple(tag.split("_")[1:] + [th["top"]]), fontsize=9)
    plt.colorbar(im, ax=am, label="fW/Hz (smoothed)")
    am.set(xlabel="f - %.4f MHz (kHz)" % fref, ylabel=r"position on the sensor peak, $V_{ch06}-V_{top}$ (mV)", xlim=c["xl"][0])
    yr = [V[0], V[-1]]
    # driven map
    ver, L = D.load(c["drv"][0]); (r0, r1), d = L[c["drv"][1]]
    top = D.top(d["V"], np.where(d["snr"] > 8, d["Rpk"], 0))
    du = DF.fit_ladder(ver, (r0, r1), d)
    o = np.argsort(d["V"]); Vr, r, f = d["V"][o] - top, d["r"][o] * 1e6, d["f"][o]
    ok = d["snr"][o] > 8
    fdr = np.nanmedian(d["fpk"][o][ok])
    dV = np.median(np.diff(Vr)); vmin = max(np.nanpercentile(r, 20), 1e-3)
    im = ad.imshow(np.clip(r, vmin, None), aspect="auto", origin="lower", interpolation="nearest", cmap="Reds", norm=LogNorm(vmin, np.nanmax(r)),
                   extent=[(np.nanmin(f) - fdr) / 1e3, (np.nanmax(f) - fdr) / 1e3, Vr[0] - dV / 2, Vr[-1] + dV / 2])
    ad.plot((d["fpk"][o][ok] - fdr) / 1e3, Vr[ok], ".", color="k", ms=3, label="foldover peak")
    ad.plot((du["f0"][o] - fdr) / 1e3, Vr, "o", mfc="none", color="C0", ms=3, label="fitted $f_0$")
    ad.legend(fontsize=7, loc="lower right")
    ad.set_title("%s runs %d-%d, %.3g mV drive, peak at %.2f mV" % (ver, r0, r1, np.median(d["amp"]), top), fontsize=9)
    ad.set(xlabel="drive frequency - %.4f MHz (kHz)" % (fdr / 1e6), xlim=c["xl"][1])
    plt.colorbar(im, ax=ad, label="|V_r| (uV)")
    yr += [Vr[0], Vr[-1]]
    # K >= 0: filled where the free fit was already >= 0, open where it was negative
    held_t, held_d = z["tK"] < 0, z["dK"] < 0
    st, sd_ = (~held_t, ~held_d) if hide else (np.ones(len(held_t), bool), np.ones(len(held_d), bool))
    mem = memo_points(MEMO[key])
    xl = c["kxl"]
    for a, held, val, VV, mk, col in ((kt_, held_t, z["tKp"], z["tV"], "o", "C2"), (kb_, held_t, z["tKp"], z["tV"], "o", "C2")):
        a.plot(val[~held], VV[~held], mk, color=col, ms=3.5, label="thermal" if a is kb_ else "free fit $\\geq$ 0")
        if not hide:
            a.plot(val[held], VV[held], mk, mfc="none", color=col, ms=3.5, label=None if a is kb_ else "free fit < 0: forced value")
    for a, ms in ((kd_, 4.5), (kb_, 5.5)):
        for held, fill in ((~held_d, None),) + (() if hide else ((held_d, "none"),)):
            a.errorbar(z["dKp"][held], z["dV"][held], xerr=z["ddKp"][held], fmt="s", color="C3", mfc=fill, ecolor="C3", ms=ms,
                       elinewidth=0.8, label="driven" if (a is kb_ and fill is None) else None)
    for lab, vr, K, dK, Kth in mem:
        kb_.errorbar(K, vr, xerr=dK, fmt="D", color="k", ms=6, capsize=2, label="memo datasets (satellites)" if lab == mem[0][0] else None)
        kb_.annotate(lab, (K, vr), textcoords="offset points", xytext=(5, 4), fontsize=8)
    for sg, y in ((-1, 0.03), (1, 0.97)):                  # medians on each side of the peak
        kb_.text(0.97, y, "%s the top: thermal %.0f Hz, driven %.0f Hz (medians)" % ("below" if sg < 0 else "above",
                 np.median(z["tKp"][(np.sign(z["tV"]) == sg) & st]), np.median(z["dKp"][(np.sign(z["dV"]) == sg) & sd_])),
                 transform=kb_.transAxes, ha="right", va="bottom" if sg < 0 else "top", fontsize=8)
    for a, VV, val in ((kt_, z["tV"][st], z["tKp"][st]), (kd_, z["dV"][sd_], z["dKp"][sd_]),
                       (kb_, np.r_[z["tV"][st], z["dV"][sd_]], np.r_[z["tKp"][st], z["dKp"][sd_]])):
        out = val > xl[1]                                   # off scale: marked at the edge
        a.plot(np.full(out.sum(), xl[1]), VV[out], ">", color="0.5", ms=5, mfc="none")
        a.set_xlim(*xl); a.axvline(0, color="0.7", lw=0.6)
    kt_.set(xlabel=r"$K_{th}$ (Hz)", ylabel=r"position on the sensor peak, $V_{ch06}-V_{top}$ (mV)")
    q = r"only fits with free $K\geq0$" if hide else r"$K\geq0$"
    kt_.set_title(r"thermal Kerr fit per slice, %s (T = %.0f mK)" % (q, T * 1e3), fontsize=9)
    kd_.set(xlabel="K (Hz)"); kd_.set_title(r"driven Kerr fit per trace, %s (%.3g mV)" % (q, np.median(d["amp"])), fontsize=9)
    kb_.set(xlabel="K (Hz)"); kb_.set_title(r"both (%s) and the memo datasets" % q, fontsize=9)
    kt_.legend(fontsize=7, loc="center right"); kb_.legend(fontsize=7, loc="center right")
    # examples a-d (fitted on the next page)
    Vr_all = d["V"] - top
    kt, Vt, kd = pick(c, th, Vr_all, d)
    for i, col in enumerate(COL[:len(kd)]):
        jt = int(np.argmin(abs(z["tV"] - Vt[i]))); jd = int(np.argmin(abs(z["dV"] - Vr_all[kd[i]])))
        for a, v in ((am, Vt[i]), (kt_, Vt[i]), (ad, Vr_all[kd[i]]), (kd_, Vr_all[kd[i]])):
            a.axhline(v, color=col, lw=1.1)
        for a, xx, v in ((am, c["xl"][0], Vt[i]), (ad, c["xl"][1], Vr_all[kd[i]])):
            a.text(xx[0] + (0.01 + 0.045 * i) * (xx[1] - xx[0]), v + 0.02, "abcd"[i], color=col, fontsize=12, fontweight="bold")
        if not (hide and held_t[jt]):
            kt_.plot(z["tKp"][jt], z["tV"][jt], "o", color=col, mfc="none" if held_t[jt] else col, mew=2, ms=8)
        if not (hide and held_d[jd]):
            kd_.errorbar(z["dKp"][jd], z["dV"][jd], xerr=z["ddKp"][jd], fmt="s", color=col, mfc="none" if held_d[jd] else col, mew=2, ms=8,
                         capsize=3)
    for a in (am, ad, kt_, kd_, kb_):
        a.axhline(0, color="0.4", ls="--", lw=0.8)
    for a in (ad, kd_, kb_):
        plt.setp(a.get_yticklabels(), visible=False)
    am.set_ylim(max(min(yr), -1.6), min(max(yr), 1.6))
    fig.suptitle(c["title"] + (r": thermal (left) and driven (right) softening, and K from the fits whose free K is $\geq$ 0 "
                               "(negative free fits left out); a-d as in the comparison figure" if hide else
                               r": thermal (left) and driven (right) softening, and K (held $\geq$ 0) from each; examples a-d fitted on the next page"),
                 fontsize=10.5)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "figs", "compare_%s%s%s.png" % (key, "_pos" if hide else "", src)), dpi=130); plt.close(fig)
    print("wrote compare_%s%s%s.png" % (key, "_pos" if hide else "", src))


if __name__ == "__main__":
    for k in (sys.argv[1:] or CONF):
        if os.path.exists(os.path.join(HERE, "rowdata", "positive_%s.npz" % k)) and ("ex" in CONF[k] or "ex_th" in CONF[k]):
            figure_forced(k)
            figure_forced(k, hide=True)
        else:
            figure(k)
