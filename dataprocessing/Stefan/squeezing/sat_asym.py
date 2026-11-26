# -*- coding: utf-8 -*-
"""Are the satellite peaks asymmetric, and does the asymmetry grow at low temperature?

[H, Eq. 11] makes each satellite a symmetric Lorentzian of HWHM Gamma.  It would become skewed if
omega_j itself fluctuated appreciably, i.e. if the fluctuations were a large fraction of the drive
amplitude -- the expansion parameter sqrt(n_th/n_d), which is largest in the cold, weakly driven
group A.  Satellites are stacked in an OUTWARD coordinate, x = s(f-f_F) - omega_j with s = +-1, so
that a skew away from the tone adds coherently for both instead of cancelling.  Diagnostic only."""
import os, csv, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import kerr_fit as K

ROW = os.path.join(K.HERE, "rowdata")
SETS = [("1 v2 951", "rows_1_v2_951.csv"), ("3 v4 29", "rows_3_v4_29.csv"),
        ("4 v4 152", "rows_4_v4_152.csv"), ("5 v5 4", "rows_5_v5_4.csv"),
        ("6 v5 66", "rows_6_v5_66.csv"), ("7 v8 1074", "rows_7_v8_1074.csv"),
        ("9 v8 1708", "rows_9_v8_1708.csv"), ("10 v11 2948", "rows_10_v11_2948.csv")]
SUM = {r["label"]: r for r in csv.DictReader(open(os.path.join(K.HERE, "kerr_summary.csv")))}
_bj = os.path.join(K.HERE, "satellite_Bj.json")          # written by satellite_Bj.py
BJ = json.load(open(_bj)) if os.path.exists(_bj) else {}
# rows whose satellite has a fixed noise line sitting on it -- excluded from both panels.  #10 has a
# forest of stationary spurs and at 20509 uV one of them lands inside the satellite itself.
BADROWS = {"10 v11 2948": [20509.0]}
# the left panel normally takes the median usable row; #10 is a forest of stationary spurs, so there
# the row is named explicitly -- 24611 uV has both a clean core and the least spur in the wings of
# any of its usable rows (the median rule would pick 17091, which has the most).
PICKROW = {"10 v11 2948": 24611.0}


def lor(x, A, x0, g, c):
    """strictly symmetric about x0: a constant background only.  A sloping background would make the
    reference curve itself asymmetric and hide the effect being measured."""
    return c + A * g * g / ((x - x0) ** 2 + g * g)


def stack(lab, f, want=0, only=None):
    """want = +1 / -1 for one satellite, 0 for both.  x runs OUTWARD from the tone.
    only = a drive in uV restricts the stack to that single row, which is then a plain slice."""
    d = [x for x in K.DATASETS if x[0] == lab][0]
    x, spec, drives, x_th, y_th, ts = K.cached(os.path.basename(d[1])[:-3], d[1], d[2],
                                               list(d[3]), d[4])
    hdr = open(os.path.join(ROW, f)).readline()
    G = float(hdr.split("Gamma=")[1].split()[0])
    nb = float(hdr.split("nbar=")[1]) + 0.5
    rows = [r for r in csv.DictReader(open(os.path.join(ROW, f)).readlines()[1:])
            if r["valid"] == "1"]
    fF, _ = K.find_tone(x, spec)
    df = (x - fF) * 1e3
    dbin = df[1] - df[0]
    bad = np.zeros_like(df, bool)                      # this dataset's own fixed spurious lines
    for lo_, hi_ in (d[6].get("excl_kHz") or []):
        bad |= (df > lo_) & (df < hi_)
    badrows = BADROWS.get(lab, [])
    use = [r for r in rows if float(r["wsat_kHz"]) > 4 * float(r["Gsat_kHz"])
           and float(r["drive_uV"]) not in badrows]
    if not use:
        return None
    half = max(min(6 * G, 0.35 * np.median([float(r["wsat_kHz"]) for r in use])), 8 * dbin)
    grid = np.arange(-half, half + dbin / 2, dbin)
    hs = [float(r[k]) for r in use for k in ("I_plus_fW", "I_minus_fW")
          if np.isfinite(float(r[k])) and float(r[k]) > 0]
    hmin = 0.05 * np.median(hs) if hs else 0.0
    acc, n = np.zeros_like(grid), 0
    nds, used = [], []
    for r in use:
        w = float(r["wsat_kHz"])
        if w < 2.2 * half or (only is not None and float(r["drive_uV"]) != only):
            continue
        n0 = n
        for s, key in ((+1, "I_plus_fW"), (-1, "I_minus_fW")):
            if want and s != want:
                continue
            h = float(r[key])
            if not np.isfinite(h) or h <= hmin:
                continue
            m = (np.abs(df - s * w) < half) & ~bad
            if m.sum() < 30:
                continue
            j = int(np.argmin(np.abs(drives - float(r["drive_uV"]))))
            xout = s * df[m] - w                       # + = away from the tone, for both satellites
            o = np.argsort(xout)
            acc += np.interp(grid, xout[o], (spec[j][m] * 1e15 / h)[o], left=np.nan, right=np.nan)
            n += 1
        nds.append(float(r["n_d"]))
        if n > n0:
            used.append(float(r["drive_uV"]))       # this row contributed at least one satellite
    return grid, acc / max(n, 1), n, G, nb, float(np.median(nds)) if nds else np.nan, used


def asym(g, y, G):
    """model-free: half-max widths outward vs inward, and peak-to-centroid, in units of Gamma"""
    z = y - np.nanmedian(np.r_[y[:20], y[-20:]])
    i = int(np.nanargmax(np.convolve(np.nan_to_num(z), np.ones(5) / 5, mode="same")))
    hm = z[i] / 2
    a = np.where(z[:i] < hm)[0]
    b = np.where(z[i:] < hm)[0]
    if not len(a) or not len(b):
        return np.nan, np.nan, np.nan
    win = g[i] - g[a[-1]]                              # inward side (towards the tone)
    wout = g[i + b[0]] - g[i]                          # outward side
    w = np.clip(np.nan_to_num(z), 0, None)
    cen = np.sum(g * w) / np.sum(w)
    # what the eye sees: the composite against its own mirror, point by point, in the wings.
    # No baseline subtraction -- subtracting a common edge level drives the weaker side to zero
    # and makes the ratio blow up; leaving any flat background in only biases R towards 1.
    d = g - g[i]
    band = (d > 2 * G) & (d < d.max()) & np.isfinite(y)
    if band.sum() < 5:
        return (wout - win) / (wout + win), (cen - g[i]) / G, np.nan
    mir = np.interp(g[i] - d[band], g, y, left=np.nan, right=np.nan)
    q = np.isfinite(mir) & (mir > 0)
    ratio = float(np.median(y[band][q] / mir[q])) if q.sum() > 4 else np.nan
    return (wout - win) / (wout + win), (cen - g[i]) / G, ratio


print("%-13s %6s %5s %7s %9s %11s %11s %s" %
      ("dataset", "T(mK)", "sats", "n_d", "sqrt(r)", "wing out/in", "half-max", "wing(+)  wing(-)"))
res = {}
for lab, f in SETS:
    s0 = stack(lab, f, 0)
    if s0 is None or s0[2] < 2:
        print("%-13s   too few usable satellites" % lab); continue
    g, y, n, G, nb, nd, used = s0
    ok = np.isfinite(y)
    if ok.sum() < 40:
        print("%-13s   too few usable satellites" % lab); continue
    g, y = g[ok], y[ok]
    A, cp, wr = asym(g, y, G)
    sk, br = [], {}
    for wsgn in (+1, -1):
        s1 = stack(lab, f, wsgn)
        if s1 and s1[2] >= 2:
            gg, yy = s1[0], s1[1]
            k = np.isfinite(yy)
            sk.append(asym(gg[k], yy[k], G)[2] if k.sum() > 40 else np.nan)
            if k.sum() > 40:
                br[wsgn] = (gg[k], yy[k], s1[2], s1[6])  # one branch, averaged over all its rows
        else:
            sk.append(np.nan)
    T = float(SUM[lab]["T_mid_mK"])
    res[lab] = dict(g=g, y=y, n=n, G=G, A=A, cp=cp, wr=wr, T=T, used=used, br=br,
                    r=np.sqrt(nb / nd) if nd else np.nan)
    print("%-13s %6.1f %5d %7.1f %9.2f %11.2f %11.3f   %6.2f  %6.2f"
          % (lab, T, n, nd, np.sqrt(nb / nd), wr, A, sk[0], sk[1]))

def draw(a, g, y, G, title, lbl="composite", fs=9, logy=True, mirror=True):
    """the satellite (stacked or a single row), its mirror image, and a core-matched Lorentzian"""
    a.plot(g, y, "-", lw=1.0, color="C0", label=lbl)
    if mirror:
        a.plot(-g, y, "-", lw=1.0, color="C3", alpha=0.8, label="its mirror image")
    p = None
    try:
        p, _ = curve_fit(lor, g, y, p0=[np.nanmax(y), 0.0, G, 0.0], maxfev=40000)
        fg = np.linspace(g.min(), g.max(), 1200)
        a.plot(fg, lor(fg, *p), ":", lw=1.2, color="k",
               label=r"Lorentzian fit to the satellite core (HWHM %.2f kHz)" % abs(p[2]))
    except Exception:
        pass
    hi = np.nanmax(y)
    if logy:
        a.set_yscale("log")
        a.set_ylim(max(np.nanmin(y) * 0.6, hi * 3e-3), hi * 2.4)
    else:
        a.set_ylim(0, hi * 1.30)
    a.set_xlabel(r"outward from tone, $s(f-f_F)-\omega_j$ (kHz)", fontsize=fs - 1)
    a.set_ylabel("normalised PSD", fontsize=fs - 1)
    a.legend(fontsize=fs - 2.5)
    a.set_title(title, fontsize=fs)
    return p


fig, ax = plt.subplots(2, 4, figsize=(19, 8))
for a, (lab, f) in zip(ax.ravel(), SETS):
    if lab not in res:
        a.set_visible(False); continue
    r = res[lab]
    draw(a, r["g"], r["y"], r["G"],
         r"%s   $T$=%.0f mK, $\sqrt{n_{th}/n_d}$=%.2f, outward/inward wing=%.2f"
         % (lab, r["T"], r["r"], r["wr"]))
fig.suptitle("Satellite asymmetry: composite against its own mirror image "
             "(positive x = away from the drive tone)", fontsize=11)
fig.tight_layout()
p = os.path.join(K.FIGS, "satellite_asymmetry.png")
fig.savefig(p, dpi=130)
plt.close(fig)
print("\nwrote", p)

# one wide, short panel per dataset for the foot of that dataset's figure page in the memos.  This
# one is a SINGLE drive row, not the stack, so that exactly one line on the heatmap identifies it.
one = {}
for lab, f in SETS:
    if lab not in res:
        continue
    r = res[lab]
    dv = PICKROW.get(lab) or r["used"][len(r["used"]) // 2]   # median row unless named explicitly
    if dv not in r["used"]:
        dv = r["used"][len(r["used"]) // 2]
    s = stack(lab, f, 0, only=dv)
    if s is None or s[2] < 1:
        continue
    g, y = s[0], s[1]
    ok = np.isfinite(y)
    if ok.sum() < 20:
        continue
    g, y = g[ok], y[ok]
    row = [q for q in csv.DictReader(open(os.path.join(ROW, f)).readlines()[1:])
           if float(q["drive_uV"]) == dv][0]
    b = r["br"].get(+1)

    # the memo page carries both views side by side: one slice, and one branch averaged over rows.
    # The panels print the *predicted* departure from Lorentzian, |B_j|*alpha of [H] SM Eq. (S27),
    # so it can be judged against the curve and its mirror by eye; the numerical wing ratio proved
    # an unreliable measure of that and is no longer quoted here.
    pred = BJ.get(lab)
    ptxt = (r", predicted $|B_j|\alpha$=%.2f" % pred["Balpha"]) if pred else ""
    fig, ax2 = plt.subplots(1, 2, figsize=(15.5, 3.0))
    draw(ax2[0], g, y, r["G"],
         r"Satellite fit: %s  $T$=%.0f mK --- one row at %.0f $\mu$V: $\omega_j$=%.2f kHz, "
         r"$\Gamma_{\mathrm{sat}}$=%.0f Hz%s"
         % (lab, r["T"], dv, float(row["wsat_kHz"]), float(row["Gsat_kHz"]) * 1e3, ptxt),
         lbl=r"both satellites of this row, folded", fs=8, logy=False)
    if b is None:
        ax2[1].set_visible(False)
    else:
        gb, yb, nb_ = b[:3]
        pf = draw(ax2[1], gb, yb, r["G"], "", lbl=r"$+\omega_j$ branch, %d rows" % nb_,
                  fs=8, logy=False, mirror=False)
        ax2[1].set_title(r"Satellite fit: %s  $T$=%.0f mK --- $+\omega_j$ branch averaged over %d rows%s%s"
                         % (lab, r["T"], nb_,
                            (", core %.0f Hz" % (abs(pf[2]) * 1e3)) if pf is not None else "",
                            ptxt), fontsize=8)
    fig.tight_layout()
    p = os.path.join(K.FIGS, "satpair_%s.png" % lab.replace(" ", "_"))
    fig.savefig(p, dpi=150)
    plt.close(fig)
    one[lab] = dv
    print("wrote %s  (row at %.0f uV)" % (p, dv))

# ONE BRANCH, averaged over every row that branch has, on a linear axis -- an alternative to the
# single row above: more averaging, but it never mixes the two satellites, which differ in height
print("\n%-13s %5s %7s %9s %9s   %s" %
      ("dataset", "rows", "core Hz", "wing", "Gsat Hz", "vs folded 1-row: core / wing"))
fig, ax = plt.subplots(2, 4, figsize=(19, 7.5))
for a, (lab, f) in zip(ax.ravel(), SETS):
    b = res.get(lab, {}).get("br", {}).get(+1)
    if b is None:
        a.set_visible(False); continue
    g, y, n = b[:3]
    r = res[lab]
    wr1 = asym(g, y, r["G"])[2]
    ttl = r"%s  $T$=%.0f mK, $+\omega_j$ branch, %d rows" % (lab, r["T"], n)
    p = draw(a, g, y, r["G"], ttl, lbl=r"$+\omega_j$ branch, %d rows averaged" % n,
             fs=9, logy=False)
    core = abs(p[2]) * 1e3 if p is not None else np.nan
    a.set_title(ttl + ", core %.0f Hz, wing %.2f" % (core, wr1), fontsize=9)
    print("%-13s %5d %7.0f %9.2f %9.0f" % (lab, n, core, wr1, r["G"] * 1e3))
fig.suptitle(r"One branch only ($+\omega_j$), every row normalised to its own height and averaged; "
             r"linear axis", fontsize=11)
fig.tight_layout()
p = os.path.join(K.FIGS, "satellite_branch.png")
fig.savefig(p, dpi=130)
plt.close(fig)
print("wrote", p)

branch_rows = {}
for lab in res:
    b = res[lab]["br"].get(+1)
    if b is None:
        continue
    g, y, n = b[:3]
    branch_rows[lab] = b[3]
    r = res[lab]
    fig, a = plt.subplots(figsize=(7.5, 2.6))
    ttl = r"%s   $T$=%.0f mK, $+\omega_j$ branch averaged over %d rows" % (lab, r["T"], n)
    pf = draw(a, g, y, r["G"], ttl, lbl=r"$+\omega_j$ branch, %d rows" % n, fs=8, logy=False)
    a.set_title(ttl + (", core %.0f Hz, wing %.2f" % (abs(pf[2]) * 1e3, asym(g, y, r["G"])[2])
                       if pf is not None else ""), fontsize=8)
    fig.tight_layout()
    p = os.path.join(K.FIGS, "satbranch_%s.png" % lab.replace(" ", "_"))
    fig.savefig(p, dpi=150)
    plt.close(fig)

# what each heatmap should mark: the single row of the left panel, the band of the right one
p = os.path.join(K.HERE, "satfit_rows.json")
json.dump({lab: dict(row=one.get(lab), band=branch_rows.get(lab)) for lab in res}, open(p, "w"),
          indent=1)
print("wrote", p)
