"""Stage A (handoff Sec. 5): reproducible harmonic screen of #1. Signal y = P - N - floor (fe_data) against x = f - f_F. The main strong
sideband +w_j is the 5-bin-smoothed maximum above +0.7 kHz; at m*w_j (m = +-1, +-2, +-3) an independent local fit (Lorentzian of free
centre within 0.8 kHz, HWHM 0.05-1.5 kHz, on a linear baseline, window +-W, weights P/sqrt(M), M = 1400) - a descriptive summary only.
Detection: area > 3 sigma and Delta chi^2 > 25 against the baseline-only fit, for W = 1.0, 1.5 and 2.0 kHz; else a 2-sigma upper
limit at x = m*w_j with the main sideband's width. Fixed (drive-independent) lines (lines.py, fixed_lines_1.json, and narrow lines of the background run) are masked in the tracking and in
all local fits. usage: python stageA.py -> out_v1/stageA_1.json, stageA_map_1.png, stageA_rows_1.png, stageA_harm_1.png"""
import os, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from scipy.optimize import curve_fit
import fe_data as FD

x, rows, C = FD.data(None, with_bursts=False); bw = np.median(np.diff(x)) * 1e3; MNOM = 1400.0
V = np.array([r["drive_uV"] for r in rows]) / 1e3; Y = np.array([r["P"] - r["N"] - r["floor"] for r in rows]); SIG = np.array([r["P"] for r in rows]) / np.sqrt(MNOM)
lor = lambda t, A, x0, g, b0, b1: A / np.pi * g / ((t - x0) ** 2 + g * g) + b0 + b1 * t      # A in fW/Hz * kHz
lin = lambda t, b0, b1: b0 + b1 * t


def local(y, s, xm, W, gfix=None):
    m = (np.abs(x - xm) < W) & (np.abs(x) > 0.7) & ~MASK(x); t = x[m] - xm; yy, ss = y[m], s[m]
    if m.sum() < 12:
        return None
    pb, _ = curve_fit(lin, t, yy, sigma=ss, absolute_sigma=True); c0 = np.sum(((yy - lin(t, *pb)) / ss) ** 2)
    pk = max(yy.max() - np.median(yy), 1e-3)
    try:
        if gfix is None:
            p, cv = curve_fit(lor, t, yy, p0=[pk * np.pi * 0.2, 0.0, 0.2, *pb], sigma=ss, absolute_sigma=True,
                              bounds=([-np.inf, -0.8, 0.05, -np.inf, -np.inf], [np.inf, 0.8, 1.5, np.inf, np.inf]), max_nfev=20000)
        else:
            f = lambda t, A, b0, b1: lor(t, A, 0.0, gfix, b0, b1)
            p3, cv3 = curve_fit(f, t, yy, p0=[pk * np.pi * gfix, *pb], sigma=ss, absolute_sigma=True)
            p, cv = np.array([p3[0], 0.0, gfix, p3[1], p3[2]]), np.diag([cv3[0, 0], 0, 0, cv3[1, 1], cv3[2, 2]])
    except Exception:
        return None
    c1 = np.sum(((yy - lor(t, *p)) / ss) ** 2)
    return dict(x0=float(xm + p[1]), A=float(p[0] * 1e3), sA=float(np.sqrt(cv[0, 0]) * 1e3), g=float(p[2]), sx0=float(np.sqrt(abs(cv[1, 1]))),
                dchi2=float(c0 - c1), chi2=float(c1 / max(len(t) - 5, 1)), n=int(len(t)))


# ---- fixed (drive-independent) lines: narrow lines of the background run, and the fixed lines of lines.py (fixed_lines_1.json) ----
Nb = C["N"]; med = np.array([np.median(Nb[max(0, i - 10):i + 11]) for i in range(len(Nb))]); sN = Nb / np.sqrt(MNOM * 5)
spur_bg = x[(Nb - med) > 6 * sN]
FL = json.load(open(os.path.join(FD.OUT, "fixed_lines_1.json"))); PAD = FL["pad_kHz"]
IV = [(l["lo"] - PAD, l["hi"] + PAD) for l in FL["fixed"]] + [(s_ - 0.15, s_ + 0.15) for s_ in spur_bg]; spur_fixed = np.array([l["x"] for l in FL["fixed"]])
MASK = lambda t: np.any([(t > a_) & (t < b_) for a_, b_ in IV], 0)
print("background-run lines at x =", np.round(spur_bg, 2)); print("masked fixed lines at x =", np.round(spur_fixed, 2))

# ---- harmonic screen ----
out = []
for r, y, s, v in zip(rows, Y, SIG, V):
    o = dict(drive_mV=float(v), rid=r["rid"])
    if v >= 0.3:
        ys = np.convolve(y, np.ones(5) / 5, "same"); ok = (x > 0.7) & ~MASK(x); w = float(x[ok][np.argmax(ys[ok])]); o["w"] = w
        main = local(y, s, w, 1.5); o["main"] = main; g1 = main["g"] if main else 0.2
        for m in (-1, 2, -2, 3, -3):
            xm = m * (main["x0"] if main else w); res = {}
            for W in (1.0, 1.5, 2.0):
                f = local(y, s, xm, W); res["W%.1f" % W] = f
            det = all(f is not None and f["A"] > 3 * f["sA"] and f["dchi2"] > 25 for f in res.values())
            ul = local(y, s, xm, 1.5, gfix=g1)
            o["m%+d" % m] = dict(xm=float(xm), detected=bool(det), fits=res, ul2s=float(max(ul["A"], 0) + 2 * ul["sA"]) if ul else None,
                                 A_fixed=float(ul["A"]) if ul else None, sA_fixed=float(ul["sA"]) if ul else None)
    out.append(o)
print("\n drive   w_j | main: area (kfW) HWHM | m=-1 | m=+2: det, x0/w, area | m=-2 | m=+3 | m=-3   (area in kfW, UL = 2-sigma at m*w_j, width of main)")
for o in out:
    if "w" not in o:
        continue
    def fm(m):
        h = o["m%+d" % m]; f = h["fits"]["W1.5"]
        return ("DET x0/w %.2f A %.1f+-%.1f g %.2f" % (f["x0"] / o["main"]["x0"], f["A"] / 1e3, f["sA"] / 1e3, f["g"]) if h["detected"]
                else "UL %.2f (fixed-x fit %.2f+-%.2f)" % (h["ul2s"] / 1e3, h["A_fixed"] / 1e3, h["sA_fixed"] / 1e3))
    print(" %.3f %5.2f | %.1f %.2f | %s | %s | %s | %s | %s" % (o["drive_mV"], o["w"], o["main"]["A"] / 1e3, o["main"]["g"], fm(-1), fm(2), fm(-2), fm(3), fm(-3)))
json.dump(dict(provenance=FD.provenance(), bin_Hz=bw, M_nominal=MNOM, spur_bg=spur_bg.tolist(), spur_fixed=spur_fixed.tolist(), rows=out,
               metadata=[{k: v for k, v in r.items() if k not in ("x", "P", "N", "M")} for r in rows]),
          open(os.path.join(FD.OUT, "stageA_1.json"), "w"), indent=1, default=float)

# ---- figures ----
lv = np.log10(V * 1e3); ed = np.r_[lv[0] - 0.04, (lv[1:] + lv[:-1]) / 2, lv[-1] + 0.04]; X = np.abs(x) < 45
xe = np.append(x[X] - bw / 2e3, x[X][-1] + bw / 2e3)
fig, a = plt.subplots(figsize=(13, 8))
pc = a.pcolormesh(xe, ed, np.maximum(Y[:, X], 0.02), cmap="magma", norm=LogNorm(vmin=0.05, vmax=50)); fig.colorbar(pc, ax=a, pad=0.01, label="P - N - floor (fW/Hz)")
W_ = np.array([o.get("w", np.nan) for o in out])
for m, ls in ((1, "-"), (-1, "-"), (2, "--"), (-2, "--"), (3, ":"), (-3, ":")):
    a.plot(m * W_, lv, ls, color="c", lw=0.8, alpha=0.8)
a.set(xlabel=r"$x = f - f_F$ (kHz)", ylabel=r"log$_{10}$(drive / $\mu$V)", title="#1 (v2 951-1025), fridge 34 mK: signal on a log scale; cyan: $m\\,\\omega_j$ "
      "(m = $\\pm1$ solid, $\\pm2$ dashed, $\\pm3$ dotted), $\\omega_j$ = strong-sideband maximum")
fig.tight_layout(); fig.savefig(os.path.join(FD.OUT, "stageA_map_1.png"), dpi=110); plt.close(fig)

sel = [i for i, v in enumerate(V) if round(v, 3) in (0.0, 0.552, 1.145, 2.374, 4.102, 5.907, 7.088, 8.506)]
fig, ax = plt.subplots(len(sel), 1, figsize=(13, 2.3 * len(sel)), sharex=True)
for a, i in zip(ax, sel):
    a.semilogy(x, np.maximum(Y[i], 1e-2), color="k", lw=0.6); a.semilogy(x, SIG[i], color="0.6", lw=0.5, label="1-sigma per bin")
    if "w" in out[i]:
        for m in (1, -1, 2, -2, 3, -3):
            h = out[i]["m%+d" % m] if m != 1 else None
            a.axvline(m * out[i]["main"]["x0"], color=("C3" if m > 0 else "C0"), ls="-" if abs(m) == 1 else ("--" if abs(m) == 2 else ":"), lw=0.8,
                      alpha=1.0 if (m == 1 or h["detected"]) else 0.4)
    for s_ in spur_fixed:
        a.axvline(s_, color="g", lw=0.5, alpha=0.5)
    a.set(ylim=(0.02, None), xlim=(-40, 45)); a.text(0.005, 0.85, "%.3f mV" % V[i], transform=a.transAxes, fontsize=9)
ax[0].set_title("#1: P - N - floor; red/blue: strong/weak side at $m\\,\\omega_j$ (solid 1, dashed 2, dotted 3; faint = not detected); green: fixed-x excess", fontsize=9)
ax[-1].set_xlabel(r"$x = f - f_F$ (kHz)"); fig.tight_layout(); fig.savefig(os.path.join(FD.OUT, "stageA_rows_1.png"), dpi=110); plt.close(fig)

fig, ax = plt.subplots(1, 2, figsize=(13, 4.5))
for m, c, mk in ((1, "C3", "o"), (-1, "C0", "o"), (2, "C3", "s"), (-2, "C0", "s"), (3, "C3", "^"), (-3, "C0", "^")):
    vv, aa, ee, uu = [], [], [], []
    for o in out:
        if "w" not in o:
            continue
        if m == 1:
            vv.append(o["drive_mV"]); aa.append(o["main"]["A"] / 1e3); ee.append(o["main"]["sA"] / 1e3); uu.append(False); continue
        h = o["m%+d" % m]
        if h["detected"]:
            f = h["fits"]["W1.5"]; vv.append(o["drive_mV"]); aa.append(f["A"] / 1e3); ee.append(f["sA"] / 1e3); uu.append(False)
        elif h["ul2s"] is not None:
            vv.append(o["drive_mV"]); aa.append(h["ul2s"] / 1e3); ee.append(0); uu.append(True)
    vv, aa, ee, uu = map(np.array, (vv, aa, ee, uu))
    if len(vv):
        ax[0].errorbar(vv[~uu], aa[~uu], ee[~uu], fmt=mk, color=c, mfc=c if m > 0 else "none", ms=5, label="m = %+d" % m)
        ax[0].plot(vv[uu], aa[uu], "v", color=c, mfc="none", ms=5, alpha=0.6)
ax[0].set(xscale="log", yscale="log", xlabel="drive (mV)", ylabel="local Lorentzian area (k fW)", title="areas at $m\\,\\omega_j$ (open triangles: 2-sigma upper limits)")
ax[0].legend(fontsize=7, ncol=2)
for m, c in ((2, "C3"), (-2, "C0"), (3, "C3"), (-3, "C0")):
    vv = [o["drive_mV"] for o in out if "w" in o and o["m%+d" % m]["detected"]]
    rr = [o["m%+d" % m]["fits"]["W1.5"]["x0"] / o["main"]["x0"] for o in out if "w" in o and o["m%+d" % m]["detected"]]
    ax[1].plot(vv, rr, "s" if abs(m) == 2 else "^", color=c, mfc=c if m > 0 else "none", label="m = %+d" % m)
for m in (2, -2, 3, -3):
    ax[1].axhline(m, color="0.6", lw=0.6, ls=":")
ax[1].set(xscale="log", xlim=(0.25, 10), ylim=(-3.5, 3.5), xlabel="drive (mV)", ylabel=r"fitted centre / main $\omega_j$",
          title="offset test: detected peaks against $m\\,\\omega_j$")
if not any(o["m%+d" % m]["detected"] for o in out if "w" in o for m in (2, -2, 3, -3)):
    ax[1].text(0.5, 0.5, "no peak detected at m = +-2, +-3\n(fixed lines masked)", transform=ax[1].transAxes, ha="center")
fig.tight_layout(); fig.savefig(os.path.join(FD.OUT, "stageA_harm_1.png"), dpi=110); plt.close(fig)
