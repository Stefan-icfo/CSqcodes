"""Averaged strong sideband WITHOUT a step: DK line on a flat background. Average of the full-window rows of sbN_local.json,
each aligned on its data peak (3-point smoothed) and divided by the peak value; errors = row scatter / sqrt(n). Grid search over
Gamma and kappa = a*Gamma (proportional to K at fixed temperature; x0, A, N0 refitted), then scans of Gamma at fixed kappa and of kappa at
fixed Gamma around the best fit; comparison with the step models of sb1_local. Usage: python sb1_nostep.py [N] (default 1).
Writes sbN_nostep.png, sbN_step_avg.png, sbN_nostep.json."""
import os, sys, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import sb_dk_fit as SB
N = sys.argv[1] if len(sys.argv) > 1 else "1"; LAB = [l for l in SB.LABELS if l.split()[0] == N][0]; T = "#%s, T = %s" % (LAB, SB.TMK[N])
J = json.load(open(os.path.join(SB.HERE, "sb%s_local.json" % N)))
J["rows"] = [r for r in J["rows"] if not SB.hits_excl(r["w0"], r["W"], SB.excl_of(LAB))]        # rows next to fixed spurious lines
XG = np.linspace(-1.5, 1.5, 121)


def average(nm):
    st = []
    for r in J["rows"]:
        if r["W"] < 1.8:
            continue
        x, y = np.array(r[nm]["x"]), np.array(r[nm]["y"]); ys = np.convolve(y, np.ones(3) / 3, "same"); k = np.argmax(ys[2:-2]) + 2
        st.append(np.interp(XG, x - x[k], y / ys[k], left=np.nan, right=np.nan))
    st = np.array(st); return np.nanmean(st, 0), np.nanstd(st, 0, ddof=1) / np.sqrt(np.sum(np.isfinite(st), 0)), len(st)


def shape(x, x0, G, a):
    return SB.ev(SB.dk(float(a)), (x - x0) / G) / (G * 1e3)


def step(x, x0, G):
    return 0.5 + np.arctan((x - x0) / G) / np.pi


def lin(y, s, cols):                                                            # weighted linear least squares, returns coef, chi2
    M = np.array(cols).T / s[:, None]; c = np.linalg.lstsq(M, y / s, rcond=None)[0]; return c, float(np.sum((M @ c - y / s) ** 2))


def best_x0(y, s, G, a, X0=np.linspace(-0.8, 0.8, 161)):
    out = None
    for x0 in X0:
        (A, N0), ch = lin(y, s, [shape(XG, x0, G, a), np.ones_like(XG)])
        if A > 0 and (out is None or ch < out[-1]):
            out = (x0, A, N0, ch)
    return out


y, s, nrow = average("up")
GG, KK = np.geomspace(0.04, 0.8, 36), np.linspace(0, 0.6, 31)
CH = np.full((len(KK), len(GG)), np.inf)
for i, kap in enumerate(KK):
    for j, G in enumerate(GG):
        r = best_x0(y, s, G, kap / G)
        if r:
            CH[i, j] = r[-1]
i, j = np.unravel_index(np.argmin(CH), CH.shape)
f = lambda x, x0, G, a, A, N0: N0 + A * shape(x, x0, G, a)
r0 = best_x0(y, s, GG[j], KK[i] / GG[j])
p, _ = curve_fit(f, XG, y, p0=[r0[0], GG[j], KK[i] / GG[j], r0[1], r0[2]], sigma=s, bounds=([-1, 0.02, 0, 0, -1], [1, 2, 20, np.inf, 1]))
x0b, Gb, ab, Ab, Nb = p; kb = ab * Gb; chb = float(np.sum(((y - f(XG, *p)) / s) ** 2)); dof = len(XG) - 5
print("best DK flat: Gamma %.3f kHz  a %.2f  kappa=a*Gamma %.3f kHz  chi2/dof %.1f (grid min %.1f)" % (Gb, ab, kb, chb / dof, CH.min() / dof))
scanG = [(fac, best_x0(y, s, Gb * fac, kb / (Gb * fac))) for fac in (0.6, 0.8, 1.25, 1.6)]
scanK = [(fac, best_x0(y, s, Gb, kb * fac / Gb)) for fac in (0, 0.5, 1.5, 2)]
for nm, sc in (("Gamma", scanG), ("kappa", scanK)):
    print(" scan %s:" % nm, " ".join("x%.2g -> chi2/best %.2f" % (fac, r[-1] / chb) for fac, r in sc))
# comparison models with the same weights
fL = lambda x, x0, G, A, N0: N0 + A * shape(x, x0, G, 0)
pL = curve_fit(fL, XG, y, p0=[0, 0.4, 1e3, 0.1], sigma=s, bounds=([-1, 0.02, 0, -1], [1, 2, np.inf, 1]))[0]
fLS = lambda x, x0, G, A, N0, P: N0 + P * step(x, x0, G) + A * shape(x, x0, G, 0)
pLS = curve_fit(fLS, XG, y, p0=[0, 0.35, 1e3, 0.05, 0.2], sigma=s, bounds=([-1, 0.02, 0, -1, -2], [1, 2, np.inf, 1, 2]))[0]
fDS = lambda x, x0, G, a, A, N0, P: N0 + P * step(x, x0, G) + A * shape(x, x0, G, a)
best = None
for a0 in (0.0, 0.3, 0.6, 1.0):
    try:
        q = curve_fit(fDS, XG, y, p0=[pLS[0], pLS[1], a0, pLS[2], pLS[3], pLS[4]], sigma=s, bounds=([-1, 0.02, 0, 0, -1, -2], [1, 2, 20, np.inf, 1, 2]))[0]
        c = float(np.sum(((y - fDS(XG, *q)) / s) ** 2))
        if best is None or c < best[1]:
            best = (q, c)
    except RuntimeError:
        pass
pDS = best[0]
ch = {k: float(np.sum(((y - fn(XG, *pp)) / s) ** 2)) / (len(XG) - len(pp)) for k, fn, pp in
      (("Lorentzian, flat", fL, pL), ("DK, flat", f, p), ("Lorentzian + step", fLS, pLS), ("DK + step", fDS, pDS))}
print(" chi2/dof:", ch, "| DK+step a %.2f P %.3f; L+step P %.3f" % (pDS[2], pDS[5], pLS[4]))
yl, sl, _ = average("lo")
pLl = curve_fit(fL, XG, yl, p0=[0, 0.3, 1e3, 0.5], sigma=sl, bounds=([-1, 0.02, 0, -1], [1, 2, np.inf, 2]))[0]
chl = float(np.sum(((yl - fL(XG, *pLl)) / sl) ** 2)) / (len(XG) - 4); print(" weak sideband, Lorentzian flat: chi2/dof %.2f, Gamma %.3f" % (chl, pLl[1]))
# ---- figure ----
fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))
cols = plt.cm.coolwarm(np.linspace(0, 1, 4))
for a, sc, nm, lab in ((ax[0], scanG, "Gamma", lambda fac: r"$\Gamma=%.2f$ kHz ($\times%.2g$)" % (Gb * fac, fac)),
                       (ax[1], scanK, "kappa", lambda fac: r"$\kappa=%.2f$ kHz ($\times%.2g$)" % (kb * fac, fac))):
    a.errorbar(XG, y, s, fmt="none", ecolor="0.75", lw=0.8); a.plot(XG, y, color="0.35", lw=1.4, label="data, mean of %d rows" % nrow)
    a.plot(XG, f(XG, *p), color="k", lw=1.6, label=r"best: $\Gamma=%.2f$ kHz, $\kappa=a\Gamma=%.2f$ kHz" % (Gb, kb))
    for (fac, r), c in zip(sc, cols):
        G = Gb * fac if nm == "Gamma" else Gb; kap = kb if nm == "Gamma" else kb * fac
        a.plot(XG, r[2] + r[1] * shape(XG, r[0], G, kap / G), color=c, lw=1.1, label=lab(fac) + r": $\chi^2$ $\times%.1f$" % (r[-1] / chb))
    a.set(xlabel=r"outward from the tone, $x$ (kHz, from the data peak)", ylabel="PSD / peak", ylim=(0, 1.15),
          title=("varying $\\Gamma$ at fixed $\\kappa$ (same $K$)" if nm == "Gamma" else "varying $\\kappa$ (i.e. $K$) at fixed $\\Gamma$"))
    a.legend(fontsize=7)
a = ax[2]
im = a.pcolormesh(GG, KK, np.log10(CH / CH.min()), shading="auto", cmap="viridis", vmax=1.5)
a.contour(GG, KK, CH / CH.min(), levels=[1.1, 1.5, 2, 4], colors="w", linewidths=0.7)
a.plot(Gb, kb, "r*", ms=12); a.set(xscale="log", xlabel=r"$\Gamma$ (kHz)", ylabel=r"$\kappa=a\Gamma$ (kHz)", title=r"$\log_{10}\chi^2/\chi^2_{\min}$, flat background")
fig.colorbar(im, ax=a); fig.suptitle("%s: averaged strong sideband, DK line on a flat background (no step)" % T, fontsize=10)
fig.tight_layout(); fig.savefig(os.path.join(SB.HERE, "sb%s_nostep.png" % N), dpi=130); plt.close(fig)
# ---- same average with the step (chapter 2) ----
fig, ax = plt.subplots(1, 2, figsize=(13, 4.4))
a = ax[0]
a.errorbar(XG, y, s, fmt="none", ecolor="0.75", lw=0.8); a.plot(XG, y, color="0.35", lw=1.4, label="data, mean of %d rows" % nrow)
a.plot(XG, f(XG, *p), "--", color="0.5", lw=1.1, label=r"DK, flat background (best, Ch. 1): $\chi^2/{\rm dof}=%.1f$" % ch["DK, flat"])
a.plot(XG, fLS(XG, *pLS), ":", color="C2", lw=1.6, label=r"Lorentzian + step: $P=%.2f$, $\chi^2/{\rm dof}=%.2f$" % (pLS[4], ch["Lorentzian + step"]))
a.plot(XG, fDS(XG, *pDS), "-", color="C3", lw=1.4, label=r"DK + step: $a=%.2f$, $P=%.2f$, $\chi^2/{\rm dof}=%.2f$" % (pDS[2], pDS[5], ch["DK + step"]))
a.plot(XG, pDS[4] + pDS[5] * step(XG, pDS[0], pDS[1]), "-.", color="0.3", lw=1, label=r"its background $N_0+P\,s(x)$ (the step)")
a.set(xlabel=r"outward from the tone, $x$ (kHz, from the data peak)", ylabel="PSD / peak", ylim=(0, 1.15), title="strong (upper) sideband")
a.legend(fontsize=7)
a = ax[1]
a.errorbar(XG, yl, sl, fmt="none", ecolor="0.75", lw=0.8); a.plot(XG, yl, color="0.35", lw=1.4, label="data, mean of %d rows" % nrow)
a.plot(XG, fL(XG, *pLl), "-", color="C3", lw=1.3, label=r"Lorentzian, flat background: $\chi^2/{\rm dof}=%.2f$" % chl)
a.set(xlabel=r"outward from the tone, $x$ (kHz, from the data peak)", ylabel="PSD / peak", title="weak (lower) sideband"); a.legend(fontsize=7)
fig.suptitle("%s: averaged sidebands with the step" % T, fontsize=10)
fig.tight_layout(); fig.savefig(os.path.join(SB.HERE, "sb%s_step_avg.png" % N), dpi=130); plt.close(fig)
json.dump(dict(Gb=Gb, ab=ab, kb=kb, chi_dof=chb / dof, n=nrow, scanG=[(fa, r[-1] / chb) for fa, r in scanG], scanK=[(fa, r[-1] / chb) for fa, r in scanK],
               chi=ch, pDS=list(pDS), pLS=list(pLS), weak_chi=chl, weak_G=pLl[1]), open(os.path.join(SB.HERE, "sb%s_nostep.json" % N), "w"), default=float)
