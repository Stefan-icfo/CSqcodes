# -*- coding: utf-8 -*-
"""Direct, model-free Kerr measurement from the quadrature time series.

Undriven, the nonlinearity has no signature in the quadrature statistics themselves -- [H] PRX
Sec. V and SM p.4: with F = 0 one has phi_j = 0 and <dx1^2> = <dx2^2>, <z^2> = 0.  Its only
undriven consequence is that the frequency depends on the amplitude.  That is measurable directly:

    E(t)     = |z|^2                                   instantaneous energy (V^2)
    w(t)     = arg( z*(t) z(t+m) ) / (m dt)            instantaneous frequency (rad/s, vs demod)
    dw/dE    = <dw dE> / <dE^2>                        slope, no lineshape model

The phase increment over a lag m is used instead of a derivative: it needs no differentiation of
noisy data and handles wrapping.  m must be short compared with the correlation time.

Converting to K = df/dn is calibration-free, exactly as for K_th in the memo: <E> corresponds to
nbar + 1/2 phonons, so K = (slope/2pi) * <E> / (nbar + 1/2).

This is also a control: additive detector noise alone is Gaussian and gives slope zero, so a
nonzero slope is evidence both of nonlinearity and that a mechanical mode is present at all.
"""
import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import acf_core as A
import acf_filter as F

RUNS = [("CD12_B5_F4v3.db", 380), ("CD12_B5_F4v3.db", 383), ("CD12_B5_F4v3.db", 391),
        ("CD12_B5_F4v7.db", 45), ("CD12_B5_F4v7.db", 48)]
MLAG = 4          # phase-increment lag in samples (<< correlation time ~40 samples)
NBIN = 24
EMIN = 0.15       # drop the lowest bins: there the phase is noise-dominated
CAL = 0.52        # estimator bias, from acf_kerr_selftest.py (stable over 50-400 Hz)
h, kB = 6.62607015e-34, 1.380649e-23


def slope_per_burst(x, y, dt, m):
    z = x + 1j * y
    z = z - z.mean()
    w = np.angle(z[:-m].conj() * z[m:]) / (m * dt)
    E = 0.5 * (np.abs(z[:-m]) ** 2 + np.abs(z[m:]) ** 2)
    return E, w


out = {}
fig, axs = plt.subplots(1, len(RUNS), figsize=(3.6 * len(RUNS), 3.6))
axs = np.atleast_1d(axs).ravel()
print("%-11s %-24s %6s %8s %9s %11s %10s %11s"
      % ("run", "experiment", "T(mK)", "f0(MHz)", "nbar+.5", "slope(Hz/V2)", "beta(Hz)",
         "K(Hz/phon)"))
for i, (db, run) in enumerate(RUNS):
    d = A.load(db, run)
    s = F.demod_settings(A.DB_DIR, db, run)
    f0 = float(s["freq"])
    T = d["T_mK"] * 1e-3
    nb = 1.0 / np.expm1(h * f0 / (kB * T)) + 0.5
    ests, curves = [], []
    for (lo, hi) in d["bursts"]:
        E, w = slope_per_burst(d["x"][lo:hi], d["y"][lo:hi], d["dt"], MLAG)
        Em = E.mean()
        k = E > EMIN * Em
        dE, dw = E[k] - E[k].mean(), w[k] - w[k].mean()
        ests.append(np.sum(dE * dw) / np.sum(dE * dE))
        b = np.linspace(EMIN * Em, np.percentile(E, 99.5), NBIN + 1)
        idx = np.digitize(E, b) - 1
        cur = [w[idx == j].mean() / (2 * np.pi) if (idx == j).sum() > 50 else np.nan
               for j in range(NBIN)]
        curves.append(cur)
    sl = float(np.mean(ests))                       # rad/s per V^2
    sle = float(np.std(ests) / np.sqrt(len(ests)))
    Emean = float(np.mean([np.mean(np.abs((d["x"][lo:hi] + 1j * d["y"][lo:hi])
                                          - (d["x"][lo:hi] + 1j * d["y"][lo:hi]).mean()) ** 2)
                           for lo, hi in d["bursts"]]))
    beta = sl / (2 * np.pi) * Emean / CAL           # Hz per <E>, i.e. per kB T of energy
    K = beta / nb
    Ke = sle / (2 * np.pi) * Emean / nb / CAL
    tag = "%s/%d" % (db.split("_F4")[1][:4].strip("."), run)
    print("%-11s %-24s %6.1f %8.3f %9.2f %11.4g %10.2f %11.3g +- %.2g"
          % (tag, d["name"][:24], d["T_mK"], f0 * 1e-6, nb, sl / (2 * np.pi), beta, K, Ke))
    out["%s:%d" % (db, run)] = dict(name=d["name"], T_mK=d["T_mK"], f0_Hz=f0, nbar_half=nb,
                                    slope_Hz_per_V2=sl / (2 * np.pi), mean_E_V2=Emean,
                                    beta_Hz=float(beta), K_Hz_per_phonon=float(K),
                                    K_err_Hz=float(Ke), mlag=MLAG, nburst=len(d["bursts"]))
    a = axs[i]
    C = np.array(curves, float)
    b = np.linspace(EMIN, np.percentile(E / Em, 99.5), NBIN + 1)
    xc = 0.5 * (b[1:] + b[:-1])
    mu, se = np.nanmean(C, 0), np.nanstd(C, 0) / np.sqrt(len(C))
    a.errorbar(xc, mu - np.nanmean(mu), yerr=se, fmt="o", ms=3, lw=0.8, color="C0", label="data")
    a.plot(xc, (sl / (2 * np.pi)) * Emean * (xc - np.nanmean(xc)), "-", color="C3", lw=1.6,
           label=r"slope $\to K=%.3g$ Hz" % K)
    a.axhline(0, color="0.6", lw=0.8)
    a.set_title("%s  %.0f mK\n%s" % (tag, d["T_mK"], d["name"][:22]), fontsize=8.5)
    a.set_xlabel(r"$E/\langle E\rangle$", fontsize=10)
    a.set_ylabel("mean frequency (Hz)", fontsize=10)
    a.legend(fontsize=7); a.grid(True, alpha=0.3)
fig.tight_layout(); fig.savefig("acf_kerr_direct.png", dpi=150)
json.dump(out, open("acf_kerr_direct.json", "w"), indent=1)
print("\nslope zero => no amplitude-frequency coupling (pure Gaussian noise).")
print("wrote acf_kerr_direct.png, acf_kerr_direct.json")
