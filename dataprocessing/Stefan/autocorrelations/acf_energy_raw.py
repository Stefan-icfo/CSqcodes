# -*- coding: utf-8 -*-
"""Energy autocorrelation <E(t)E(t+tau)> with E = x^2 + y^2 as measured: nothing subtracted, so it
tends to the constant <E>^2.  Also x^2 and y^2 separately.

Gaussian (Isserlis) prediction per burst, with the burst mean z0 and the centred field dz:
  <EE> = <E>^2 + |C|^2 + |D|^2 + 2|z0|^2 Re C + 2 Re(z0*^2 D),  C = <dz*(t)dz(t+tau)>, D = <dz(t)dz(t+tau)>
  <XX> = <X>^2 + 2 Cxx^2 + 4 x0^2 Cxx   (X = x^2; same for y)
The residual data - prediction is what a Gaussian signal cannot produce.
Fits: exp  a e^{-t/tau_E} + c (Gamma_E = 1/4 pi tau_E);  osc2  a e^{-2t/tau}[cos wt + sin wt/(w tau)]^2 + c
+ B cos(2 pi f2 t + ph) (Gamma = 1/2 pi tau).
"""
import os, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import acf_core as A

GROUPS = [("v3 380-385 autocorr", "CD12_B5_F4v3.db", range(380, 386), 3e-3),
          ("v3 388, 389, 391 backg", "CD12_B5_F4v3.db", (388, 389, 391), 3e-3),
          ("v7 45-94 backg", "CD12_B5_F4v7.db", range(45, 95), 3e-3),
          ("v8 1808-1811 demod at osc0", "CD12_B5_F4v8.db", range(1808, 1812), 0.6e-3),
          ("v8 1854-1857 noisy_construction", "CD12_B5_F4v8.db", range(1854, 1858), 0.6e-3)]
DT, NL, CACHE = 9.1022e-6, 1500, "acf_energy_raw.npz"
KEYS = ("GE", "PE", "ME2", "GX", "PX", "MX2", "GY", "PY", "MY2", "C")


def xc(a, b, nlag):
    """<conj(a(t)) b(t+tau)>, unbiased."""
    n = 1 << (2 * len(a) - 1).bit_length()
    return np.fft.ifft(np.conj(np.fft.fft(a, n)) * np.fft.fft(b, n))[:nlag] / (len(a) - np.arange(nlag))


def per_run(db, run):
    d = A.load(db, run, maxsamp=1200000)
    k = int(round(DT / d["dt"]))
    n_ = NL * k
    S, w, off = dict.fromkeys(KEYS, 0), 0, []
    for i, j in d["bursts"]:
        if j - i < 4 * n_:
            continue
        x, y = d["x"][i:j], d["y"][i:j]
        z = x + 1j * y
        z0 = z.mean()
        dz = z - z0
        E, X, Y = x * x + y * y, x * x, y * y
        C, D = xc(dz, dz, n_)[::k], xc(np.conj(dz), dz, n_)[::k]
        Cxx, Cyy = xc(dz.real, dz.real, n_)[::k].real, xc(dz.imag, dz.imag, n_)[::k].real
        v = dict(GE=xc(E, E, n_)[::k].real, ME2=E.mean() ** 2,
                 PE=E.mean() ** 2 + np.abs(C) ** 2 + np.abs(D) ** 2 + 2 * abs(z0) ** 2 * C.real
                    + 2 * (np.conj(z0) ** 2 * D).real,
                 GX=xc(X, X, n_)[::k].real, MX2=X.mean() ** 2, PX=X.mean() ** 2 + 2 * Cxx ** 2 + 4 * z0.real ** 2 * Cxx,
                 GY=xc(Y, Y, n_)[::k].real, MY2=Y.mean() ** 2, PY=Y.mean() ** 2 + 2 * Cyy ** 2 + 4 * z0.imag ** 2 * Cyy,
                 C=C)
        for kk in KEYS:
            S[kk] = S[kk] + (j - i) * v[kk]
        w += j - i
        off.append(abs(z0) ** 2 / np.mean(np.abs(dz) ** 2))
    o = {kk: S[kk] / w for kk in KEYS}
    o.update(off=np.mean(off), T=d["T_mK"])
    return o


C = dict(np.load(CACHE)) if os.path.exists(CACHE) else {}
for name, db, runs, _ in GROUPS:
    for r in runs:
        tag = "%s_%d" % (db, r)
        if tag + "_T" in C:
            continue
        try:
            o = per_run(db, r)
        except Exception as ex:
            print(tag, "skipped:", ex, flush=True)
            continue
        for kk, v in o.items():
            C[tag + "_" + kk] = v
        print(tag, "<EE>(0)/<E>^2 = %.3f  |z0|^2/<|dz|^2> = %.4f" % (o["GE"][0] / o["ME2"], o["off"]), flush=True)
        np.savez(CACHE, **C)


def m_exp(t, a, s, c): return a * np.exp(-t / abs(s)) + c
def m_osc2(t, a, s, f, c, b, f2, ph):
    w = 2 * np.pi * abs(f)
    return (a * np.exp(-2 * t / abs(s)) * (np.cos(w * t) + np.sin(w * t) / (w * abs(s))) ** 2 + c
            + b * np.cos(2 * np.pi * f2 * t + ph))


def fit(fn, t, y, seeds):
    b = None
    for p0 in seeds:
        try:
            p, _ = curve_fit(fn, t, y, p0=p0, maxfev=20000)
            r = float(np.sqrt(np.mean((y - fn(t, *p)) ** 2)))
            b = (r, p) if b is None or r < b[0] else b
        except Exception:
            pass
    return b


lag = np.arange(NL) * DT
out = {}
for fname, sel in (("acf_energy_raw_v37.png", GROUPS[:3]), ("acf_energy_raw_v8.png", GROUPS[3:])):
    fig, axs = plt.subplots(len(sel), 3, figsize=(17, 4.3 * len(sel)))
    for gi, (name, db, runs, xr) in enumerate(sel):
        runs = [r for r in runs if "%s_%d_T" % (db, r) in C]
        G = {kk: np.mean([C["%s_%d_%s" % (db, r, kk)] for r in runs], 0) for kk in KEYS}
        sE = np.std([C["%s_%d_GE" % (db, r)] for r in runs], 0) / np.sqrt(len(runs))
        T = np.mean([C["%s_%d_T" % (db, r)] for r in runs])
        off = np.mean([C["%s_%d_off" % (db, r)] for r in runs])
        u = 1 / G["ME2"]                            # plot in units of <E>^2 -> constant level = 1
        m = (lag > 0) & (lag <= 12e-3 if xr > 1e-3 else lag <= 3e-3)
        t, y = lag[m], G["GE"][m] * u
        fe = fit(m_exp, t, y, [(1.0, 2e-4 if xr > 1e-3 else 5e-5, 1.0)])
        fo = fit(m_osc2, t, y, [(1.0, s, f, 1.0, 0.05, 1716.6, ph) for s in ((2e-4, 4e-4, 8e-4) if xr > 1e-3 else (2e-5, 4e-5, 8e-5))
                                for f in ((250., 400., 600.) if xr > 1e-3 else (2e3, 5e3)) for ph in (0.0, 3.0)])
        o = dict(nrun=len(runs), T_mK=T, offset_frac=off, g0=G["GE"][0] * u, g1lag=G["GE"][1] * u,
                 tauE_ms=abs(fe[1][1]) * 1e3, GammaE=1 / (4 * np.pi * abs(fe[1][1])), cE=fe[1][2], rmsE=fe[0])
        if fo is not None:
            o.update(tau_osc2_ms=abs(fo[1][1]) * 1e3, Gamma_osc2=1 / (2 * np.pi * abs(fo[1][1])), f_osc2=abs(fo[1][2]),
                     rms_osc2=fo[0], B=abs(fo[1][4]), f2=abs(fo[1][5]))
        out[name] = {kk: float(v) for kk, v in o.items()}
        print(name, json.dumps(out[name]))
        z = lag <= xr
        a = axs[gi, 0]
        a.fill_between(lag[z] * 1e3, (G["GE"] * u - 3 * sE * u)[z], (G["GE"] * u + 3 * sE * u)[z], color="C0", alpha=0.25, lw=0)
        a.plot(lag[z] * 1e3, (G["GE"] * u)[z], ".", ms=3, color="C0", label=r"data $\langle E(t)E(t+\tau)\rangle$, $E=x^2+y^2$")
        a.plot(lag[z] * 1e3, (G["PE"] * u)[z], ":", color="k", lw=1.2, label="Gaussian prediction (offset + I/Q incl.)")
        a.plot(lag[z & m] * 1e3, m_exp(lag[z & m], *fe[1]), "-", color="C3", lw=1.5,
               label=r"exp: $\tau_E$=%.4f ms, $\Gamma_E=1/4\pi\tau_E$=%.0f Hz" % (o["tauE_ms"], o["GammaE"]))
        if fo is not None:
            a.plot(lag[z & m] * 1e3, m_osc2(lag[z & m], *fo[1]), "--", color="C2", lw=1.5,
                   label=r"osc$^2$+cos: $\tau$=%.4f ms, $\Gamma$=%.0f Hz, f=%.0f Hz" % (o["tau_osc2_ms"], o["Gamma_osc2"], o["f_osc2"]))
        a.axhline(1, color="0.5", lw=0.9, ls="--")
        a.text(0.98, 0.04, r"constant $\langle E\rangle^2$", transform=a.transAxes, ha="right", fontsize=8, color="0.4")
        a.set_ylim(0, None)
        a.set_title("%s   %d runs   %.0f mK   $|z_0|^2/\\langle|\\delta z|^2\\rangle$=%.3f" % (name, len(runs), T, off), fontsize=9)
        a.set_xlabel("lag (ms)"); a.set_ylabel(r"$\langle EE\rangle$ / $\langle E\rangle^2$"); a.legend(fontsize=6.8, loc="center right"); a.grid(alpha=0.3)
        a = axs[gi, 1]
        zz = lag <= (12e-3 if xr > 1e-3 else 3e-3)
        a.plot(lag[zz][1:] * 1e3, ((G["GE"] - G["PE"]) * u)[zz][1:], "-", color="C1", lw=0.9)
        a.axhline(0, color="0.6", lw=0.8)
        a.set_title("data $-$ Gaussian prediction, energy", fontsize=9)
        a.set_xlabel("lag (ms)"); a.set_ylabel(r"/ $\langle E\rangle^2$"); a.grid(alpha=0.3)
        a = axs[gi, 2]
        for kk, c, lb in (("X", "C0", "$x^2$"), ("Y", "C3", "$y^2$"), ("E", "k", "$E=x^2+y^2$")):
            a.plot(lag[z][1:] * 1e3, ((G["G" + kk] - G["P" + kk]) / G["M" + kk + "2"])[z][1:], "-", color=c, lw=1, label=lb)
        a.axhline(0, color="0.6", lw=0.8)
        a.set_title("per quadrature: data $-$ Gaussian prediction", fontsize=9)
        a.set_xlabel("lag (ms)"); a.set_ylabel(r"/ $\langle q\rangle^2$"); a.legend(fontsize=8); a.grid(alpha=0.3)
    fig.tight_layout(); fig.savefig(fname, dpi=130)
    print("wrote", fname)
json.dump(out, open("acf_energy_raw.json", "w"), indent=1)
