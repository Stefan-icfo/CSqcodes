# -*- coding: utf-8 -*-
"""v23 autocorrelation series (7 gate steps x 5 _demodtimetrace runs, demod 3 at 1.25 MHz, full rate).

Per step, runs combined:
  spectrum of z: Lorentzian + white floor
  quadrature ACF |g1|: exponential from lag LQ on (the first lags are the detection chain)
  energy autocorrelation <E(t)E(t+tau)>/<E>^2, E = x^2 + y^2 as measured, nothing subtracted:
    broadband (dominated by a slow ~4.5% power fluctuation), and band-limited: z filtered by a
    Gaussian of width sigma around FC before squaring, so the mode carries a sizeable share beta of E.
    Excess = data - Gaussian (Isserlis) prediction <E>^2 + |C|^2 + |D|^2 + 2|z0|^2 Re C + 2 Re(z0*^2 D),
    i.e. what a thermal mode cannot produce.  Fit B e^{-t/tau_E} + c from TE0 on, Gamma_E = 1/4 pi tau_E.
    Two bands (3 and 8 kHz): a genuine energy correlation gives the same B/beta^2 in both.
"""
import os, json, sqlite3, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import acf_core as A

DB = "CD12_B5_F4v23_23_10_25_repaired.db"
STEPS = [(1, range(55, 60)), (2, range(71, 76)), (3, range(87, 92)), (4, range(100, 105)),
         (5, range(116, 121)), (6, range(135, 140)), (7, range(151, 156))]
NL, SEG, CACHE = 1500, 1 << 15, "acf_v23.npz"
FC, BANDS = -900.0, (("F", 3000.0, 0.15e-3), ("H", 8000.0, 0.06e-3))   # prefix, sigma (Hz), |g1| fit start
LQ, TE0 = 4, 0.6e-3
K1 = ("GE", "PE", "ME2", "GX", "PX", "MX2", "GY", "PY", "MY2", "C")
KEYS = K1 + ("P",) + tuple(b + k for b, _, _ in BANDS for k in K1)


def xc(a, b, nlag):
    n = 1 << (2 * len(a) - 1).bit_length()
    return np.fft.ifft(np.conj(np.fft.fft(a, n)) * np.fft.fft(b, n))[:nlag] / (len(a) - np.arange(nlag))


def stats(z):
    x, y = z.real, z.imag
    z0 = z.mean()
    dz = z - z0
    E, X, Y = x * x + y * y, x * x, y * y
    C, D = xc(dz, dz, NL), xc(np.conj(dz), dz, NL)
    Cxx, Cyy = xc(dz.real, dz.real, NL).real, xc(dz.imag, dz.imag, NL).real
    return dict(GE=xc(E, E, NL).real, ME2=E.mean() ** 2,
                PE=E.mean() ** 2 + np.abs(C) ** 2 + np.abs(D) ** 2 + 2 * abs(z0) ** 2 * C.real
                   + 2 * (np.conj(z0) ** 2 * D).real,
                GX=xc(X, X, NL).real, MX2=X.mean() ** 2, PX=X.mean() ** 2 + 2 * Cxx ** 2 + 4 * z0.real ** 2 * Cxx,
                GY=xc(Y, Y, NL).real, MY2=Y.mean() ** 2, PY=Y.mean() ** 2 + 2 * Cyy ** 2 + 4 * z0.imag ** 2 * Cyy,
                C=C)


def per_run(run):
    d = A.load(DB, run, maxsamp=1200000)
    S, w = dict.fromkeys(KEYS, 0), 0
    for i, j in d["bursts"]:
        if j - i < max(4 * NL, SEG):
            continue
        z = d["x"][i:j] + 1j * d["y"][i:j]
        v = stats(z)
        v["P"] = A.psd(z - z.mean(), d["dt"], SEG)[1]
        Z, fr = np.fft.fft(z), np.fft.fftfreq(len(z), d["dt"])
        for b, sg, _ in BANDS:
            v.update({b + k: u for k, u in stats(np.fft.ifft(Z * np.exp(-0.5 * ((fr - FC) / sg) ** 2))).items()})
        for k in KEYS:
            S[k] = S[k] + (j - i) * v[k]
        w += j - i
    o = {k: S[k] / w for k in KEYS}
    o.update(dt=d["dt"], T=d["T_mK"])
    return o


C = dict(np.load(CACHE)) if os.path.exists(CACHE) else {}
for s, runs in STEPS:
    for r in runs:
        if "%d_HGE" % r in C:
            continue
        o = per_run(r)
        for k, v in o.items():
            C["%d_%s" % (r, k)] = v
        print("step %d run %d" % (s, r), flush=True)
        np.savez(CACHE, **C)


def find(o, path=""):
    if isinstance(o, dict):
        for k, v in o.items():
            yield from find(v, path + "/" + k)
            if k == "value" and not isinstance(v, (dict, list)):
                yield path, v


c = sqlite3.connect("file:%s\\%s?mode=ro" % (A.DB_DIR, DB), uri=True)
CFG = {}
for s, runs in STEPS:
    j = json.loads(c.execute("select snapshot from runs where run_id=?", (runs[0],)).fetchone()[0])
    CFG[s] = {("ch02" if "ch02" in p else "osc0"): float(v) for p, v in find(j)
              if p.endswith("ch02/parameters/dc_constant_V") or p.endswith("zurich_oscs0/parameters/freq")}
c.close()


def lor(f, a, f0, g, b): return a / (1 + ((f - f0) / g) ** 2) + b
def m_exp(t, a, s, c): return a * np.exp(-t / abs(s)) + c


def fit(t, y, seeds):
    b = None
    for p0 in seeds:
        try:
            p, _ = curve_fit(m_exp, t, y, p0=p0, maxfev=20000)
            r = np.mean((y - m_exp(t, *p)) ** 2)
            b = (r, p) if b is None or r < b[0] else b
        except Exception:
            pass
    return b[1] if b else np.array([np.nan] * 3)


dt = float(C["%d_dt" % STEPS[0][1][0]])
f = np.sort(np.fft.fftfreq(SEG, dt))
lag = np.arange(NL) * dt
mq = (lag >= LQ * dt) & (lag <= 12e-3)
mx = lag >= TE0
out, R = {}, {}
for s, runs in STEPS:
    G = {k: np.mean([C["%d_%s" % (r, k)] for r in runs], 0) for k in KEYS}
    T = float(np.mean([C["%d_T" % r] for r in runs]))
    m = np.abs(f) < 10e3
    fl = np.median(G["P"][m])
    P = G["P"] / fl
    pl, _ = curve_fit(lor, f[m], P[m], p0=(1.0, -900.0, 800.0, 1.0), maxfev=20000,
                      bounds=([0, -3e3, 50, 0], [50, 3e3, 5e3, 5]))
    g1 = G["C"] / G["C"][0].real
    pq = fit(lag[mq], np.abs(g1[mq]), [(0.02, 2e-4, 0.0)])
    o = dict(step=s, ch02_V=CFG[s].get("ch02"), osc0_MHz=CFG[s].get("osc0", np.nan) / 1e6, T_mK=T,
             f0_Hz=pl[1], Gamma_spec_Hz=pl[2], peak_over_floor=pl[0] / pl[3],
             g1_tail=float(abs(pq[0])), tau_q_ms=abs(pq[1]) * 1e3, Gamma_q_Hz=1 / (2 * np.pi * abs(pq[1])),
             E0=float(G["GE"][0] / G["ME2"]), plateau=float(np.mean(G["GE"][mx] / G["ME2"]) - 1))
    band = {}
    for b, sg, t0 in BANDS:
        gb = np.abs(G[b + "C"] / G[b + "C"][0].real)
        mb = (lag >= t0) & (lag <= 3e-3)
        beta = fit(lag[mb], gb[mb], [(0.2, 2e-4, 0.0)])[0]
        ex = (G[b + "GE"] - G[b + "PE"]) / G[b + "ME2"]
        pe = fit(lag[mx], ex[mx], [(0.03, s0, 0.0) for s0 in (5e-4, 1.5e-3, 5e-3)])
        per = []
        for r in runs:
            q = fit(lag[mx], ((C["%d_%sGE" % (r, b)] - C["%d_%sPE" % (r, b)]) / C["%d_%sME2" % (r, b)])[mx],
                    [(0.03, s0, 0.0) for s0 in (5e-4, 1.5e-3, 5e-3)])
            per.append(1 / (4 * np.pi * abs(q[1])))
        band[b] = (ex, pe, beta)
        o.update({b + "_beta": float(beta), b + "_E0": float(G[b + "GE"][0] / G[b + "ME2"]),
                  b + "_B": float(pe[0]), b + "_B_over_beta2": float(pe[0] / beta ** 2),
                  b + "_tau_E_ms": abs(pe[1]) * 1e3, b + "_Gamma_E_Hz": 1 / (4 * np.pi * abs(pe[1])),
                  b + "_Gamma_E_runs": [float(v) for v in per],
                  b + "_xy": [float(np.mean(((G[b + "G" + k] - G[b + "P" + k]) / G[b + "M" + k + "2"])[mx & (lag < 2e-3)]))
                              for k in ("X", "Y", "E")]})
    out[s] = o
    R[s] = (G, P, g1, pl, pq, band)
    print(json.dumps(o, default=float), flush=True)
json.dump(out, open("acf_v23.json", "w"), indent=1, default=float)

# figure 1: spectrum and quadrature ACF per step
fig, axs = plt.subplots(len(STEPS), 2, figsize=(12, 2.5 * len(STEPS)))
for row, (s, runs) in enumerate(STEPS):
    G, P, g1, pl, pq, band = R[s]
    o = out[s]
    a = axs[row, 0]
    m = np.abs(f) < 10e3
    a.plot(f[m] / 1e3, P[m], lw=0.4, color="0.45")
    a.plot(f[m] / 1e3, lor(f[m], *pl), color="C3", lw=1.3,
           label=r"Lorentzian $f_0$=%+.0f Hz, $\Gamma$=%.0f Hz, peak/floor %.2f" % (pl[1], pl[2], pl[0] / pl[3]))
    a.set_ylabel("PSD / floor", fontsize=8); a.legend(fontsize=7, loc="upper right"); a.grid(alpha=0.3)
    a.set_title("step %d  g2=%.3f V  osc0=%.3f MHz  %.0f mK" % (s, o["ch02_V"], o["osc0_MHz"], o["T_mK"]), fontsize=8)
    a = axs[row, 1]
    z = (lag <= 2e-3) & (lag > 0)
    a.plot(lag[z] * 1e3, np.abs(g1[z]), ".", ms=2.5, color="C0", label=r"$|g_1|$")
    a.plot(lag[z & mq] * 1e3, m_exp(lag[z & mq], *pq), "-", color="C3", lw=1.3,
           label=r"exp from lag %d: $\tau$=%.3f ms, $\Gamma=1/2\pi\tau$=%.0f Hz" % (LQ, abs(pq[1]) * 1e3, o["Gamma_q_Hz"]))
    a.set_ylim(-0.005, 0.05); a.set_ylabel(r"$|g_1|$", fontsize=8)
    a.legend(fontsize=7, loc="upper right"); a.grid(alpha=0.3)
    a.set_title(r"quadrature ACF (lag 1 = %.2f, off scale: detection chain)" % abs(g1[1]), fontsize=8)
axs[-1, 0].set_xlabel("frequency from demod (kHz)", fontsize=9); axs[-1, 1].set_xlabel("lag (ms)", fontsize=9)
fig.tight_layout(); fig.savefig("acf_v23_quad.png", dpi=120)

# figure 2: energy per step
fig, axs = plt.subplots(len(STEPS), 3, figsize=(16, 2.5 * len(STEPS)))
for row, (s, runs) in enumerate(STEPS):
    G, P, g1, pl, pq, band = R[s]
    o = out[s]
    a = axs[row, 0]
    a.plot(lag[1:] * 1e3, (G["GE"] / G["ME2"])[1:], ".", ms=1.5, color="C0")
    a.axhline(1, color="0.5", lw=0.8, ls="--"); a.set_ylim(0.99, 1.1); a.grid(alpha=0.3)
    a.set_ylabel(r"/ $\langle E\rangle^2$", fontsize=8)
    a.set_title(r"step %d  broadband $\langle E(t)E(t+\tau)\rangle$, lag 0 = %.2f" % (s, o["E0"]), fontsize=8)
    a = axs[row, 1]
    z = (lag <= 6e-3) & (lag > 0)
    u = 1 / G["FME2"]
    a.plot(lag[z] * 1e3, (G["FGE"] * u)[z], ".", ms=2, color="C0", label=r"data, $E=x^2+y^2$")
    a.plot(lag[z] * 1e3, (G["FPE"] * u)[z], ":", color="k", lw=1.1, label="Gaussian prediction")
    a.axhline(1, color="0.5", lw=0.8, ls="--")
    a.set_ylim(0.99, 1.1); a.set_ylabel(r"/ $\langle E\rangle^2$", fontsize=8); a.legend(fontsize=7, loc="upper right"); a.grid(alpha=0.3)
    a.set_title(r"band-limited ($%.1f\pm3$ kHz), lag 0 = %.2f, %s" % (FC / 1e3, o["F_E0"], r"$\beta$=%.2f" % o["F_beta"]
                if o["peak_over_floor"] > 0.2 else "no line"), fontsize=8)
    a = axs[row, 2]
    z = lag > 0.1e-3
    for (b, sg, _), col in zip(BANDS[::-1], ("C2", "C3")):
        ex, pe, beta = band[b]
        a.plot(lag[z] * 1e3, ex[z] / beta ** 2, "-", color=col, lw=0.7, alpha=0.7)
        a.plot(lag[mx] * 1e3, m_exp(lag[mx], *pe) / beta ** 2, "-", color=col, lw=1.8,
               label=r"$\pm$%.0f kHz: $\tau_E$=%.2f ms, $\Gamma_E$=%.0f Hz" % (sg / 1e3, o[b + "_tau_E_ms"], o[b + "_Gamma_E_Hz"]))
    a.axhline(0, color="0.6", lw=0.8); a.set_ylim(-0.4, 1.6)
    a.set_ylabel(r"excess / $\beta^2$", fontsize=8); a.legend(fontsize=7, loc="upper right"); a.grid(alpha=0.3)
    a.set_title("data $-$ Gaussian prediction, in units of the mode's share", fontsize=8)
for a in axs[-1]:
    a.set_xlabel("lag (ms)", fontsize=9)
fig.tight_layout(); fig.savefig("acf_v23_energy.png", dpi=120)
print("wrote acf_v23_quad.png, acf_v23_energy.png")
