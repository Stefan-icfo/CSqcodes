# Robustness: (1) gamma fixed at its low-T value for all runs; (2) run 681/683 refit with T_e forced to T_MC and other values.
import sys, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, r"c:\Users\sforstner\csqcodes\dataprocessing\Stefan\cb_temperature")
from cb_core import load, fit, model, alpha_fit, kB, A_DITH
OUT = r"c:\Users\sforstner\csqcodes\dataprocessing\Stefan\cb_temperature"
RUNS = [681, 682] + [rid for rid in range(683, 708, 2) if rid != 693]
ALPHA, G_LOW = 0.270, 248e-6          # from cb_temp_v7.py (sym. bias); gamma = mean of 681-688
data = {rid: load(rid) for rid in RUNS}
r = lambda d, al: 0.5 * np.sqrt(2) * d["Vb_rms"] / al

al = ALPHA
for it in range(3):
    res = {rid: fit(d, r(d, al), g_fix=G_LOW) for rid, d in data.items()}
    T = np.array([data[k]["T_MC"] for k in RUNS]); w = np.array([res[k][0][4] for k in RUNS]); ew = np.array([res[k][1][4] for k in RUNS])
    (al, T0), (ea, eT0) = alpha_fit(T, w, np.hypot(ew, 0.02 * w))
print(f"[gamma fixed {G_LOW*1e6:.0f} uV] alpha={al:.4f}+-{ea:.4f}  T0={T0*1e3:.1f}+-{eT0*1e3:.1f} mK")
for k, t, ww in zip(RUNS, T, w): print(f"  {k} T_MC={t*1e3:6.1f}  T_e={al*ww/kB*1e3:6.1f} mK  rms={res[k][4]*1e9:.0f} nS")

fig, ax = plt.subplots(2, 2, figsize=(11, 7), sharex="col", gridspec_kw=dict(height_ratios=[3, 1]))
for j, rid in enumerate([681, 683]):
    d = data[rid]; pf, _, v, G, rms0 = fit(d, r(d, ALPHA)); Tfit = ALPHA * pf[4] / kB
    for Te, c in ((d["T_MC"], "C3"), (0.5 * (d["T_MC"] + Tfit), "C1"), (Tfit, "k")):
        p, _, v, G, rms = fit(d, r(d, ALPHA), w_fix=kB * Te / ALPHA); M = model(p, v, r(d, ALPHA), A_DITH)
        lab = f"T_e={Te*1e3:.0f} mK{' (free fit)' if Te == Tfit else ''}: h$\\Gamma$={ALPHA*p[3]*1e6:.0f} µeV, rms={rms*1e9:.0f} nS"
        ax[0, j].plot((v - p[0]) * 1e3, M * 1e6, "-", lw=1, color=c, label=lab); ax[1, j].plot((v - p[0]) * 1e3, (G - M) * 1e6, "-", lw=0.7, color=c)
    ax[0, j].plot((v - pf[0]) * 1e3, G * 1e6, ".", ms=2, color="0.5", zorder=0)
    ax[0, j].set(title=f"run {rid}, T_MC={d['T_MC']*1e3:.0f} mK, alpha={ALPHA}", ylabel="G (µS)", xlim=(-1.5, 1.5)); ax[0, j].legend(fontsize=7)
    ax[1, j].set(xlabel=r"$V_{ch06}-V_0$ (mV)", ylabel="resid. (µS)")
fig.tight_layout(); fig.savefig(OUT + r"\cb_temp_v7_forcedT.png", dpi=130)
