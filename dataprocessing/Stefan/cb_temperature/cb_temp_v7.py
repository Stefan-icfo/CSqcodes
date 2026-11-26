# Coulomb peak vs fridge T (v7, 2025-08-27): per-run Lorentz (x) thermal fits, alpha from w(T_MC), T_e = alpha e w / kB.
# Three smearing cases: none / ac bias symmetric (radius Vb/2) / asymmetric (radius Vb), gate dither 50 uV in both.
import sys, json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, r"c:\Users\sforstner\csqcodes\dataprocessing\Stefan\cb_temperature")
from cb_core import load, fit, model, alpha_fit, kB, A_DITH
RUN_IDS = [rid for rid in range(683, 708, 2) if rid != 693]
EXTRA = [681, 682] + [rid for rid in range(684, 709, 2)] + [693]   # 80 mK + repeats
OUT = r"c:\Users\sforstner\csqcodes\dataprocessing\Stefan\cb_temperature"

data = {rid: load(rid) for rid in RUN_IDS + EXTRA}
results = {}
for case, sb in (("no bias/dither", 0), ("sym. bias", 0.5), ("asym. bias", 1.0)):
    alpha = 0.25
    for it in range(3):
        rows = []
        for rid, d in data.items():
            a = 0 if sb == 0 else A_DITH; r = sb * np.sqrt(2) * d["Vb_rms"] / alpha
            p, e, v, G, rms = fit(d, r, a)
            rows.append(dict(rid=rid, T_MC=d["T_MC"], T_nom=d["T_nom"], V0=p[0], A=p[1], off=p[2], g=p[3], w=p[4], eg=e[3], ew=e[4], r=r, a=a,
                             rms=rms, Gmax=d["G"].max(), main=rid in RUN_IDS + [681, 682]))
        T, w, ew = (np.array([x[k] for x in rows if x["main"]]) for k in ("T_MC", "w", "ew"))
        (alpha, T0), (ea, eT0) = alpha_fit(T, w, np.hypot(ew, 0.02 * w))
        if sb == 0: break
    hi = T >= 0.6; a_lin = kB * np.sum(T[hi] ** 2) / np.sum(T[hi] * w[hi])       # line through origin, T_MC >= 0.6 K
    for x in rows: x.update(Te=alpha * x["w"] / kB, eTe=alpha * x["ew"] / kB, hG=alpha * x["g"])
    results[case] = dict(rows=rows, alpha=alpha, ealpha=ea, T0=T0, eT0=eT0, alpha_lin=a_lin)
    print(f"[{case}] alpha={alpha:.4f}+-{ea:.4f} (line T>=0.6K through 0: {a_lin:.4f}), T0={T0*1e3:.1f}+-{eT0*1e3:.1f} mK")
    for x in sorted(rows, key=lambda x: x["T_MC"]):
        print(f"  {x['rid']} T_MC={x['T_MC']*1e3:6.1f} mK  w={x['w']*1e6:6.1f}+-{x['ew']*1e6:4.1f} uV  gamma={x['g']*1e6:6.1f} uV  "
              f"T_e={x['Te']*1e3:6.1f}+-{x['eTe']*1e3:4.1f} mK  hGamma(HWHM)={x['hG']*1e6:5.1f} ueV  A={x['A']*1e9:6.2f} nS*V  rms={x['rms']*1e9:.0f} nS")
json.dump(results, open(OUT + r"\cb_temp_v7_results.json", "w"), indent=1, default=float)

# ---------- figures ----------
R = results["sym. bias"]; al = R["alpha"]
fig, ax = plt.subplots(2, 1, figsize=(7, 7), sharex=True, gridspec_kw=dict(height_ratios=[3, 1]))
for i, rid in enumerate([681, 683, 687, 691, 699, 707]):
    x = next(x for x in R["rows"] if x["rid"] == rid); p = [x[k] for k in ("V0", "A", "off", "g", "w")]
    _, _, v, G, _ = fit(data[rid], x["r"], x["a"]); c = plt.cm.plasma(i / 6); M = model(p, v, x["r"], x["a"])
    ax[0].plot((v - p[0]) * 1e3, G * 1e6, ".", ms=2, color=c, label=f"run {rid}, T_MC={x['T_MC']*1e3:.0f} mK, T_e={x['Te']*1e3:.0f} mK")
    ax[0].plot((v - p[0]) * 1e3, M * 1e6, "-", lw=1, color="k")
    ax[1].plot((v - p[0]) * 1e3, (G - M) * 1e6, "-", lw=0.6, color=c)
ax[0].set_ylabel("G (µS)"); ax[0].legend(fontsize=7); ax[1].set_ylabel("resid. (µS)"); ax[1].set_xlabel(r"$V_{ch06}-V_0$ (mV)")
ax[0].set_title(f"v7 CB peak, Lorentz $\\otimes$ thermal fits (alpha={al:.3f}), 80 mK - 1.45 K", fontsize=10)
fig.tight_layout(); fig.savefig(OUT + r"\cb_temp_v7_fits.png", dpi=130)

fig, ax = plt.subplots(2, 2, figsize=(10, 8))
Tl = np.linspace(0, 1.55, 200)
for case, mk in (("no bias/dither", "s"), ("sym. bias", "o"), ("asym. bias", "^")):
    Rc = results[case]; rows = Rc["rows"]
    T, Te, eT = (np.array([x[k] for x in rows]) for k in ("T_MC", "Te", "eTe")); main = np.array([x["main"] for x in rows])
    l = ax[0, 0].errorbar(T[main] * 1e3, Te[main] * 1e3, eT[main] * 1e3, fmt=mk, ms=4, capsize=2,
                          label=f"{case}: alpha={Rc['alpha']:.3f}, T0={Rc['T0']*1e3:.0f}$\\pm${Rc['eT0']*1e3:.0f} mK")[0]
    ax[0, 0].plot(T[~main] * 1e3, Te[~main] * 1e3, mk, ms=3, mfc="none", color=l.get_color())
    ax[0, 0].plot(Tl * 1e3, np.sqrt(Tl ** 2 + Rc["T0"] ** 2) * 1e3, "--", lw=0.8, color=l.get_color())
ax[0, 0].plot(Tl * 1e3, Tl * 1e3, "k-", lw=0.8, label=r"$T_e=T_{MC}$")
ax[0, 0].set(xlabel=r"$T_{MC}$ (mK)", ylabel=r"$T_e$ (mK)", title="electron temperature (open: repeat runs)"); ax[0, 0].legend(fontsize=7)
rows = R["rows"]; T = np.array([x["T_MC"] for x in rows])
ax[0, 1].errorbar(T * 1e3, [x["w"] * 1e6 for x in rows], [x["ew"] * 1e6 for x in rows], fmt="o", ms=3, capsize=2)
ax[0, 1].plot(Tl * 1e3, kB / al * np.sqrt(Tl ** 2 + R["T0"] ** 2) * 1e6, "--", lw=0.8)
ax[0, 1].set(xlabel=r"$T_{MC}$ (mK)", ylabel=r"thermal width $w=k_BT_e/e\alpha$ (µV)", title=f"sym. bias case, alpha={al:.3f}$\\pm${R['ealpha']:.3f}")
ax[1, 0].errorbar(T * 1e3, [x["hG"] * 1e6 for x in rows], [al * x["eg"] * 1e6 for x in rows], fmt="o", ms=3, capsize=2, color="C2")
ax[1, 0].set(xlabel=r"$T_{MC}$ (mK)", ylabel=r"$h\Gamma=\alpha e\gamma$ (µeV, HWHM, eq. 2.6)", title="tunnel broadening")
ax[1, 1].plot(T * 1e3, [x["A"] * 1e9 for x in rows], "o", ms=3, color="C3", label="area A (nS V)")
ax2 = ax[1, 1].twinx(); ax2.plot(T * 1e3, [x["Gmax"] * 1e6 for x in rows], "s", ms=3, color="C4"); ax2.set_ylabel(r"$G_{max}$ (µS)", color="C4")
ax[1, 1].set(xlabel=r"$T_{MC}$ (mK)", ylabel="peak area (nS V)", title="area and height vs T"); ax[1, 1].legend(fontsize=7)
fig.suptitle("CD12_B5_F4 v7 runs 681-708, sensor CB peak at ch06=0.9788 V, fridge T from metadata tempMC", fontsize=10)
fig.tight_layout(); fig.savefig(OUT + r"\cb_temp_v7_Te.png", dpi=130)
