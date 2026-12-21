"""The theta panel of sideband_1_win (win_summary_1.png, sb_win.py) redrawn with the expected theta without heating: the same estimator
(c from the windowed R) applied to the stochastic Duffing fits' own spectra (theta_model.csv) and with a constant pedestal
(theta_model_pedestal.json). 3.418 mV left out (rule). -> out_v1/theta_expected_1.png
python theta_expected.py noheat: only the variants without a pedestal that grows with drive (v4 with its fitted background left out)
-> out_v1/theta_expected_noheat_1.png
FE_FILTER=emp: theta_model.csv from out_filter/emp/v1, win_1.json from sideband_dk/out_filter/emp, figures to out_filter/emp/v1."""
import os, sys, json, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE, FILT = os.path.dirname(os.path.abspath(__file__)), os.environ.get("FE_FILTER", ""); OUT = os.path.join(HERE, *(["out_filter", FILT, "v1"] if FILT else ["out_v1"]))
W = [r for r in json.load(open(os.path.join(HERE, "..", "sideband_dk", *(["out_filter", FILT] if FILT else []), "win_1.json")))["rows"] if abs(r["V"] - 3.418) > 1e-3]
# filter mode: only v5 is refitted (theta_model.csv without v4/v4m) and theta_model_pedestal.json has no producer in the repo (scratch
# vt_ped.py), so only the curves whose data exist are drawn (no range band for a single variant)
PF = os.path.join(OUT, "theta_model_pedestal.json")
M = pd.read_csv(os.path.join(OUT, "theta_model.csv")); P = json.load(open(PF)) if os.path.exists(PF) or not FILT else {}
V = np.array([r["V"] for r in W]); Vm = M.V_mV.values
NH = "noheat" in sys.argv[1:]
ref = np.vstack([M[c] for c in ("v5_th", "v4m_th") if c in M] + [P[k] for k in ("v5_ped", "v4m_ped") if k in P] + ([] if NH or "v4_th" not in M else [M.v4_th]))
fig, a = plt.subplots(figsize=(8, 4.6))
if len(ref) > 1:
    a.fill_between(Vm, ref.min(0), ref.max(0), color="0.85", lw=0, label="expected without heating, range of %d model variants\n(%s)" % (
        len(ref), "broad pedestal left out or held at its undriven level" if NH else "with / without / constant broad pedestal"))
if NH and "v5_ped" in P:
    a.plot(Vm, P["v5_ped"], "-.", color="0.2", lw=1.2, label="expected without heating: model v5 + pedestal held at its undriven level")
elif not NH and "v4_th" in M:
    a.plot(Vm, M.v4_th, "k--", lw=1.2, label="expected without heating: model v4 with its fitted background")
a.plot(Vm, M.v5_th, "-", color="0.45", lw=1.2, label="expected without heating: model v5, mode only")
a.plot(V, [r["th"] for r in W], "o", color="C3", ms=5, label=r"$\theta$: full sums, $c$ from the windowed $R$")
a.plot(V, [r["thD"] for r in W], "s", color="C0", mfc="none", ms=5, label=r"$\theta_{\rm D}$: full sums, $c$ from the Duffing $R$ at $\delta\omega_{\rm tone}$")
a.plot(V, [r["th_full"] for r in W], "o", color="C3", mfc="none", ms=4, label=r"$\theta$: full sums, $c$ from their own $R$")
a.plot(V, [r["th_fit"] for r in W], "x", color="0.5", ms=5, label=r"$\theta$ of the earlier fits")
a.axhline(1, color="0.6", ls=":", lw=1); a.set_xscale("log"); a.set_xticks([0.5, 1, 2, 5]); a.set_xticklabels(["0.5", "1", "2", "5"]); a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
a.set(xlabel="drive (mV)", ylabel=r"$\theta=(A_++A_-)/(c^2A_{\rm th})$", ylim=(0, 2.0),
      title="#1 (v2 951), fridge 34 mK%s: %ssideband temperature and its no-heating expectation (for the red dots)" % ((", readout filter divided out", "\n") if FILT else ("", "")))
a.title.set_fontsize(10); a.legend(fontsize=7, loc="upper left"); fig.tight_layout()
fig.savefig(os.path.join(OUT, "theta_expected_noheat_1.png" if NH else "theta_expected_1.png"), dpi=130)
