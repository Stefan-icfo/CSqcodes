"""One thermal calibration per gate group, v38 (memo kerr_calibration_v38: summed thermal areas, mode at max(cryostat, 60 mK)).  Same gates => same drive coupling alpha = n_d[(u-dw)^2+G^2]/V^2
(phonons kHz^2/mV^2); c = u[(u-dw)^2+G^2]/V^2 = K*alpha needs no calibration.  s = alpha_i/alpha_ref from each ladder's own
reference (kerr_v38/own: kerr_fit_v38.py run without cal_groups.json), K on the group's calibration = K_own*s.  REF: A on #1's (user), C on #9's.
Step 1 (no kerr_v38/rowdata yet): writes cal_groups.json from the own-reference pass in own/, read by kerr_fit_v38.py.
Step 2 (after kerr_fit_v38.py): table cal_groups.csv and figure cal_groups.png, own references against one per group."""
import os, re, sys, json, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

W = os.path.dirname(os.path.abspath(__file__)); SQ = os.path.dirname(W)
REF = {"A": "1 v2 951", "C": "9 v8 1708"}
OWN = os.path.join(W, "own")                      # v38: own references from kerr_fit_v38.py without cal_groups.json
S0 = pd.read_csv(os.path.join(OWN, "kerr_summary.csv")).set_index("label")


def rows(d, lab):
    p = os.path.join(d, "rowdata", "rows_%s.csv" % lab.replace(" ", "_"))
    G, dw = [float(v) for v in re.findall(r"=([-0-9.e+]+)", open(p).readline())[:2]]
    r = pd.read_csv(p, skiprows=1); r = r[r.in_K_mean == 1]; R = (r.u_kHz - dw) ** 2 + G ** 2; V = r.drive_uV / 1e3
    return r.assign(c=r.u_kHz * R / V ** 2, alpha=r.n_d * R / V ** 2)


t = pd.DataFrame({l: dict(group=S0.group[l], c=rows(OWN, l).c.median(), c_cv=rows(OWN, l).c.std() / rows(OWN, l).c.mean(),
                          alpha=rows(OWN, l).alpha.median()) for l in S0.index}).T
t["s"] = [t.alpha[l] / t.alpha[REF[g]] if g in REF else 1.0 for l, g in zip(t.index, t.group)]
if not os.path.exists(os.path.join(W, "rowdata")):
    json.dump({l: float(v) for l, v in t.s.items()}, open(os.path.join(W, "cal_groups.json"), "w"), indent=1)
    print(t.to_string()); sys.exit("wrote cal_groups.json; now run kerr_fit_v38.py, then this script again")

S = pd.read_csv(os.path.join(W, "kerr_summary.csv")).set_index("label")
t["T_mK"], t["f0_MHz"] = S.T_mid_mK, S.f0_MHz
t["K_common"], t["K_common_unc"], t["K_th_common"] = S.K_hz, S.K_unc_hz, S.K_th_hz
t["K_own"], t["K_own_unc"], t["K_th_own"] = S.K_hz / t.s, S.K_unc_hz / t.s, S.K_th_hz / t.s
hf = 6.62607015e-34 * S.f0_MHz * 1e6 / 1.380649e-23
t["nref"] = (1 / np.expm1(hf / (S.T_mid_mK * 1e-3)) + 0.5) / t.s          # phonons the ladder's own reference then holds
t["T_ref_mK"] = [1e3 * h / np.log(1 + 1 / (n - 0.5)) if n > 0.5 else np.nan for h, n in zip(hf, t.nref)]
pd.set_option("display.width", 250)
t = t.astype({k: float for k in t.columns if k != "group"})
print(t.round(3).to_string())
for g in "AC":
    k = t.K_common[t.group == g]
    print("group %s on #%s's calibration: K+ %.0f-%.0f Hz, mean %.0f, spread +-%.0f%% (max/min %.2f)" % (
        g, REF[g].split()[0], k.min(), k.max(), k.mean(), 100 * k.std() / k.mean(), k.max() / k.min()))
t.to_csv(os.path.join(W, "cal_groups.csv"))

COL = dict(A="#2a78d6", B="#1baf7a", C="#eb6834", D="#8a5cc2"); MK = "os^Dv"
fig, ax = plt.subplots(1, 3, figsize=(16, 4.9), gridspec_kw=dict(width_ratios=[1, 1, 0.75]))
nf = matplotlib.ticker.NullFormatter()
for lab in t.index:
    g = t.group[lab]; j = [l for l in t.index if t.group[l] == g].index(lab)
    r = rows(W, lab); kw = dict(color=COL[g], marker=MK[j % 5], ls="none", ms=7, mec="white", mew=0.7)
    for a, k in ((ax[0], 1 / t.s[lab]), (ax[1], 1.0)):
        a.loglog(r.drive_uV / 1e3, r.K_row_Hz * k, label="#%s (%s)" % (lab.split()[0], g), **kw)
        a.plot([r.drive_uV.min() / 1e3, r.drive_uV.max() / 1e3], [S.K_hz[lab] * k] * 2, color=COL[g], lw=1.8)
    ax[2].semilogy(dict(A=0, B=1, C=2, D=3)[g] + 0.12 * (j - 2 if g == "A" else j - 0.5 if g == "C" else 0), t.c[lab], **kw)
for a, tt in ((ax[0], "(a) each ladder on its own thermal reference"),
              (ax[1], "(b) one calibration per gate group (A: #1's, C: #9's)")):
    a.set(xlabel="drive at instrument (mV)", ylabel=r"$K^+$ per row (Hz per phonon)", ylim=(4, 5000), title=tt)
    a.set_xticks([1, 3, 10, 30]); a.set_xticklabels(["1", "3", "10", "30"]); a.xaxis.set_minor_formatter(nf)
    a.set_yticks([5, 10, 30, 100, 300, 1000, 3000]); a.set_yticklabels(["5", "10", "30", "100", "300", "1000", "3000"]); a.yaxis.set_minor_formatter(nf)
    a.grid(True, which="major", color="0.9", lw=0.6)
ax[0].legend(fontsize=7.5, ncol=2, loc="lower right")
ax[2].set(xticks=range(4), xticklabels=["A\n138.0 MHz", "B\n151.2 MHz", "C\n141.8 MHz", "D\n136.8 MHz"], xlim=(-0.6, 3.6),
          ylabel=r"$c=u[(u-\delta\omega)^2+\Gamma^2]/V^2$ (kHz$^3$/mV$^2$)", title="(c) Duffing invariant $c=K\\alpha$, no calibration")
ax[2].grid(True, axis="y", color="0.9", lw=0.6)
fig.suptitle("v38: summed thermal areas, mode at max(cryostat, 60 mK) (A 60 mK, B-D cryostat 133-157 mK), group A without 3.42 mV; rows that enter $K^+$", fontsize=11)
fig.tight_layout(); fig.savefig(os.path.join(W, "cal_groups.png"), dpi=130)
print("wrote", os.path.join(W, "cal_groups.png"))
