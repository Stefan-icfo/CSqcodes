"""K = u/n_d per row for the windowed memos (sideband_N_win), as in the #10 memo: u from w_j at dw_tone, at the best single dw and at each
row's dw_R (both from the windowed R, win_N.json); n_d = (P_tone/A_th)(nbar_ref + 1/2) with tone and A_th from the sums (mf_N.json), 60 mK.
Reads only the json files. Usage: python sb_winK.py 1 -> win_K_1.png"""
import os, sys, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sb_dk_fit as SB
n = ([a for a in sys.argv[1:] if a.isdigit()] or ["1"])[0]; LAB = [l for l in SB.LABELS if l.split()[0] == n][0]
W, M = (json.load(open(os.path.join(SB.HERE, "%s_%s.json" % (p, n)))) for p in ("win", "mf"))
NR = 1 / np.expm1(SB.h * SB.rows_csv(LAB)[0]["f0"] * 1e6 / (SB.kB * M["Tref"])) + 0.5
u_of = lambda w, d: (2 * d + np.sqrt(d * d + 3 * w * w)) / 3
V, w, tA, dR = (np.array([r[k] for r in W["rows"]], float) for k in ("V", "w", "tA", "dR"))
K = {k: u_of(w, d) / (tA * NR) for k, d in (("tone", W["dt"]), ("best", W["db"]), ("row", dR))}
for k, v in K.items():
    f = v[np.isfinite(v)]; print("#%s K at %s: median %.3f kHz, %.3f-%.3f, scatter %.0f %%" % (n, k, np.median(f), f.min(), f.max(), 100 * f.std() / f.mean()))
fig, a = plt.subplots(figsize=(7.5, 3.8))
a.plot(V, K["tone"], "o-", color="C0", lw=1, ms=4, label=r"$\delta\omega_{\rm tone}$=%+.2f kHz" % W["dt"])
a.plot(V, K["best"], "s--", color="k", mfc="none", lw=1, ms=5, label=r"best single $\delta\omega$=%+.2f kHz (windowed $R$)" % W["db"])
a.plot(V, K["row"], "o", color="C3", ms=4, label=r"each row's $\delta\omega_R$ (windowed $R$)")
a.set(xscale="log", xlim=(V.min() / 1.25, V.max() * 1.25), ylim=(0, None), xlabel="drive (mV)", ylabel=r"$K=u/n_d$ (kHz per phonon)",
      title="#%s (%s), fridge %s, $n_d$ from the sums, reference at %.0f mK" % (n, LAB.split(" ", 1)[1], SB.TMK[n], M["Tref"] * 1e3))
a.title.set_fontsize(9); a.legend(fontsize=7); fig.tight_layout(); fig.savefig(os.path.join(SB.HERE, "win_K_%s.png" % n), dpi=130); plt.close(fig)
