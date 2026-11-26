"""Static deflection under the five gates: sag share s, K of both polarisations against the single-mode rule 1-5s,
modal force of each gate configuration, the effect of g1 (group A) and of a moved clamp.  Figures -> this folder."""
import os, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import brentq
from beam_kerr import Beam, load, GC, GW, c1

HERE = os.path.dirname(os.path.abspath(__file__))
CFG = {"F1 (g2 -3.41)": [0.3, -3.41, 0.3, 0.3, 0.3], "C (g2 -3.725)": [0.3, -3.725, 0.3, 0.3, 0.3], "B (g3 -4.7, g1 1)": [1.0, 0.3, -4.7, 0.3, 0.3],
       "v9 (g4 -3.75, g1 0.8)": [0.8, 0.3, 0.3, -3.75, 0.3], "D (g2 +2.977)": [0.4, 2.977, 0.4, 0.4, 0.4],
       "A (g1 -1.88, g2 -3)": [-1.88, -3.0, 0.6, 0.6, 0.6], "A without g1": [0.6, -3.0, 0.6, 0.6, 0.6]}
F0 = {"F1 (g2 -3.41)": 138.818, "C (g2 -3.725)": 141.82, "B (g3 -4.7, g1 1)": 151.197, "v9 (g4 -3.75, g1 0.8)": 155.2, "D (g2 +2.977)": 136.782,
      "A (g1 -1.88, g2 -3)": 137.98, "A without g1": np.nan}

if __name__ == "__main__":
    b = Beam(1.5e-9); T0 = b.tension(136e6); ph = b.modes(T0)[1][:, 0]; ph /= ph.max()
    print("== modal force of each configuration (sum V^2 x gate width x mode shape, clamped mode), relative to C")
    mf = {k: (load(b, V) @ ph) for k, V in CFG.items()}
    for k, V in CFG.items():
        r = b.kerr(T0, load(b, V))
        print("  %-22s modal force %.2f | f_par %.2f f_perp %.2f MHz  s %.4f  K_par/Kg %.3f  K_perp/Kg %.3f | measured f0 %.1f" % (
            k, mf[k] / mf["C (g2 -3.725)"], r["par"]["f"] / 1e6, r["perp"]["f"] / 1e6, r["s"], r["par"]["K"] / r["par"]["Kg"], r["perp"]["K"] / r["perp"]["Kg"], F0[k]))
    print("== K against the sag share s: full normal form vs 1 - 5s (force scale free)")
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.3))
    PAT = (("centre gate g3", [0, 0, 1, 0, 0], "C0"), ("off-centre gate g2", [0, 1, 0, 0, 0], "C3"), ("g1 + g2 as in group A", [1.88 / 3, 1, 0.2, 0.2, 0.2], "C2"))
    for nm, V, col in PAT:
        R = [b.kerr(T0, load(b, V, scale=a)) for a in np.geomspace(3e-3, 20, 200)]
        S = np.array([r["s"] for r in R]); Kp = np.array([r["par"]["K"] / r["par"]["Kg"] for r in R]); Ko = np.array([r["perp"]["K"] / r["perp"]["Kg"] for r in R])
        m = S < 0.3; Kq = np.where(abs(Kp) < 2.2, Kp, np.nan)
        ax[1].plot(S[m], Kq[m], "-", color=col, label="in plane, %s" % nm); ax[1].plot(S[m], Ko[m], "--", color=col)
        z = max(S[i] for i in range(len(S) - 1) if Kp[i] > 0 >= Kp[i + 1] and S[i] < 0.3)
        print("  %-24s K_par = 0 at s = %.3f (f_par/f_perp %.3f); K_par/Kg at s = 0.05, 0.1: %.2f, %.2f ; K_perp/Kg at s = 0.1, 0.2: %.2f, %.2f" % (
            nm, z, 1 / np.sqrt(1 - z), np.interp(0.05, S, Kp), np.interp(0.1, S, Kp), np.interp(0.1, S, Ko), np.interp(0.2, S, Ko)))
    s = np.linspace(0, 0.3, 50)
    ax[1].plot(s, 1 - 5 * s, "k:", label="single mode, $1-5s$"); ax[1].axhline(0, color="0.6", lw=0.6)
    ax[1].set(xlabel=r"sag share $s = 1-(f_\perp/f_\parallel)^2$", ylabel=r"$K/K_g(f)$", title="(b) Kerr of both polarisations (dashed: out of plane)", ylim=(-0.6, 1.6))
    ax[1].legend(fontsize=7.5)
    for bc, col in (("clamped", "C0"), ("hinged", "C1")):
        R, U = [], []
        for d in np.geomspace(0.6e-9, 4e-9, 30):
            bb = Beam(d, bc=bc, n=250)
            if bb.modes(0)[0][0] / 2 / np.pi > 138e6:
                continue
            T = bb.tension(138e6); K, _ = bb.K0(T)
            R.append(K / (3 * np.pi ** 3 * 1.054571817e-34 * bb.EA / (16 * bb.rho ** 2 * bb.L ** 5 * (2 * np.pi * 138e6) ** 2))); U.append(d * 1e9)
        ax[0].plot(U, R, color=col, label="%s beam" % bc)
    ax[0].axhline(151.35 / np.pi ** 4, color="0.5", ls=":", lw=0.8); ax[0].text(0.7, 1.57, "tension-free clamped beam, 1.55", fontsize=7.5, color="0.3")
    ax[0].set(xlabel="tube diameter d (nm)", ylabel=r"$K_{\rm beam}/K_{\rm sine}$", title="(a) beam mode against sine shape, L = 0.8 um, 138 MHz", ylim=(0.95, 1.65))
    ax[0].legend(fontsize=8)
    for (nm, V, col) in PAT:
        a1 = brentq(lambda a: b.kerr(T0, load(b, V, scale=a))["s"] - 0.1, 1e-3, 20); r = b.kerr(T0, load(b, V, scale=a1))
        ax[2].plot(b.x / b.L, r["ws"] * 1e9, color=col, label="%s" % nm)
    for cc, w in zip(GC, GW):
        ax[2].axvspan(cc - w / 2, cc + w / 2, color="0.85", lw=0)
    ax[2].set(xlabel="x / L", ylabel="static deflection (nm)", title="(c) static deflection at s = 0.1 (d = 1.5 nm, 136 MHz when straight)")
    ax[2].legend(fontsize=7.5)
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "beam_model.png"), dpi=130)
    print("== group A: g1 -1.88 V added to g2 -3 V, force scale set so that the g2-only case has the sag share s")
    for st in (0.02, 0.05, 0.1, 0.2):
        a1 = brentq(lambda a: b.kerr(T0, load(b, CFG["A without g1"], scale=a))["s"] - st, 1e-4, 20)
        r0, r1 = (b.kerr(T0, load(b, CFG[k], scale=a1)) for k in ("A without g1", "A (g1 -1.88, g2 -3)"))
        print("  s %.2f: with g1 s %.3f, f_par %+.2f%%, f_perp %+.2f%%, K_par x%.2f, K_perp x%.2f (K_perp/Kg %.2f -> %.2f)" % (
            st, r1["s"], 100 * (r1["par"]["f"] / r0["par"]["f"] - 1), 100 * (r1["perp"]["f"] / r0["perp"]["f"] - 1), r1["par"]["K"] / r0["par"]["K"],
            r1["perp"]["K"] / r0["perp"]["K"], r0["perp"]["K"] / r0["perp"]["Kg"], r1["perp"]["K"] / r1["perp"]["Kg"]))
    print("== moved clamp: L -> L(1-e), K at fixed f0 (tension re-set) and f0 at fixed strain")
    K0 = b.K0(b.tension(138e6))[0]
    for e in (0.05, 0.1, 0.2, 0.3):
        bb = Beam(1.5e-9, 0.8e-6 * (1 - e)); K1 = bb.K0(bb.tension(138e6))[0]; f1 = bb.modes(b.tension(138e6))[0][0] / 2 / np.pi
        print("  e %.2f: K x%.2f at 138 MHz ; same tension -> f0 %.1f MHz (+%.0f%%) and K x%.2f" % (e, K1 / K0, f1 / 1e6, 100 * (f1 / 138e6 - 1), bb.K0(b.tension(138e6))[0] / K0))
