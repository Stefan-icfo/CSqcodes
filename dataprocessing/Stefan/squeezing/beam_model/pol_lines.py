"""The two lines of the mode read as the two polarisations of a bowed tube: splitting s = 1-(f_low/f_up)^2 measured at equal
gate settings (find_mech ladders, rowdata/f0_vs_gate.csv) against the beam model's K of the in-plane and out-of-plane mode."""
import os, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from beam_kerr import Beam, load

HERE = os.path.dirname(os.path.abspath(__file__)); SQ = os.path.dirname(HERE)


def pairs():
    d = pd.read_csv(os.path.join(SQ, "rowdata", "f0_vs_gate.csv"))
    k = ["db", "start"]
    g = d.groupby(k).agg(day=("day", "first"), g1=("ch01", "first"), g2=("ch02", "first"), g3=("ch03", "first"), g4=("ch04", "first"),
                         g5=("ch05", "first"), f0=("f0", "first"), fth=("f_th", "first")).reset_index()
    K = d[(d.cal == True) & (d.amp >= 2)].groupby(k).K.median().rename("K").reset_index()
    g = g.merge(K, how="left", on=k); g["f"] = g.f0.fillna(g.fth) / 1e6; g = g[g.f.between(134, 158)]
    g["line"] = np.where(g.f > 147, "U", "L"); g["db"] = g.db.str.replace("CD12_B5_F4", "").str[:3]
    key = [g.db, g.g1.round(2), g.g2.round(1), g.g3.round(1), g.g4.round(1), g.g5.round(1)]
    out = []
    for kk, q in g.groupby(key):
        if set(q.line) == {"U", "L"}:
            L, U = q[q.line == "L"], q[q.line == "U"]
            out.append(dict(db=kk[0], days="%s..%s" % (q.day.min()[5:], q.day.max()[5:]), g1=kk[1], g2=q.g2.median(), g345=kk[3], fL=L.f.median(), fU=U.f.median(),
                            nL=len(L), nU=len(U), KL=L.K.median(), KU=U.K.median(), KUlo=U.K.min(), KUhi=U.K.max()))
    t = pd.DataFrame(out); t["ratio"] = t.fU / t.fL; t["s"] = 1 - (t.fL / t.fU) ** 2
    return t.sort_values("s")


def model(V, d=1.5e-9, n=300, N=150):
    b = Beam(d, n=n); T0 = b.tension(136e6)
    R = [b.kerr(T0, load(b, V, scale=a)) for a in np.geomspace(3e-3, 12, N)]
    S = np.array([r["s"] for r in R]); Kp = np.array([r["par"]["K"] / r["par"]["Kg"] for r in R]); Ko = np.array([r["perp"]["K"] / r["perp"]["Kg"] for r in R])
    w = b.modes(T0)[0]
    return S, np.where(abs(Kp) < 2.5, Kp, np.nan), Ko, 1 - (2 * w[0] / w[1]) ** 2


if __name__ == "__main__":
    t = pairs(); pd.set_option("display.width", 250)
    print(t.round(3).to_string(index=False))
    fig, ax = plt.subplots(1, 2, figsize=(12.5, 4.6))
    s = np.linspace(0, 0.3, 100)
    for nm, V, col in (("deflection under the centre gate (symmetric)", [0, 0, 1, 0, 0], "C0"), ("deflection under g2 (off centre)", [0, 1, 0, 0, 0], "C3")):
        S, Kp, Ko, sres = model(V); m = S < 0.3
        ax[0].plot(S[m], Kp[m], "-", color=col, label=r"in plane ($\parallel$), %s" % nm); ax[0].plot(S[m], Ko[m], "--", color=col)
        r = Kp / Ko; ax[1].plot(S[m], r[m], "-", color=col, label=nm)
        print("%-45s 2 f_par = f_2 at s = %.3f (f_par/f_perp %.3f)" % (nm, sres, 1 / np.sqrt(1 - sres)))
    ax[0].plot(s, 1 - 5 * s, "k:", label=r"single mode: $K_\parallel/K_g=1-5s$")
    ax[1].plot(s, (1 - 5 * s) / (1 - 5 * s / 9), "k:", label=r"single mode")
    for a in ax:
        a.axhline(0, color="0.6", lw=0.6); a.axvspan(0.207, 0.228, color="0.85", lw=0)
        for x in t.s:
            a.plot([x, x], [-0.6, -0.52], color="C2", lw=2)
    ax[0].text(0.232, -0.36, "upper line\nchanges sign", fontsize=7.5, ha="left", color="0.3")
    ax[0].text(0.137, -0.46, "measured splittings", fontsize=7.5, color="C2")
    ax[0].set(xlabel=r"polarisation splitting $s = 1-(f_\perp/f_\parallel)^2$", ylabel=r"$K/K_g$", ylim=(-0.6, 1.6),
              title="(a) beam model: Kerr of both polarisations (dashed: out of plane)")
    ax[0].legend(fontsize=7.5, loc="upper right")
    q = t[(t.db == "v11") & t.KU.notna() & t.days.str.startswith("09")]; KL = 63.0   # lower line at g2 = 3.00 V, same days: 32-91 Hz, median 63
    ax[1].errorbar(q.s, q.KU / KL, yerr=[(q.KU - q.KUlo) / KL, (q.KUhi - q.KU) / KL], fmt="o", color="k", capsize=3,
                   label="v11, 27-28 Sep, 156-162 mK, g2 = 2.68 and 2.90 V: upper / lower line (63 Hz)")
    print(q[["g2", "s", "KU", "KUlo", "KUhi"]].round(3).to_string(index=False))
    for y, lab in ((14.2 / 76.3, "#7 / #8,#9 (satellites)"), (7.59 / 19.4, "B / C (foldover)"), (1.9 / 19.4, "v9 / C (foldover)")):
        ax[1].plot([0.005, 0.03], [y, y], color="C1", lw=2); ax[1].text(0.034, y, lab, fontsize=7.5, va="center", color="C1")
    ax[1].set(xlabel=r"polarisation splitting $s$", ylabel=r"$K_{\rm upper}/K_{\rm lower}$", ylim=(-0.6, 1.2),
              title="(b) ratio of the two lines' K (orange: different gates, s not measured)")
    ax[1].legend(fontsize=7.5, loc="upper right")
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "pol_lines.png"), dpi=130)
    t.to_csv(os.path.join(HERE, "pol_lines.csv"), index=False)
