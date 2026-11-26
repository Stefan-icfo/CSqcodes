# -*- coding: utf-8 -*-
"""Energy ACF per quadrature: dx^2, dy^2, dx^2+dy^2 and the cross <dx^2 dy^2>, against their Gaussian
predictions from the field ACFs (g_xx = 1 + 2 C_xx^2/C_xx(0)^2, g_xy = 1 + 2 C_xy^2/(C_xx(0) C_yy(0)),
g_E = 1 + |C_z|^2/C_z(0)^2).  A mode-demod detuning puts antiphase 2*Delta oscillations into x^2 and
y^2 that cancel in the sum and decay with C; a variance modulation shows in all of them, in phase."""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import acf_core as A

DB, RUNS, NL = "CD12_B5_F4v7.db", range(45, 55), 1500
S = {k: 0 for k in ("xx", "yy", "EE", "xy", "Cxx", "Cyy", "Cxy", "Cz")}
w, bal = 0, []
for r in RUNS:
    d = A.load(DB, r, maxsamp=1200000)
    for i, j in d["bursts"]:
        if j - i < 4 * NL:
            continue
        x, y = d["x"][i:j] - d["x"][i:j].mean(), d["y"][i:j] - d["y"][i:j].mean()
        vx, vy = np.mean(x * x), np.mean(y * y)
        bal.append((vy / vx, np.mean(x * y) / np.sqrt(vx * vy)))
        n = j - i
        X, Y, E = x * x, y * y, x * x + y * y
        S["xx"] = S["xx"] + n * A._acf(X, NL).real / vx ** 2
        S["yy"] = S["yy"] + n * A._acf(Y, NL).real / vy ** 2
        S["EE"] = S["EE"] + n * A._acf(E, NL).real / E.mean() ** 2
        S["xy"] = S["xy"] + n * (A._acf(X + Y, NL).real - A._acf(X, NL).real - A._acf(Y, NL).real) / (2 * vx * vy)
        S["Cxx"] = S["Cxx"] + n * A._acf(x, NL).real / vx
        S["Cyy"] = S["Cyy"] + n * A._acf(y, NL).real / vy
        S["Cxy"] = S["Cxy"] + n * (A._acf(x + y, NL).real - A._acf(x, NL).real - A._acf(y, NL).real) / (2 * np.sqrt(vx * vy))
        S["Cz"] = S["Cz"] + n * A._acf(x + 1j * y, NL) / (vx + vy)
        w += n
    print("run", r, flush=True)
S = {k: v / w for k, v in S.items()}
bal = np.array(bal)
lag = np.arange(NL) * d["dt"]
pred = dict(xx=1 + 2 * S["Cxx"] ** 2, yy=1 + 2 * S["Cyy"] ** 2, EE=1 + np.abs(S["Cz"]) ** 2,
            xy=1 + 2 * S["Cxy"] ** 2)
print("var_y/var_x = %.4f +- %.4f,  corr(x,y) = %.4f +- %.4f" % (bal[:, 0].mean(), bal[:, 0].std(),
                                                                bal[:, 1].mean(), bal[:, 1].std()))
for k in ("xx", "yy", "xy", "EE"):
    r = (S[k] - pred[k])[lag > 1.5e-3]
    print("%s: g(0)=%.3f  residual beyond 1.5 ms: max %.4f min %.4f" % (k, S[k][0], r.max(), r.min()))
lab = dict(xx=r"$\delta x^2$", yy=r"$\delta y^2$", xy=r"cross $\delta x^2$-$\delta y^2$",
           EE=r"$E=\delta x^2+\delta y^2$")
fig, axs = plt.subplots(1, 2, figsize=(14, 4.8))
z = lag <= 3e-3
for k, c in (("xx", "C0"), ("yy", "C1"), ("xy", "C2"), ("EE", "k")):
    axs[0].plot(lag[z] * 1e3, S[k][z], "-", color=c, lw=1.2, label=lab[k])
    axs[1].plot(lag[z][1:] * 1e3, (S[k] - pred[k])[z][1:], "-", color=c, lw=1.2, label=lab[k])
axs[0].set_title("v7 45-54: normalised ACF of the squared quadratures", fontsize=10)
axs[0].set_ylabel(r"$\langle q^2(t)q^2(t+\tau)\rangle/\langle q^2\rangle^2$")
axs[1].set_title("minus its Gaussian prediction from the field ACFs", fontsize=10)
axs[1].set_ylabel("residual")
for a in axs:
    a.set_xlabel("lag (ms)"); a.legend(fontsize=8); a.grid(alpha=0.3)
fig.tight_layout(); fig.savefig("acf_energy_xy.png", dpi=130)
print("wrote acf_energy_xy.png")
