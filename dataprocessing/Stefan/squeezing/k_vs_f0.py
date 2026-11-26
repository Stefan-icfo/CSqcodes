"""K against f0 across gate configurations: static-deflection model K = Kg0 q(10q-7)/3, q = (f00/f0)^2, against a
clamp shift at fixed strain (K ~ f0^3) and a pure tension change (K ~ f0^-2).  Fitted on the v8/v9 cooldown (10-17 Sep),
where only the gate carrying the large voltage changes; other cooldowns shown, not fitted."""
import os, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import least_squares
import nonlin_origin as N

HERE = os.path.dirname(os.path.abspath(__file__))
# (label, f0 MHz, K Hz, method, session, gates)
P = [("v8 67", 138.818, 57.1, "fold", "Sep", "g2 -3.41 (highest drive only)"),
     ("C v8 1297", 141.801, 19.4, "fold", "Sep", "g2 -3.725"), ("B v8 460", 151.152, 19.9, "fold", "Sep", "g3 -4.7, g1 1"),
     ("B v8 1160", 151.197, 7.59, "fold", "Sep", "g3 -4.7, g1 1"), ("v9 83", 155.196, 1.85, "fold", "Sep", "g4 -3.75, g1 0.8"),
     ("v9 376", 155.199, 1.57, "fold", "Sep", "g4 -3.75, g1 0.8"), ("v9 758", 155.213, 2.35, "fold", "Sep", "g4 -3.75, g1 0.8"),
     ("#8", 141.801, 73.4, "sat", "Sep", "g2 -3.725"), ("#9", 141.837, 79.1, "sat", "Sep", "g2 -3.725"),
     ("#7", 151.197, 14.2, "sat", "Sep", "g3 -4.7, g1 1"), ("g2 -3.735 Route B", 142.146, 21.1, "drv", "Sep", "g2 -3.735"),
     ("#10", 136.782, 98, "sat", "Oct", "g2 +2.977"),
     ("#3", 137.985, 188, "sat", "Aug", "g1 -1.88, g2 -3"), ("#4", 137.981, 1321, "sat", "Aug", "g1 -1.88, g2 -3"),
     ("#5", 137.981, 1875, "sat", "Aug", "g1 -1.88, g2 -3"), ("#1", 137.976, 1897, "sat", "Aug", "g1 -1.88, g2 -3"),
     ("#6", 137.982, 1063, "sat", "Aug", "g1 -1.88, g2 -3")] + \
    [("v39 g2 %s" % g, f, k, "th", "Nov", "g2 %s" % g) for g, f, k in
     (("-0.427", 153.267, 20.5), ("-0.644", 152.995, 22.5), ("-1.615", 151.297, 7.2), ("-2.055", 151.046, 8.0), ("-2.49", 152.062, 10.8))]

sag = lambda f, f00, A: A * (f00 / f) ** 2 * (10 * (f00 / f) ** 2 - 7) / 3
FADE = {"B v8 460"}                         # foldover without a proper drop-off: shown shaded, not fitted
sep = [p for p in P if p[4] == "Sep" and p[3] in ("fold", "sat") and p[0] not in FADE]
f = np.array([p[1] for p in sep]); K = np.array([p[2] for p in sep]); isat = np.array([p[3] == "sat" for p in sep])


def res(x, model):
    A = np.where(isat, x[1], x[2])
    m = sag(f, x[0], A) if model == "sag" else A * (f / 140) ** x[0]
    return np.log(np.clip(m, 1e-6, None)) - np.log(K)


out = {}
fz = f.max() * np.sqrt(.7)                  # f00 below this puts the predicted zero under a measured (positive) point
for model, x0, lo, hi in (("sag", [fz + 1, 200, 50], [fz + 1e-3, 1, 1], [f.min(), 1e5, 1e5]),
                          ("pow", [-10, 50, 20], [-80, 1e-3, 1e-3], [20, 1e6, 1e6])):
    r = least_squares(res, x0, args=(model,), bounds=(lo, hi))
    J = r.jac; cov = np.linalg.pinv(J.T @ J) * np.sum(r.fun ** 2) / max(len(f) - 3, 1)
    out[model] = (r.x, np.sqrt(np.diag(cov)), np.sqrt(np.mean(r.fun ** 2)))
    print("%s fit (Sep, %d pts): %s  +-%s  rms log-resid %.2f (factor %.2f)" % (model, len(f), np.round(r.x, 2), np.round(np.sqrt(np.diag(cov)), 2),
                                                                             out[model][2], np.exp(out[model][2])))
for p in (3.0, -2.0):                                          # fixed exponents: clamp shift and pure tension change
    r = least_squares(lambda a: np.log(np.where(isat, a[0], a[1]) * (f / 140) ** p) - np.log(K), [50, 20], bounds=([1e-3] * 2, [1e6] * 2))
    print("power %+.0f fixed: rms log-resid %.2f (factor %.2f)" % (p, np.sqrt(np.mean(r.fun ** 2)), np.exp(np.sqrt(np.mean(r.fun ** 2)))))
f00, As, Af = out["sag"][0]
print("sag: f00 %.1f MHz, zero at %.1f MHz; Kg0 satellites %.0f Hz, foldover %.0f Hz (ratio %.1f); geometric at f00: %.0f-%.0f Hz" % (
    f00, f00 / np.sqrt(.7), As, Af, As / Af, N.dev(2e-9, f00 * 1e6)["K"], N.clamped(N.dev(1e-9, f00 * 1e6))[0]))
for p in P:
    print("  %-18s %-5s %-3s f0 %7.3f  K %7.2f  sag-pred %7.2f  %s" % (p[0], p[3], p[4], p[1], p[2],
                                                                      sag(p[1], f00, As if p[3] in ("sat", "drv") else Af), p[5]))

fig, ax = plt.subplots(figsize=(9.5, 6.2))
mk = dict(sat="o", fold="s", drv="s", th="v"); col = dict(Sep="C3", Aug="C0", Oct="C2", Nov="0.5")
# labels of the data plots (memo figures after this one); offsets in points where clusters crowd
ID = dict(zip(["v8 67", "C v8 1297", "B v8 460", "B v8 1160", "v9 83", "v9 376", "v9 758", "g2 -3.735 Route B"] +
              ["v39 g2 %s" % g for g in ("-0.427", "-0.644", "-1.615", "-2.055", "-2.49")],
              ["F1", "F2", "F3", "F4", "F5", "F6", "F7", "R", "T1", "T2", "T3", "T4", "T5"]))
L, OFF = (-18, -3), {"#4": "L", "#8": (-18, -9), "#9": (-18, 3), "F2": "L", "F3": "L", "F4": (-4, 7), "T2": "L", "T4": "L", "F5": "L", "F6": (6, -7), "F7": (6, 1)}
for p in P:
    ax.semilogy(p[1], p[2], mk[p[3]], color=col[p[4]], ms=8, mfc=col[p[4]] if p[3] != "th" else "none",
                alpha=0.4 if p[0] in FADE else 1)
    t = ID.get(p[0], p[0]); o = OFF.get(t, (6, -3))
    ax.annotate(t, (p[1], p[2]), textcoords="offset points", xytext=L if o == "L" else o, fontsize=7.5)
fg = np.linspace(135, f00 / np.sqrt(.7) - 0.05, 400)
for A, ls, lab in ((As, "-", "satellites"), (Af, "--", "foldover")):
    ax.semilogy(fg, sag(fg, f00, A), ls, color="C3", lw=1.3, label="deflection model, %s: $f_{00}$ = %.1f MHz" % (lab, f00))
    ax.semilogy(fg, A * ((f00 / 140) ** 2 * (10 * (f00 / 140) ** 2 - 7) / 3) * (fg / 140) ** 3, ":", color="k", lw=1,
                label="clamp shift, $K\\propto f_0^3$" if lab == "satellites" else None)
ax.axvline(f00 / np.sqrt(.7), color="C3", lw=0.6, ls=":")
for s, c in col.items():
    ax.plot([], [], "o", color=c, label={"Sep": "v8/v9 cooldown, 10-17 Sep (fitted)", "Aug": "group A, Aug", "Oct": "group D, Oct",
                                         "Nov": "v39, Nov (thermal $K_{th}$)"}[s])
for m, l in (("o", "satellites $K^+$"), ("s", "foldover (R: one drive, not fitted)"), ("v", "thermal $K_{th}$")):
    ax.plot([], [], m, color="k", mfc="none", label=l)
ax.set(xlabel="$f_0$ (MHz)", ylabel="K (Hz per phonon)", ylim=(0.8, 5000), xlim=(134, 158),
       title="K against mode frequency across gate configurations (CD12)")
ax.legend(fontsize=7.5, loc="upper right", ncol=2)
fig.tight_layout(); fig.savefig(os.path.join(HERE, "figs", "k_vs_f0.png"), dpi=130)


def satellites_only():
    """same plot with the satellites alone (foldover left out): sag fit on the v8 satellites (#7 against #8/#9), the
    clamp-shift f0^3 line through C, and the Eichler-like soft-clamp band (sin formula / 12.5-29)"""
    S = [p for p in P if p[3] == "sat"]
    sep = [p for p in S if p[4] == "Sep"]
    fB = np.mean([p[1] for p in sep if p[0] == "#7"]); KB = [p[2] for p in sep if p[0] == "#7"][0]
    fC = np.mean([p[1] for p in sep if p[0] in ("#8", "#9")]); KC = np.mean([p[2] for p in sep if p[0] in ("#8", "#9")])
    from scipy.optimize import brentq
    qq = lambda a, b: (a / b) ** 2
    f00 = brentq(lambda x: qq(x, fC) * (10 * qq(x, fC) - 7) / (qq(x, fB) * (10 * qq(x, fB) - 7)) - KC / KB, fB * np.sqrt(.7) + 1e-6, fC * .999)
    A = KC / sag(fC, f00, 1)
    print("satellites only: f00 %.1f MHz, Kg0 %.0f Hz, zero at %.1f MHz" % (f00, A, f00 / np.sqrt(.7)))
    fig, ax = plt.subplots(figsize=(9.5, 6.2))
    col = dict(Sep="C3", Aug="C0", Oct="C2")
    for p in S:
        ax.semilogy(p[1], p[2], "o", color=col[p[4]], ms=9)
        ax.annotate(p[0], (p[1], p[2]), textcoords="offset points", xytext=(7, {"#8": -11, "#9": 3}.get(p[0], -3)), fontsize=8)
    fg = np.linspace(134, f00 / np.sqrt(.7) - 0.05, 400)
    ax.semilogy(fg, sag(fg, f00, A), "-", color="C3", lw=1.5, label="deflection model through #7 and #8/#9: $f_{00}$ = %.1f MHz" % f00)
    fb = np.linspace(134, 158, 100); ks = np.array([N.dev(1.5e-9, x * 1e6)["K"] for x in fb])
    ax.axvline(f00 / np.sqrt(.7), color="C3", lw=0.6, ls=":")
    for s, c in col.items():
        ax.plot([], [], "o", color=c, label={"Sep": "v8 cooldown, 13-15 Sep", "Aug": "group A, Aug", "Oct": "group D, Oct"}[s])
    ax.set(xlabel="$f_0$ (MHz)", ylabel="$K^+$ (Hz per phonon)", ylim=(1, 5000), xlim=(134, 158),
           title="Satellite $K^+$ against mode frequency (foldover left out)")
    ax.legend(fontsize=8, loc="upper right")
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "figs", "k_vs_f0_sat.png"), dpi=130)


if __name__ == "__main__":
    satellites_only()
