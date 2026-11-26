"""Why the thermal Kerr line peaks at f0 + (1..2) beta and not at the zero-amplitude frequency f0: illustration with the
#10 (v11 2948) thermal fit, beta = -1.77 kHz, Gamma = 0.775 kHz, 157 mK."""
import os, pickle, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import kerr_fit as KF

HERE = os.path.dirname(os.path.abspath(__file__))
th = pickle.load(open(os.path.join(HERE, ".cache", "th_10 v11 2948_a1aa65f1e57d_.pkl"), "rb"))
b, G = th["beta"] / 1e3, th["Gamma"] / 1e3
e = np.linspace(0, 8, 2000)
lor = lambda f, c: (G / np.pi) / ((f - c) ** 2 + G ** 2)
line = lambda f, g=G: np.trapz(e * np.exp(-e) * (g / np.pi) / ((f[:, None] - b * e[None, :]) ** 2 + g ** 2), e, axis=1)
fig, ax = plt.subplots(2, 2, figsize=(15, 10)); ax = ax.ravel()

a = ax[0]                                                          # (a) the weights in energy
a.plot(e, np.exp(-e), "--", color="C0", label=r"probability $e^{-E/k_BT}$  (max at $E=0$)")
a.plot(e, e / 4, ":", color="C2", label=r"power of one orbit $\propto x^2\propto E$")
a.fill_between(e, e * np.exp(-e), color="C3", alpha=0.3)
a.plot(e, e * np.exp(-e), "-", color="C3", lw=2, label=r"power in the spectrum $E\,e^{-E/k_BT}$")
a.axvline(1, color="C3", lw=0.8); a.axvline(2, color="C3", lw=0.8, ls="--")
a.annotate("most power\nfrom $E=k_BT$", (1, 0.37), xytext=(2.3, 0.6), arrowprops=dict(arrowstyle="->"), fontsize=9)
a.annotate("most probable energy,\nbut ~zero amplitude:\nno power", (0.03, 0.97), xytext=(0.5, 0.8), arrowprops=dict(arrowstyle="->"), fontsize=9)
a.set(xlim=(0, 6), ylim=(0, 1.05), xlabel=r"energy $E/k_BT$", ylabel="weight", title="(a) which energies feed the spectrum")
a.legend(fontsize=8, loc="upper right")

a = ax[1]                                                          # (b) each energy shell rings at f0 + beta*E/kT
f = np.linspace(6 * b, -3 * b, 1500)
for k, ek in enumerate([0.15, 0.5, 1, 2, 3.5]):
    a.plot(f, 0.5 * ek * np.exp(-ek) * lor(f, b * ek), color=plt.cm.viridis(k / 5), lw=1.3, label=r"$E=%.2g\,k_BT$" % ek)
    a.plot([b * ek] * 2, [0, 0.5 * ek * np.exp(-ek) * lor(b * ek, b * ek)], ":", color=plt.cm.viridis(k / 5), lw=0.8)
a.axvline(0, color="k", lw=1)
a.text(0.05 * abs(b), a.get_ylim()[1] * 0.9, "$f_0$", fontsize=11)
a.set(xlabel=r"$f-f_0$ (kHz)", ylabel="PSD (arb.)", title=r"(b) orbit of energy $E$ rings at $f_0+\beta E/k_BT$, width $\Gamma$")
a.legend(fontsize=8, title=r"$\beta=%.2f$ kHz (softening)" % b, title_fontsize=8)

a = ax[2]                                                          # (c) the sum: f0 is the edge, not the peak
fw = b * e
a.plot(fw, e * np.exp(-e) / abs(b) * 0.5, "-", color="0.5", lw=1.2, label=r"$\Gamma\to0$: $E\,e^{-E/k_BT}$ mapped to $f$")
L = line(f)
a.plot(f, L, "-", color="C3", lw=2, label=r"with $\Gamma=%.3f$ kHz (#10)" % G)
fp = f[np.argmax(L)]
for x0, s, ls in ((0, r"$f_0$", "-"), (b, r"$f_0+\beta$", ":"), (2 * b, r"$f_0+2\beta$ (mean)", "--")):
    a.axvline(x0, color="k", lw=0.9, ls=ls); a.text(x0, L.max() * 1.07, s, ha="center", fontsize=9)
a.plot(fp, L.max(), "v", color="C3", ms=9)
a.annotate("peak: %+.2f kHz\n= $f_0$ %+.2f$\\beta$" % (fp, fp / b), (fp, L.max()), xytext=(fp - 4.5, L.max() * 0.55),
           arrowprops=dict(arrowstyle="->"), fontsize=9)
a.set(xlim=(f[0], f[-1]), ylim=(0, L.max() * 1.18), xlabel=r"$f-f_0$ (kHz)", ylabel="PSD (arb.)", title="(c) the sum: $f_0$ is the edge, not the peak")
a.legend(fontsize=8, loc="upper left")
ins = a.inset_axes([0.76, 0.45, 0.22, 0.3])
r = np.logspace(-1.5, 1.2, 40)
pk = [f[np.argmax(line(f * 1, abs(b) * q))] / b for q in r]
ins.semilogx(r, pk, "-", color="C3"); ins.plot(G / abs(b), fp / b, "v", color="C3"); ins.axvline(G / abs(b), color="k", lw=0.8, ls=":")
ins.set(ylim=(0.9, 2.1), yticks=[1, 1.5, 2]); ins.set_xlabel(r"$\Gamma/|\beta|$", fontsize=8); ins.set_ylabel(r"peak$-f_0$ in $\beta$", fontsize=8)
ins.tick_params(labelsize=7)

a = ax[3]                                                          # (d) the #10 data
d = [q for q in KF.DATASETS if q[0] == "10 v11 2948"][0]
x, spec, drives, x_th, y_th, ts = KF.cached(os.path.basename(d[1])[:-3], d[1], d[2], list(d[3]), d[4])
f0 = th["f0"]; xk = (x_th * 1e6 - f0) / 1e3
p = th["popt_scaled"]; m = np.abs(xk) < 12
a.plot(xk[m], np.convolve(y_th * 1e15, np.ones(9) / 9, "same")[m], ".", color="0.6", ms=2, label="#10 thermal PSD (v11)")
a.plot(xk[m], KF._kerr_scaled((x_th[m] * 1e6 - th["pivot"]) / 1e3, *p), "-", color="C3", lw=1.8, label="thermal Kerr fit")
fF = float([r for r in open(os.path.join(HERE, "kerr_summary.csv")) if r.startswith("10 v11")][0].split(",")[5]) * 1e6
for x0, s, c in ((0, "$f_0$", "k"), ((fF - f0) / 1e3, "drive $f_F$", "C0")):
    a.axvline(x0, color=c, lw=1); a.text(x0, a.get_ylim()[1] * 0.95, " " + s, color=c, fontsize=9)
a.annotate("", ((fF - f0) / 1e3, a.get_ylim()[1] * 0.5), xytext=(0, a.get_ylim()[1] * 0.5), arrowprops=dict(arrowstyle="<->", color="C0"))
a.text((fF - f0) / 2e3, a.get_ylim()[1] * 0.53, r"$\delta\omega=%.1f$ kHz" % ((fF - f0) / 1e3), ha="center", color="C0", fontsize=9)
a.set(xlabel=r"$f-f_0$ (kHz)", ylabel="PSD (fW/Hz)", title="(d) #10 (v11 2948, 157 mK): drive is 4 kHz from $f_0$, ~2 kHz from the peak")
i = np.argmax(KF._kerr_scaled((x_th[m] * 1e6 - th["pivot"]) / 1e3, *p)); xp = xk[m][i]
a.plot(xp, KF._kerr_scaled((x_th[m][i:i + 1] * 1e6 - th["pivot"]) / 1e3, *p), "v", color="C3", ms=9)
a.annotate("peak %+.1f kHz\n= $f_0+1.2\\beta$" % xp, (xp, 4.8), xytext=(1.5, 3.9), color="C3", fontsize=9,
           arrowprops=dict(arrowstyle="->", color="C3"))
a.legend(fontsize=8, loc="upper right")
fig.tight_layout()
fig.savefig(os.path.join(HERE, "figs", "kerr_peak_vs_f0.png"), dpi=130)
print("peak %+.3f kHz = %.2f beta; beta %.3f, Gamma %.3f" % (fp, fp / b, b, G))
