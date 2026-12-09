"""#1: can slow upward jumps of f0 make the shoulder? (1) Undriven reference line = Lorentzian (half width G0) convolved with an f0
distribution p(D) = (1-fr) delta(D) + fr exp(-D/tau)/tau (D >= 0, upward); fit fr, tau, G0. (2) For each driven row: fixed drive force
from the row's core (w_j0, detuning d0 from R); for each D the Duffing state at detuning d0 - D gives w_j(D), R(D) and sideband weights
c^2 R/(R+1), c^2/(R+1) (Dykman, same temperature); average over p(D) with the core width -> predicted strong/weak sideband shapes,
no free parameters. Writes sb1_jitter.png, sb1_jitter.json."""
import os, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import sb_dk_fit as SB
LAB = "1 v2 951"
_, db, bg, ids, tid, _, _ = [d for d in SB.KF.DATASETS if d[0] == LAB][0]
x_th, y_th = SB.KF.cached(os.path.basename(db)[:-3], db, bg, ids, tid)[3:5]
hd, rd = SB.rows_csv(LAB); f0 = hd["f0"]
dth = (np.asarray(x_th) - f0) * 1e3; yth = np.asarray(y_th) * 1e15
DD = np.arange(0, 40, 0.01)


def lor(x, G):
    return G / np.pi / (G * G + x * x)


def undriven(x, c0, G0, fr, tau, A, N0):
    p = np.exp(-DD / tau) / tau * 0.01                                         # tail weights per grid step
    tail = (lor(x[:, None] - c0 - DD[None, :], G0) * p[None, :]).sum(1)
    return N0 + A * ((1 - fr) * lor(x - c0, G0) + fr * tail) / 1e3


m = (dth > -15) & (dth < 30) & np.isfinite(yth)
p0 = [0, 0.4, 0.5, 5, 1e5, 0.5]
pu, cu = curve_fit(undriven, dth[m], yth[m], p0=p0, bounds=([-2, 0.05, 0, 0.2, 0, -5], [2, 3, 1, 40, np.inf, 20]), maxfev=20000)
c0, G0, fr, tau, Au, Nu = pu
print("undriven line: core at %+.2f kHz from f0, G0 %.3f kHz, tail fraction %.2f, tail scale %.2f kHz, N0 %.2f fW/Hz" % (c0, G0, fr, tau, Nu))
u_of = lambda w, d: (2 * d + np.sqrt(d * d + 3 * w * w)) / 3


def state(u0, d0, G, D):
    """Duffing at fixed drive force: u (u-d)^2 + u G^2 = F2; continue the branch from D=0 (largest real root near the previous u)"""
    F2 = u0 * ((u0 - d0) ** 2 + G * G); us, prev = [], u0
    for Dk in D:
        d = d0 - Dk
        r = np.roots([1, -2 * d, d * d + G * G, -F2]); r = r[(abs(r.imag) < 1e-9) & (r.real > 0)].real
        prev = r[np.argmin(abs(r - prev))] if len(r) else np.nan; us.append(prev)
    u = np.array(us); d = d0 - D
    wj = np.sqrt(np.clip((u - d) * (3 * u - d), 0, None)); rr = (3 * u - d) / (u - d)
    R = ((np.sqrt(rr) + 1) / (np.sqrt(rr) - 1)) ** 2; c = (R + 1) / (R - 1)
    return wj, R, c


J = json.load(open(os.path.join(SB.HERE, "sb1_local.json")))["rows"]
XG = np.linspace(-1.8, 1.8, 181)
res, panels = [], []
for r in J:
    if r["W"] < 1.8 or round(r["V"], 2) not in (0.8, 1.65, 2.85, 4.92):
        continue
    Fu, Fl = r["up"]["fits"]["LS"]["p"], r["lo"]["fits"]["LS"]["p"]
    R0 = Fu["A"] / Fl["A"]; w0 = r["w0"] + 0.5 * (Fu["x0"] + Fl["x0"]); Gc = 0.5 * (Fu["G"] + Fl["G"])
    s = (np.sqrt(R0) + 1) / (np.sqrt(R0) - 1); d0 = w0 * (s - 3 / s) / 2; u0 = u_of(w0, d0)
    wj, R, c = state(u0, d0, Gc, DD)
    pw = np.r_[(1 - fr), fr * np.exp(-DD[1:] / tau) / tau * 0.01]           # p(D): core at D=0, upward tail
    Wu, Wl = c ** 2 * R / (R + 1), c ** 2 / (R + 1)                           # sideband weights at the same temperature
    ok = np.isfinite(wj)
    pred_u = (pw[ok][None, :] * Wu[ok][None, :] * lor(XG[:, None] + w0 - wj[ok][None, :], Gc)).sum(1)
    pred_l = (pw[ok][None, :] * Wl[ok][None, :] * lor(XG[:, None] + w0 - wj[ok][None, :], Gc)).sum(1)
    yu, xu = np.array(r["up"]["y"]), np.array(r["up"]["x"]); yl, xl = np.array(r["lo"]["y"]), np.array(r["lo"]["x"])
    dat_u = np.interp(XG, xu - Fu["x0"], yu - Fu["N0"]); dat_l = np.interp(XG, xl - Fl["x0"], yl - Fl["N0"])  # data minus inner level
    lev = lambda y, a, b: float(np.mean(y[(XG > a) & (XG < b)]))
    o = dict(V=r["V"], w0=w0, d0=d0, u0=u0, R0=R0, Gc=Gc, sh_pred=(lev(pred_u, 1, 1.6) - lev(pred_u, -1.6, -1)) / pred_u.max(),
             sh_data=(lev(dat_u, 1, 1.6) - lev(dat_u, -1.6, -1)) / dat_u.max(), wj_at=[float(np.interp(v, DD, wj)) for v in (1, 3, 10)])
    res.append(o); panels.append((r["V"], dat_u, pred_u, dat_l, pred_l))
    print("%.2f mV: w0 %.2f d0 %+.2f u0 %.2f G %.2f | w_j at D=1,3,10 kHz: %s | shoulder/peak: predicted %.3f, data %.3f" % (
        r["V"], w0, d0, u0, Gc, " ".join("%.1f" % v for v in o["wj_at"]), o["sh_pred"], o["sh_data"]))
fig, ax = plt.subplots(2, len(panels) + 1, figsize=(4 * (len(panels) + 1), 7.2))
a = ax[0, 0]; mm = (dth > -8) & (dth < 25)
a.plot(dth[mm], yth[mm], color="0.5", lw=0.7, label="undriven line (run 1185)"); a.plot(dth[mm], undriven(dth[mm], *pu), color="C3", label="core + upward tail")
a.set(yscale="log", xlabel=r"$f-f_0$ (kHz)", ylabel="PSD (fW/Hz)", title="tail fraction %.2f, scale %.1f kHz" % (fr, tau)); a.legend(fontsize=7)
ax[1, 0].axis("off")
for j, (V, du, pu_, dl, pl) in enumerate(panels):
    for i, (d, pp, nm) in enumerate(((du, pu_, "strong"), (dl, pl, "weak"))):
        a = ax[i, j + 1]
        a.plot(XG, d / d.max(), color="0.3", lw=1.4, label="data (inner level subtracted)")
        a.plot(XG, pp / pp.max(), color="C0", lw=1.3, label="jitter prediction")
        a.set(title="#1 %.2f mV, %s sideband" % (V, nm), xlabel="outward from the sideband (kHz)", ylim=(-0.05, 1.1)); a.legend(fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(SB.HERE, "sb1_jitter.png"), dpi=120); plt.close(fig)
json.dump(dict(undriven=dict(c0=c0, G0=G0, fr=fr, tau=tau, N0=Nu), rows=res), open(os.path.join(SB.HERE, "sb1_jitter.json"), "w"), indent=1, default=float)
