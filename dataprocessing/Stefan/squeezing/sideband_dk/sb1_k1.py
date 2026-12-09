"""#1 with ONE K and ONE Gamma for all slices, temperature free in every slice (memo sideband_A/sideband_1_oneK).
K from the sideband splittings (Duffing, one K): u_j = Q t_j, t = tone area / A_th, Q = K (n_ref + 1/2); K for the reference at TREF.
Line shape: each sideband a DK line (Eq. 2.1) on N0 + step P, position and area free per sideband (windows and weights as sb1_local.py);
one skew a_j <= 0 for both sidebands of a slice, a_j = B c K n_j (w0/wF)^2 / 2 Gamma (B, c of the Duffing R) -> slice temperature T_j;
one Gamma for all slices (joint misfit). Compared with the previous fits (sb1g_local: one Gamma 190 Hz, skew free per sideband).
flat: no step (N0 + A shape); orange dashed = DK on a flat background, skew and width free (sb1_local.json, memo sideband_1_local).
Usage: python sb1_k1.py [flat] -> sb1k[F]_rows.png, sb1k[F]_summary.png, sb1k[F].json (first version with more variants: sb1_k1_v1.py)"""
import os, sys, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit, least_squares
import sb_dk_fit as SB
LAB, TREF = "1 v2 951", 0.060                                # reference temperature (group-A mode temperature): sets K
FL = "flat" in sys.argv; TG = "sb1kF" if FL else "sb1k"
FR = {r["V"]: r for r in json.load(open(os.path.join(SB.HERE, "sb1_local.json")))["rows"]}      # orange dashed: DK, flat background, a and G free
hd, rd = SB.rows_csv(LAB); f0, ATH = hd["f0"], hd["Area_th"]
J = json.load(open(os.path.join(SB.HERE, "sb1g_local.json"))); G0 = J["gx"]["Gc"]; rows = J["rows"]
tone = {int(q["drive_uV"]): float(q["area_tone_fW"]) for q in rd}
V = np.array([r["V"] for r in rows]); W0 = np.array([r["w0"] for r in rows]); T = np.array([tone[int(round(v * 1e3))] for v in V]) / ATH
fF = f0 + hd["dw"] * 1e-3; nb = lambda Tk: 1 / np.expm1(SB.h * f0 * 1e6 / (SB.kB * Tk)); NREF = nb(TREF)
TK = lambda n_: SB.h * f0 * 1e6 / SB.kB / np.log1p(1 / n_) if n_ > 0 else 0.0      # temperature of occupation n_ at f0 (K)
wj = lambda Q, d: np.sqrt(np.clip((Q * T - d) * (3 * Q * T - d), 0, None))
fd = least_squares(lambda p: wj(*p) - W0, [W0[-1] / T[-1] / 2, hd["dw"]]); Q, DW = fd.x; U = Q * T; WD = wj(Q, DW)
fd2 = least_squares(lambda p: wj(p[0], hd["dw"]) - W0, [Q]); K = Q / (NREF + 0.5)
ph = np.log((3 * U - DW) / (U - DW)) / 4; RD = 1 / np.tanh(ph) ** 2; CD = np.cosh(2 * ph)
uu = ((np.sqrt(RD) - 1) / (np.sqrt(RD) + 1)) ** 2; BD = (15 * uu * uu - 6 * uu - 1) / 8
print("Duffing one K: Q = K(n_ref+1/2) %.3f kHz, dw %+.2f kHz, rms %.2f kHz (thermal dw %+.2f: rms %.2f); K = %.0f Hz at T_ref %.0f mK; R_D %.1f-%.1f"
      % (Q, DW, np.sqrt(np.mean(fd.fun ** 2)), hd["dw"], np.sqrt(np.mean(fd2.fun ** 2)), K * 1e3, TREF * 1e3, RD.min(), RD.max()))
step = lambda z: 0.5 + np.arctan(z) / np.pi
shp = lambda x, x0, G, a: SB.ev(SB.dk(round(float(a), 3)), (x - x0) / G) / (G * 1e3)


def sig(x, y):                                               # weights as sb1_local.fit: free Lorentzian model, floored at the 10th percentile
    lor = lambda x, x0, G, A, N0: N0 + A / (G * 1e3) / np.pi / (1 + ((x - x0) / G) ** 2)
    h = max(y.max() - np.percentile(y, 10), 1e-3)
    p = curve_fit(lor, x, y, p0=[np.clip(x[np.argmax(y)], -0.55, 0.55), 0.3, np.pi * h * 300, np.percentile(y, 10)],
                  bounds=([-0.6, 0.03, 0, -np.inf], [0.6, 2, np.inf, np.inf]), maxfev=4000)[0]
    return np.maximum(lor(x, *p), np.percentile(y, 10))


def side(x, y, s, G, x0, a, st=not FL):                      # one sideband: N0 (+ P step) + A shape, linear least squares -> chi2, coefficients, model
    M = np.array([np.ones_like(x)] + [step((x - x0) / G)] * st + [shp(x, x0, G, a)]).T; c = np.linalg.lstsq(M / s[:, None], y / s, rcond=None)[0]
    return float(np.sum(((M @ c - y) / s) ** 2)), c, M @ c


SD = [{nm: (np.array(r[nm]["x"]), np.array(r[nm]["y"]), sig(np.array(r[nm]["x"]), np.array(r[nm]["y"]))) for nm in ("up", "lo")} for r in rows]
XG, AF, AN, AP = np.arange(-0.6, 0.601, 0.02), np.round(np.arange(-1.5, 3.001, 0.05), 2), np.round(np.arange(-1.5, 0.001, 0.05), 2), np.round(np.arange(-1, 1e-9, 0.005), 3)
prof = lambda i, G, ag, st=not FL: {nm: np.array([[side(*SD[i][nm], G, x0, a, st)[0] for x0 in XG] for a in ag]) for nm in ("up", "lo")}   # chi2(a, x0)
common = lambda C: C["up"].min(1) + C["lo"].min(1)          # one a for both sidebands, positions free
aT = lambda i, G, Tk: BD[i] * CD[i] * K * nb(Tk) * (f0 / fF) ** 2 / (2 * G)       # skew of slice i at temperature Tk
GG, JS = np.round(np.arange(0.40, 1.001, 0.02) if FL else np.arange(0.10, 0.401, 0.02), 3), os.path.join(SB.HERE, TG + ".json")
if "plot" in sys.argv:                                       # redraw from the saved fits
    JJ = json.load(open(JS)); G2, out = JJ["G2"], JJ["rows"]
else:
    P2 = np.array([[common(prof(i, G, AN)).min() for i in range(len(rows))] for G in GG]); G2 = float(GG[np.argmin(P2.sum(1))])
    print("one Gamma %.0f Hz (previous fits %.0f Hz)" % (G2 * 1e3, G0 * 1e3), flush=True)
    out = []
    for i, r in enumerate(rows):
        C0 = prof(i, G0, AF, True); c0 = sum(C.min() for C in C0.values()); cD = sum(FR[r["V"]][nm]["fits"]["D"]["chi2"] for nm in ("up", "lo"))
        p0 = {nm: (AF[np.unravel_index(C.argmin(), C.shape)[0]], XG[np.unravel_index(C.argmin(), C.shape)[1]]) for nm, C in C0.items()}
        C2 = prof(i, G2, AP); t = common(C2); k = int(np.argmin(t)); dof = len(SD[i]["up"][0]) + len(SD[i]["lo"][0]) - (7 if FL else 9)
        ok = AP[t <= t[k] * (1 + 1 / dof)]                   # range: delta chi2 = chi2_min / dof, as in sideband_1_local
        Ta = lambda a: TK(2 * G2 * a * (fF / f0) ** 2 / (BD[i] * CD[i]) / K)
        cT = {Tk: sum(min(side(*SD[i][nm], G2, x0, aT(i, G2, Tk))[0] for x0 in XG) for nm in ("up", "lo")) for Tk in (0.034, TREF)}
        out.append(dict(V=r["V"], w0=W0[i], wD=WD[i], RD=RD[i], a=AP[k], a_lo=ok.min(), a_hi=ok.max(), T=Ta(AP[k]), T_lo=Ta(ok.max()), T_hi=Ta(ok.min()),
                        c0=c0, c2=t[k], c34=cT[0.034], c60=cT[TREF], a34=aT(i, G2, 0.034), a60=aT(i, G2, TREF), p0=p0, cD=cD,
                        p2={nm: (AP[k], XG[np.argmin(C2[nm][k])]) for nm in C2}))
        o = out[-1]
        print("%.2f mV w0 %5.2f | a %+.3f [%+.3f, %+.3f] T %4.1f mK [%4.1f, %4.1f] | misfit/previous %.2f (orange %.2f) | at 34 mK (a %+.2f) x%.1f, at %.0f mK (a %+.2f) x%.1f" % (
            r["V"], W0[i], o["a"], o["a_lo"], o["a_hi"], o["T"] * 1e3, o["T_lo"] * 1e3, o["T_hi"] * 1e3, o["c2"] / c0, cD / c0, o["a34"], o["c34"] / c0, TREF * 1e3, o["a60"], o["c60"] / c0), flush=True)
    S = {k: sum(o[k] for o in out) for k in ("c0", "c2", "c34", "c60", "cD")}
    print("total misfit / previous: free T %.2f, all at 34 mK %.1f, all at %.0f mK %.1f; orange %.2f" % (S["c2"] / S["c0"], S["c34"] / S["c0"], TREF * 1e3, S["c60"] / S["c0"], S["cD"] / S["c0"]))
    json.dump(dict(Q=Q, dw=DW, K=K, Tref=TREF, G0=G0, G2=G2, GG=GG, P2=P2, tot=S, rows=out), open(JS, "w"), default=lambda v: np.asarray(v).tolist())
curve = lambda x, y, s, G, a, x0, st=not FL: side(x, y, s, G, x0, a, st)
sd = [{nm: (curve(*SD[i][nm], G0, *o["p0"][nm], st=True)[0], curve(*SD[i][nm], G2, *o["p2"][nm])[0], FR[o["V"]][nm]["fits"]["D"]["chi2"])
       for nm in ("up", "lo")} for i, o in enumerate(out)]      # misfit per sideband: previous, one-K, orange

n = len(rows); fig, ax = plt.subplots((n + 1) // 2, 4, figsize=(15, 2.0 * ((n + 1) // 2)))
for i, o in enumerate(out):
    for j, nm in enumerate(("up", "lo")):
        a = ax[i // 2, 2 * (i % 2) + j]; x, y, s = SD[i][nm]; m0, m2 = curve(x, y, s, G0, *o["p0"][nm], st=True)[2], curve(x, y, s, G2, *o["p2"][nm])[2]; hh = m0.max()
        a.plot(x, y / hh, color="0.6", lw=0.8); a.plot(x, m0 / hh, color="k", lw=0.9)
        if FL:
            p = FR[o["V"]][nm]["fits"]["D"]["p"]; a.plot(x, (p["N0"] + p["A"] * shp(x, p["x0"], p["G"], p["a"])) / hh, "--", color="C1", lw=1.0)
        a.plot(x, m2 / hh, color="C3", lw=1.1)
        Ts = ("$T_j$ = %.1f mK [%.1f, %.1f]" % (o["T"] * 1e3, o["T_lo"] * 1e3, o["T_hi"] * 1e3)) if o["a"] < 0 else "$T_j$ < %.1f mK" % (o["T_hi"] * 1e3)
        q = sd[i][nm]; ms = "misfit x%.1f (orange x%.1f)" % (q[1] / q[0], q[2] / q[0])
        a.set_title(("%.2f mV strong: %s" % (o["V"], ms) if nm == "up" else "weak: %s; %s" % (ms, Ts)) if FL else
                    "%.2f mV upper: %s" % (o["V"], Ts) if nm == "up" else "lower: $a_j=%+.3f$, misfit x%.2f" % (o["a"], o["c2"] / o["c0"]), fontsize=8)
        a.tick_params(labelsize=7)
fig.suptitle("#1, fridge 34 mK: grey data; black previous fits (one $\\Gamma$ = %.0f Hz, skew free per sideband, with step)%s;\nred one $K$ and one $\\Gamma$ = %.0f Hz%s, "
             "temperature $T_j$ free per slice (reference at %.0f mK); x outward (kHz), y / black peak%s" % (
                 G0 * 1e3, "; orange dashed DK on a flat background, skew and width free per sideband" if FL else "", G2 * 1e3, ", no step" if FL else "", TREF * 1e3,
                 "; titles: misfit / black, per sideband" if FL else ""), fontsize=9)
fig.tight_layout(); fig.savefig(os.path.join(SB.HERE, TG + "_rows.png"), dpi=120); plt.close(fig)

fig, ax = plt.subplots(1, 3, figsize=(14, 3.7))
ax[0].plot(V, W0, "ko", ms=4, label="measured (tracked)"); ax[0].plot(V, WD, "C3-", label=r"one $K$: $\delta\omega=%+.2f$ kHz" % DW)
ax[0].set(xscale="log", xlabel="drive (mV)", ylabel=r"$\omega_j$ (kHz)", title="sideband splitting: one $K$"); ax[0].legend(fontsize=7)
Tm = np.array([[o["T"], o["T_lo"], o["T_hi"]] for o in out]) * 1e3
ax[1].errorbar(V, Tm[:, 0], yerr=[Tm[:, 0] - Tm[:, 1], Tm[:, 2] - Tm[:, 0]], fmt="C3o", ms=4, capsize=2, label="from the fit")
ax[1].axhline(34, color="0.5", lw=0.8); ax[1].text(0.56, 35.5, "fridge 34 mK", fontsize=7, color="0.4")
ax[1].axhline(TREF * 1e3, color="0.5", lw=0.8, ls="--"); ax[1].text(0.56, TREF * 1e3 + 1.5, "reference %.0f mK (sets $K$)" % (TREF * 1e3), fontsize=7, color="0.4")
ax[1].set(xscale="log", xlabel="drive (mV)", ylabel="$T_j$ (mK)", ylim=(0, 70), title="mode temperature of each slice")
for j, nm in enumerate(("up", "lo") if FL else ()):          # no step: strong and weak sideband separately
    q = np.array([z[nm] for z in sd]); f_ = dict(ms=4, mfc="none" if j else None)
    ax[2].plot(V, q[:, 1] / q[:, 0], "C3o" + ("--" if j else "-"), label="$T_j$ free, " + ("weak" if j else "strong"), **f_)
    ax[2].plot(V, q[:, 2] / q[:, 0], "C1^:", label="orange (skew, width free), " + ("weak" if j else "strong"), **f_)
if not FL:
    ax[2].plot(V, [o["c2"] / o["c0"] for o in out], "C3o-", ms=4, label="$T_j$ free")
ax[2].plot(V, [o["c34"] / o["c0"] for o in out], "s--", color="C0" if FL else "C1", ms=4, label="all slices at 34 mK" + (" (both)" if FL else "")); ax[2].axhline(1, color="k", lw=0.8)
ax[2].set(xscale="log", yscale="log", xlabel="drive (mV)", ylabel="misfit / previous fits", title="fit quality" + (", no step" if FL else "")); ax[2].legend(fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(SB.HERE, TG + "_summary.png"), dpi=130); plt.close(fig)
