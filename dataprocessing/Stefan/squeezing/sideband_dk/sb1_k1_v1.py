"""#1 with ONE K and ONE Gamma for everything; temperature free per slice (and for the undriven reference).
Duffing: u_j = Q t_j (t = tone area / A_th, Q = K (n_ref + 1/2)), one Q and dw from the tracked splittings -> w_j, R_j, phi_j.
Spectra (both sidebands of a row jointly, outward coordinate, windows and weights as sb1_local.py, each side N0 + step P):
 V0  previous one-Gamma fits (a, position, area free per sideband), on the same grids, for the misfit reference
 V1  Eq. (2.1) + Duffing: positions w_j and ratio R_j from the Duffing fit; one theta_j = (n_j + 1/2)/(n_ref + 1/2) per row sets
     both areas (A_th theta c cosh^2 phi, ... sinh^2 phi) and the skew a = B c (Q theta - K/2) (f0/fF)^2 / 2 Gamma (K from T_ref)
 V2  skew only: positions and areas free per sideband, one a <= 0 for both (K > 0 from the frequencies, n_j >= 0 free)
First version (memo memos/old/sideband_1_oneK_v1). Usage: python sb1_k1_v1.py -> sb1k_v1_rows.png, sb1k_v1_summary.png, sb1k_v1.json"""
import os, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit, least_squares
import sb_dk_fit as SB
LAB, TREF = "1 v2 951", 0.060                                # reference-temperature assumption (group-A mode T), only for K and the 1/2
hd, rd = SB.rows_csv(LAB); f0, ATH = hd["f0"], hd["Area_th"]
J = json.load(open(os.path.join(SB.HERE, "sb1g_local.json"))); G0 = J["gx"]["Gc"]; rows = J["rows"]
tone = {int(q["drive_uV"]): float(q["area_tone_fW"]) for q in rd}
V = np.array([r["V"] for r in rows]); W0 = np.array([r["w0"] for r in rows]); T = np.array([tone[int(round(v * 1e3))] for v in V]) / ATH
fF = f0 + hd["dw"] * 1e-3; nb = lambda Tk: 1 / np.expm1(SB.h * f0 * 1e6 / (SB.kB * Tk)); NREF = nb(TREF)
wj = lambda Q, d: np.sqrt(np.clip((Q * T - d) * (3 * Q * T - d), 0, None))
fd = least_squares(lambda p: wj(*p) - W0, [W0[-1] / T[-1] / 2, hd["dw"]]); Q, DW = fd.x; U = Q * T; WD = wj(Q, DW)
fd2 = least_squares(lambda p: wj(p[0], hd["dw"]) - W0, [Q]); KREF = Q / (NREF + 0.5)
ph = np.log((3 * U - DW) / (U - DW)) / 4; RD = 1 / np.tanh(ph) ** 2; CD = np.cosh(2 * ph)
uu = ((np.sqrt(RD) - 1) / (np.sqrt(RD) + 1)) ** 2; BD = (15 * uu * uu - 6 * uu - 1) / 8
print("Duffing one K: Q = K(n_ref+1/2) %.3f kHz, dw %+.2f kHz (thermal %+.2f: Q %.3f, rms %.2f vs %.2f kHz); K = %.0f Hz at T_ref %.0f mK"
      % (Q, DW, hd["dw"], fd2.x[0], np.sqrt(np.mean(fd2.fun ** 2)), np.sqrt(np.mean(fd.fun ** 2)), KREF * 1e3, TREF * 1e3))
step = lambda z: 0.5 + np.arctan(z) / np.pi
shp = lambda x, x0, G, a: SB.ev(SB.dk(round(float(a), 3)), (x - x0) / G) / (G * 1e3)


def sig(x, y):                                               # weights as sb1_local.fit: free Lorentzian model, floored at the 10th percentile
    lor = lambda x, x0, G, A, N0: N0 + A / (G * 1e3) / np.pi / (1 + ((x - x0) / G) ** 2)
    h = max(y.max() - np.percentile(y, 10), 1e-3)
    p = curve_fit(lor, x, y, p0=[np.clip(x[np.argmax(y)], -0.55, 0.55), 0.3, np.pi * h * 300, np.percentile(y, 10)],
                  bounds=([-0.6, 0.03, 0, -np.inf], [0.6, 2, np.inf, np.inf]), maxfev=4000)[0]
    return np.maximum(lor(x, *p), np.percentile(y, 10))


def lin(cols, y, s):                                         # weighted linear least squares -> chi2, coefficients
    M = np.array(cols).T / s[:, None]; c = np.linalg.lstsq(M, y / s, rcond=None)[0]; return float(np.sum((M @ c - y / s) ** 2)), c


SD = [{nm: (np.array(r[nm]["x"]), np.array(r[nm]["y"]), sig(np.array(r[nm]["x"]), np.array(r[nm]["y"]))) for nm in ("up", "lo")} for r in rows]
XG, AF, AN, TH = np.arange(-0.6, 0.601, 0.02), np.round(np.arange(-1.5, 3.001, 0.05), 2), np.round(np.arange(-1.5, 0.001, 0.05), 2), np.geomspace(0.02, 3, 90)


def side(x, y, s, G, x0, a):                                 # one sideband: N0 + P step + A shape, all linear
    return lin([np.ones_like(x), step((x - x0) / G), shp(x, x0, G, a)], y, s)


def v02(i, G, agrid):                                        # min over x0 per side; V0: a per side, V2: one a for both
    C = {nm: np.array([[side(*SD[i][nm], G, x0, a)[0] for x0 in XG] for a in agrid]) for nm in ("up", "lo")}
    if agrid is AF:
        return sum(C[nm].min() for nm in C), {nm: (AF[np.unravel_index(C[nm].argmin(), C[nm].shape)[0]], XG[np.unravel_index(C[nm].argmin(), C[nm].shape)[1]]) for nm in C}
    tot = C["up"].min(1) + C["lo"].min(1); k = int(np.argmin(tot))
    return tot[k], {nm: (agrid[k], XG[np.argmin(C[nm][k])]) for nm in C}


def v1(i, G, th):                                            # theta fixes areas and skew; N0, P per side linear
    a = BD[i] * CD[i] * (Q * th - KREF / 2) * (f0 / fF) ** 2 / (2 * G); x0 = WD[i] - W0[i]; ch = 0
    for nm, w in (("up", np.cosh(ph[i]) ** 2), ("lo", np.sinh(ph[i]) ** 2)):
        x, y, s = SD[i][nm]; ch += lin([np.ones_like(x), step((x - x0) / G)], y - ATH * th * CD[i] * w * shp(x, x0, G, a), s)[0]
    return ch, a


def best1(i, G):
    c = [v1(i, G, t)[0] for t in TH]; k = int(np.argmin(c)); return c[k], TH[k]


def v1p(i, G):                                               # V1 with each sideband's position free (Duffing ratio, theta-tied area and skew kept)
    best = (np.inf,)
    for th in TH:
        a = BD[i] * CD[i] * (Q * th - KREF / 2) * (f0 / fF) ** 2 / (2 * G); ch, xs = 0, {}
        for nm, w in (("up", np.cosh(ph[i]) ** 2), ("lo", np.sinh(ph[i]) ** 2)):
            x, y, s = SD[i][nm]
            c = [lin([np.ones_like(x), step((x - x0) / G)], y - ATH * th * CD[i] * w * shp(x, x0, G, a), s)[0] for x0 in XG]
            ch += min(c); xs[nm] = XG[int(np.argmin(c))]
        if ch < best[0]:
            best = (ch, th, a, xs)
    return best


GG = np.round(np.arange(0.10, 0.401, 0.02), 3)
P1 = np.array([[best1(i, G)[0] for i in range(len(rows))] for G in GG]); G1 = GG[np.argmin(P1.sum(1))]
P2 = np.array([[v02(i, G, AN)[0] for i in range(len(rows))] for G in GG]); G2 = GG[np.argmin(P2.sum(1))]
print("one Gamma: V1 %.0f Hz, V2 %.0f Hz (V0: %.0f Hz)" % (G1 * 1e3, G2 * 1e3, G0 * 1e3), flush=True)
TK = lambda n_: SB.h * f0 * 1e6 / SB.kB / np.log1p(1 / n_) if n_ > 0 else 0.0      # temperature of occupation n_ at f0 (K)
Tth = lambda th: TK((NREF + 0.5) * th - 0.5)                                        # temperature of a theta (reference at TREF)
out = []
for i, r in enumerate(rows):
    c0, p0 = v02(i, G0, AF); c2, p2 = v02(i, G2, AN); c1, th = best1(i, G1); a1 = v1(i, G1, th)[1]; cp, thp, ap, xp = v1p(i, G1)
    a2 = p2["up"][0]; c2, p2 = v02(i, G2, np.round(np.arange(max(-1.5, a2 - 0.05), min(0, a2 + 0.05) + 1e-9, 0.005), 3)); a2 = p2["up"][0]
    T2 = TK(2 * G2 * a2 * (fF / f0) ** 2 / (BD[i] * CD[i]) / KREF)                  # skew -> K n_j -> n_j (Duffing B, c)
    Au, Al = [side(*SD[i][nm], G0, p0[nm][1], p0[nm][0])[1][2] for nm in ("up", "lo")]; Rm = Au / Al; thA = (Au + Al) / (ATH * ((Rm + 1) / (Rm - 1)) ** 2)
    out.append(dict(V=r["V"], w0=W0[i], wD=WD[i], RD=RD[i], th=th, a1=a1, T1=Tth(th), a2=a2, T2=T2, c0=c0, c1=c1, c2=c2, p0=p0, p2=p2,
                    cp=cp, thp=thp, ap=ap, xp=xp, Tp=Tth(thp), Rm=Rm, thA=thA, TA=Tth(thA)))
    o = out[-1]
    print("%.2f mV w0 %5.2f wD %5.2f | R %5.1f Duff %4.1f | V1 th %.2f a %+.2f T %5.1f mK x%5.2f | V1p th %.2f T %4.1f x%5.2f | V2 a %+.3f T %4.1f x%4.2f | areas th %.2f T %4.1f" % (
        r["V"], W0[i], WD[i], Rm, RD[i], th, a1, o["T1"] * 1e3, c1 / c0, thp, o["Tp"] * 1e3, cp / c0, a2, T2 * 1e3, c2 / c0, thA, o["TA"] * 1e3), flush=True)
C = {k: sum(o[k] for o in out) for k in ("c0", "c1", "c2", "cp")}
print("total misfit / V0: V1 %.2f, V1p %.2f, V2 %.2f" % (C["c1"] / C["c0"], C["cp"] / C["c0"], C["c2"] / C["c0"]))
json.dump(dict(Q=Q, dw=DW, K=KREF, Tref=TREF, G0=G0, G1=G1, G2=G2, GG=GG, P1=P1, P2=P2, rows=out), open(os.path.join(SB.HERE, "sb1k_v1.json"), "w"), default=lambda v: np.asarray(v).tolist())


def curves(i, nm):                                           # (V0, V1, V2) model curves of one side
    x, y, s = SD[i][nm]; o = out[i]; res = []
    for G, (a, x0) in ((G0, o["p0"][nm]), (G2, o["p2"][nm])):
        c = side(x, y, s, G, x0, a)[1]; res.append(c[0] + c[1] * step((x - x0) / G) + c[2] * shp(x, x0, G, a))
    x0 = WD[i] - W0[i]; w = np.cosh(ph[i]) ** 2 if nm == "up" else np.sinh(ph[i]) ** 2
    m = ATH * o["th"] * CD[i] * w * shp(x, x0, G1, o["a1"]); c = lin([np.ones_like(x), step((x - x0) / G1)], y - m, s)[1]
    return res[0], m + c[0] + c[1] * step((x - x0) / G1), res[1]


n = len(rows); fig, ax = plt.subplots((n + 1) // 2, 4, figsize=(15, 2.0 * ((n + 1) // 2)))
for i in range(n):
    for j, nm in enumerate(("up", "lo")):
        a = ax[i // 2, 2 * (i % 2) + j]; x, y, _ = SD[i][nm]; m0, m1, m2 = curves(i, nm); hh = m0.max()
        a.plot(x, y / hh, color="0.6", lw=0.8); a.plot(x, m0 / hh, color="k", lw=0.9); a.plot(x, m1 / hh, color="C3", lw=1.1); a.plot(x, m2 / hh, "--", color="C0", lw=1.0)
        o = out[i]; a.set_title("%.2f mV upper: $T_j$ = %.1f mK (V1), %.1f mK (V2)" % (V[i], o["T1"] * 1e3, o["T2"] * 1e3) if nm == "up" else
                                "lower: misfit x%.1f (V1), x%.2f (V2)" % (o["c1"] / o["c0"], o["c2"] / o["c0"]), fontsize=8)
        a.tick_params(labelsize=7)
fig.suptitle("#1, fridge 34 mK, reference taken at %.0f mK: grey data; black previous fits (one $\\Gamma$, free $a$, position, area); red one $K$ + Duffing, "
             "$T_j$ per row (V1); blue dashed $a\\leq0$ common (V2); x outward (kHz), y / black peak" % (TREF * 1e3), fontsize=9)
fig.tight_layout(); fig.savefig(os.path.join(SB.HERE, "sb1k_v1_rows.png"), dpi=120); plt.close(fig)

fig, ax = plt.subplots(2, 2, figsize=(11, 7.2)); ax = ax.ravel()
for k, mk, lab in (("T1", "C3o-", "V1: one $K$ + Duffing"), ("Tp", "C2^-", "V1, positions free"), ("T2", "C0s--", "V2: from the skew ($a\\leq0$)"),
                   ("TA", "kD:", "from the areas (previous fits)")):
    t = np.array([o[k] for o in out]) * 1e3; ax[3].plot(V, np.minimum(t, 68), mk, ms=4, label=lab)
    for v_, t_ in zip(V, t):
        if t_ > 68:
            ax[3].annotate("%.0f mK" % t_, (v_, 68), xytext=(v_ * 1.08, 63), fontsize=7, color=mk[:2] if mk[0] == "C" else "k")
ax[3].axhline(34, color="0.5", lw=0.8); ax[3].text(0.56, 35, "fridge 34 mK", fontsize=7, color="0.4")
ax[3].axhline(TREF * 1e3, color="0.5", lw=0.8, ls="--"); ax[3].text(0.56, TREF * 1e3 + 1, "reference (assumed) %.0f mK" % (TREF * 1e3), fontsize=7, color="0.4")
ax[3].set(xscale="log", xlabel="drive (mV)", ylabel="$T_j$ (mK)", ylim=(0, 70), title="temperature of each slice"); ax[3].legend(fontsize=7, loc="center right")
ax[0].plot(V, W0, "ko", ms=4, label="measured (tracked)"); ax[0].plot(V, WD, "C3-", label=r"one $K$: $\delta\omega=%+.2f$ kHz" % DW)
ax[0].set(xscale="log", xlabel="drive (mV)", ylabel=r"$\omega_j$ (kHz)", title="sideband splitting"); ax[0].legend(fontsize=7)
ax[1].plot(V, [o["Rm"] for o in out], "ko", ms=4, label="measured (previous fits)"); ax[1].plot(V, RD, "C3-", label="one-$K$ Duffing")
ax[1].set(xscale="log", yscale="log", xlabel="drive (mV)", ylabel="$R=A_+/A_-$", title="sideband ratio"); ax[1].legend(fontsize=7)
ax[2].plot(V, [o["c1"] / o["c0"] for o in out], "C3o-", ms=4, label="V1: one $K$ + Duffing, $T$ per row")
ax[2].plot(V, [o["cp"] / o["c0"] for o in out], "C2^-", ms=4, label="V1, positions free")
ax[2].plot(V, [o["c2"] / o["c0"] for o in out], "C0s--", ms=4, label="V2: common $a\\leq0$"); ax[2].axhline(1, color="k", lw=0.8)
ax[2].set(xscale="log", yscale="log", xlabel="drive (mV)", ylabel="misfit / previous fits", title="fit quality"); ax[2].legend(fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(SB.HERE, "sb1k_v1_summary.png"), dpi=130); plt.close(fig)
