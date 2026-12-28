"""#1 (baseline): are the tone copies (+15 kHz etc., out_v1/line_vs_tone.json) copies of the whole signal? On the saved spectra of the plain
delta-per-slice fit (all_TDflatd.json, nothing re-simulated): misfit with the copies S -> S + sum_k e_k S(x - s_k) (dfree_fit.cpy) for
e15 = 0, e15 profiled with A_T, and all e_k free; misfit and model/data area by region; residual of the plain fit around w_j + 15 kHz with
the predicted copy. HANDOFF_tone_copies_and_comb.md, memo memos/misfit/.
usage: python tone_copies.py -> out_v1/tone_copies/look.json, look_residuals.png (also the 50 Hz comb kernel on the saved spectra)"""
import os, sys, json, math, datetime, numpy as np
sys.argv = ["dfree_fit.py", "look", "copies"]
import dfree_fit as D
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import minimize, minimize_scalar
DF, FD, T = D.DF, D.FD, D.T
OD = os.path.join(D.OUT, "tone_copies"); os.makedirs(OD, exist_ok=True)
REG = [("weak side", -15, -0.7), ("0.7-10", 0.7, 10), ("10-20", 10, 20), ("20-30", 20, 30)]
ctx = T.prepare(); x, bw, use, tw, R, IV = ctx; D.CTX = ctx
DAY = datetime.datetime.fromtimestamp(FD.ladder()[0]["t_start"]).strftime("%Y-%m-%d")
TL = next("fridge %.0f mK" % (1e3 * float(l.split()[2])) for l in open(os.path.join(FD.HERE, *[".."] * 4, "minmaxtemp_triton2_CD12_B5_F4.txt")) if l.split()[0] == DAY)
a = json.load(open(os.path.join(D.OUT, "all_TDflatd.json"))); p = dict(a["params"]); RW = {o["uV"]: o for o in a["rows"]}
fit = [D.ALL.index(v) for v in D.FIT]; sub = ctx[:4] + ([R[j] for j in fit], ctx[5])
sims = [(np.array(RW[D.ALL[j]]["S"]), RW[D.ALL[j]]["coh"], RW[D.ALL[j]]["n2"]) for j in fit]
W = {round(o["drive_mV"], 3): o["main"]["x0"] for o in json.load(open(os.path.join(FD.INP, "stageA_1.json")))["rows"] if o.get("main")}


def regions(r, mu):
    u = r["use"]; i = np.where(u)[0]; i = i[:len(i) // 2 * 2].reshape(-1, 2); i = i[i[:, 1] - i[:, 0] == 1]
    Pm, mm, vm = r["P"][i].mean(1), np.maximum(mu[i].mean(1), 1e-6), r["var"][i].mean(1) / 2; dev = mm ** 2 / vm * (np.log(mm / Pm) + Pm / mm - 1)
    xp = x[i].mean(1); sd, sm = DF.inp(r, r["P"]), DF.inp(r, mu); q = dict(misfit=float(dev.mean()))
    for lab, lo, hi in REG:
        k = u & (x > lo) & (x < hi); q[lab] = dict(misfit=float(dev[(xp > lo) & (xp < hi)].mean()), ratio=float(sm[k].sum() / sd[k].sum()))
    return q


def evaluate(tag, pp, ss):
    L, parts = DF.nll(pp, sub, ss); nb = sum(q["nbins"] for q in parts)
    rg = [regions(r, DF.mu_of(pp, r, s[0], x)) for r, s in zip(sub[4], ss)]
    print("%-28s L %8.1f  %.2f per bin  A_T %.2f  per slice %s" % (tag, L, sum(q["whittle"] for q in parts) / nb, pp["A_T"], " ".join("%.1f" % (q["whittle"] / q["nbins"]) for q in parts)))
    for lab, _, _ in REG:
        print("   %-10s misfit %s   model/data %s" % (lab, " ".join("%5.1f" % g[lab]["misfit"] for g in rg), " ".join("%.2f" % g[lab]["ratio"] for g in rg)))
    return dict(tag=tag, L=L, per_bin=sum(q["whittle"] for q in parts) / nb, A_T=pp["A_T"], per_slice=[q["whittle"] / q["nbins"] for q in parts], regions=rg,
                tone=[q["tone_model"] / q["tone_data"] for q in parts])


out = dict(params=p, copies=D.CPS, runs=[])
out["runs"].append(evaluate("plain (saved)", p, sims))
A0, L0, _ = T.profile(p, sub, [D.cpy(s, 0.0) for s in sims]); out["runs"].append(evaluate("fixed copies, e15 = 0", dict(p, A_T=A0), [D.cpy(s, 0.0) for s in sims]))
A1, L1, e1 = D.cprofile(p, sub, sims); out["runs"].append(evaluate("fixed copies, e15 %.4f" % e1, dict(p, A_T=A1), [D.cpy(s, e1) for s in sims])); out["e15"] = e1
A2, L2, _ = T.profile(p, sub, [D.cpy(s, 0.05) for s in sims]); out["runs"].append(evaluate("fixed copies, e15 = 0.05", dict(p, A_T=A2), [D.cpy(s, 0.05) for s in sims]))
CP0 = list(D.CPS)


def allfree(z):
    D.CPS[:] = [(s_, None if f is None else math.exp(v)) for (s_, f), v in zip(CP0, z)]
    return T.profile(p, sub, [D.cpy(s, math.exp(z[0])) for s in sims])[1]


z0 = np.log([0.05 if f is None else f for _, f in CP0]); r = minimize(allfree, z0, method="Nelder-Mead", options=dict(maxiter=1500, xatol=1e-3, fatol=0.2))
allfree(r.x); A3, L3, _ = T.profile(p, sub, [D.cpy(s, math.exp(r.x[0])) for s in sims]); ef = [float(math.exp(v)) for v in r.x]
out["runs"].append(evaluate("all copies free", dict(p, A_T=A3), [D.cpy(s, ef[0]) for s in sims])); out["all_free"] = [[s_, e] for (s_, _), e in zip(CP0, ef)]
print("all free (shift: fitted / measured):", "  ".join("%+.2f: %.4f/%s" % (s_, e, "free" if f is None else "%.4f" % f) for (s_, f), e in zip(CP0, ef)))
D.CPS[:] = CP0; json.dump(out, open(os.path.join(OD, "look.json"), "w"), indent=1, default=float)
fig, ax = plt.subplots(len(fit), 1, figsize=(12, 2.1 * len(fit)), sharex=True)
for k, (j, s) in enumerate(zip(fit, sims)):
    rr = R[j]; w = W[round(rr["V"], 3)]; mu = DF.mu_of(p, rr, s[0], x); res = DF.inp(rr, rr["P"]) - DF.inp(rr, mu)
    cp = p["A_T"] * 1e3 * e1 * np.interp(x - 15.025, x, s[0], left=0, right=0); m = (x > 3) & (x < 32); u = rr["use"]
    sm = np.convolve(np.where(u, res, 0), np.ones(5), "same") / np.maximum(np.convolve(u.astype(float), np.ones(5), "same"), 1)
    ax[k].plot(x[m], np.where(u, sm, np.nan)[m], color="k", lw=0.8, label="data - plain fit (5-bin mean)")
    ax[k].plot(x[m], cp[m], color="C1", lw=1.2, label="copy of the model spectrum at +15.0 kHz, e15 = %.3f" % e1)
    ax[k].axvline(w + 15.025, color="C0", ls=":", lw=1); ax[k].axhline(0, color="0.6", lw=0.6)
    ax[k].text(0.01, 0.8, "%s   w_j %.2f kHz (dotted: w_j + 15 kHz)" % (rr["label"], w), transform=ax[k].transAxes, fontsize=9)
    for lo, hi in IV:
        if hi > 3 and lo < 32:
            ax[k].axvspan(lo, hi, color="0.9", lw=0, zorder=0)
ax[0].legend(fontsize=8, loc="upper right"); ax[-1].set_xlabel("offset from drive frequency (kHz)"); fig.supylabel("signal (fW/Hz)")
fig.suptitle("#1, %s: residual of the delta-per-slice fit near w_j + 15 kHz and the predicted copy (grey: masked lines)" % TL, fontsize=10)
fig.tight_layout(); fig.savefig(os.path.join(OD, "look_residuals.png"), dpi=100); print("saved")


def comb(S, V):
    """S convolved with the measured central-peak shape of #4 at the same drive (3.35-Hz bins, line_vs_tone.json 'four'): carrier,
    lines at k*50 Hz (k = +-1..+-8), the rest spread evenly over +-0.4 kHz; negative entries set to 0, normalised"""
    o = min(json.load(open(os.path.join(FD.INP, "line_vs_tone.json")))["four"], key=lambda q: abs(q["V"] - V))
    K = [(0.0, o["carrier"])] + [(0.05 * int(k), v) for k, v in o["lines"].items()] + [(s_, o["rest"] / 9) for s_ in np.linspace(-0.4, 0.4, 9)]
    K = [(s_, max(v, 0.0)) for s_, v in K]; tot = sum(v for _, v in K)
    return sum(v / tot * np.interp(x - s_, x, S, left=0.0, right=0.0) for s_, v in K)


if __name__ == "__main__":
    print("\n50 Hz comb kernel (convolution with the #4 central peak at the same drive), saved spectra:")
    cs = [(comb(s[0], R[j]["V"]), s[1], s[2]) for j, s in zip(fit, sims)]
    Ac, Lc, _ = T.profile(p, sub, cs); out["comb"] = [evaluate("plain + comb", dict(p, A_T=Ac), cs)]
    Acc, Lcc, ecc = D.cprofile(p, sub, cs); out["comb"].append(evaluate("copies (e15 %.4f) + comb" % ecc, dict(p, A_T=Acc), [D.cpy(s, ecc) for s in cs]))
    hs = []
    for j, s, c in zip(fit, sims, cs):
        w = W[round(R[j]["V"], 3)]; h = lambda y, c0: float(np.max(y[(np.abs(x - c0) < 1) & R[j]["use"]]))
        hs.append(dict(V=R[j]["V"], strong=h(c[0], w) / h(s[0], w), weak=h(c[0], -w) / h(s[0], -w)))
    print("peak height with / without the comb: strong %s   weak %s" % (" ".join("%.3f" % q["strong"] for q in hs), " ".join("%.3f" % q["weak"] for q in hs)))
    out["comb_heights"] = hs; json.dump(out, open(os.path.join(OD, "look.json"), "w"), indent=1, default=float)
