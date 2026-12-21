"""Fast one-sided f0 jitter + a narrow (unjittered) sideband pair, absolute units. The undriven line (far floor removed) is the weight
W(D) of the mode at each instantaneous frequency f_q + D (f_q = its rising edge). Driven row: quiet detuning d0 = fF - f_q, u0 from the
measured w_j0. For each D the state at detuning d0 - D gives w_j, phi and sideband areas c cosh^2 phi, c sinh^2 phi (x W(D), same
temperature). Variants: "fast" (u fixed at u0: jitter faster than the amplitude response), "slow" (u follows at fixed force).
Model = N + Q * narrow pair at +-w_j0 + s * jittered part, fitted on the upper side (f > fF; the lower side has an extra background):
(a) s = 1, N and Q fitted: parameter-free shoulder; (b) s, Q, N free: h = s + q (weight / undriven weight), q_t = q / h (share of time
without jitter). Usage: python sb1_qjitter.py [N] [g1] (default 1). Writes sbN_qjitter.png, sbN_qjitter_w.png, sbN_qjitter.json.
g1: one core width for all rows (Lorentzian + step, strong sideband, from sb1_local.py N g1) -> sbNg_qjitter*."""
import os, sys, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sb_dk_fit as SB
N = ([a for a in sys.argv[1:] if a.isdigit()] or ["1"])[0]; LAB = [l for l in SB.LABELS if l.split()[0] == N][0]
G1 = "g1" in sys.argv; TAG = "sb%s%s" % (N, "g" if G1 else "")
x, spec, drives, fF, gt, excl = SB.load70(LAB)
_, db, bg, ids, tid, _, _ = [d for d in SB.KF.DATASETS if d[0] == LAB][0]
x_th, y_th = SB.bin70(*[np.asarray(v) for v in SB.KF.cached(os.path.basename(db)[:-3], db, bg, ids, tid)[3:5]])
f0 = SB.rows_csv(LAB)[0]["f0"]; df = (x - fF) * 1e3; dF = (fF - f0) * 1e3; far = np.abs(df + dF) > 90
OK = np.abs(np.abs(df) - 15.05) > 0.5                                               # fixed +-15 kHz line (#1) and excl_kHz lines
for a_, b_ in excl:
    OK &= ~((df > a_ - 0.3) & (df < b_ + 0.3))
du = (x_th - f0) * 1e3; Su = y_th * 1e15; Su = Su - np.nanmedian(Su[np.abs(du) > 90])
sm = np.convolve(Su, np.ones(7) / 7, "same"); i0 = np.argmax(np.where((du > -3) & (du < 6), sm, -np.inf))
fe = du[np.where((du < du[i0]) & (sm < 0.5 * sm[i0]))[0][-1]]                     # half-rise point of the edge = quiet frequency f_q
bw, B = np.median(np.diff(du)) * 1e3, (SB.SUMW if N == "1" else None) or 80       # Hz; B: weight range (kHz), +-40 for #1 in filter mode
k = (du > fe - 1) & (du < B) & np.isfinite(Su); D, Wd = du[k] - fe, Su[k] * bw       # excursion D (kHz) and weight there (fW)
Wu = float(np.sum(Su[(du > -B) & (du < B)]) * bw)
L = lambda z, G: G / np.pi / (z * z + G * G) / 1e3                                  # Lorentzian per Hz, z and G in kHz
print("#%s undriven: edge f_q - f0 %+.2f kHz, tone at f_q %+.2f kHz, total weight %.0f fW" % (N, fe, dF - fe, Wu))


def state(u0, d0, G, Dv, slow):
    d = d0 - Dv
    if slow:
        F2, us, prev = u0 * ((u0 - d0) ** 2 + G * G), [], u0
        for dk in d:
            r = np.roots([1, -2 * dk, dk * dk + G * G, -F2]); r = r[(abs(r.imag) < 1e-9) & (r.real > 0)].real
            prev = r[np.argmin(abs(r - prev))]; us.append(prev)
        u = np.array(us)
    else:
        u = np.full_like(d, u0)
    wj = np.sqrt((u - d) * (3 * u - d)); e4 = (3 * u - d) / (u - d); ph = np.log(e4) / 4; c = np.cosh(2 * ph)
    return wj, c * np.cosh(ph) ** 2, c * np.sinh(ph) ** 2


J = json.load(open(os.path.join(SB.HERE, "sb%s_local.json" % N)))["rows"]
GQ = json.load(open(os.path.join(SB.HERE, "sb%sg_local.json" % N)))["gx"]["GLc"] if G1 else None
WIN = ((1, 1.6), (1.5, 3), (3, 6), (6, 10), (10, 20), (20, 40), (-1.6, -1))
out = []
for r in J:
    kk = int(np.argmin(np.abs(drives - r["V"] * 1e3))); y = spec[kk] * 1e15; y = y - np.nanmedian(y[far])
    G = GQ or r["up"]["fits"]["LS"]["p"]["G"]; pk =lambda c_: df[np.argmax(np.where((np.abs(df - c_) < 1.2) & OK, y, -np.inf))]
    w0 = 0.5 * (pk(r["w0"]) - pk(-r["w0"])); d0 = dF - fe; u0 = (2 * d0 + np.sqrt(d0 * d0 + 3 * w0 * w0)) / 3
    m = (((df > w0 - 3) & (df < (min(w0 + 40, B) if SB.SUMW else w0 + 40))) | ((df < -w0 + 1.5) & (df > -w0 - 12))) & (np.abs(df) > 0.4) & OK   # #1 filter mode: <= 40 kHz
    mu = m & (df > 0); wt = 1 / (np.abs(y) + 0.5); xo, xw = df - w0, -(df + w0)
    wq, Aq, Bq = state(u0, d0, G, np.zeros(1), False); Pq = Aq[0] * L(df - wq[0], G) + Bq[0] * L(df + wq[0], G)
    rms = lambda md: float(np.sqrt(np.mean(((y - md) * wt)[mu] ** 2)))
    lv = lambda f_, x_, a_, b_: float(np.mean(f_[(x_ > a_) & (x_ < b_) & m]))
    o = dict(V=r["V"], w0=w0, d0=d0, u0=u0, G=G)
    for v in ("fast", "slow"):
        wj, Ap, Am = state(u0, d0, G, D, v == "slow")
        Pj = (Wd[None, :] * (Ap[None, :] * L(df[:, None] - wj[None, :], G) + Am[None, :] * L(df[:, None] + wj[None, :], G))).sum(1)
        p1 = np.linalg.lstsq(np.c_[np.ones(mu.sum()), Pq[mu]] * wt[mu, None], (y - Pj)[mu] * wt[mu], rcond=None)[0]
        p2 = np.linalg.lstsq(np.c_[np.ones(mu.sum()), Pq[mu], Pj[mu]] * wt[mu, None], y[mu] * wt[mu], rcond=None)[0]
        mod1, mod2 = p1[0] + p1[1] * Pq + Pj, p2[0] + p2[1] * Pq + p2[2] * Pj
        s, q = p2[2], p2[1] / Wu
        o[v] = dict(q1=p1[1] / Wu, N1=p1[0], rms1=rms(mod1), s=s, q=q, h=s + q, qt=q / (s + q), rms2=rms(mod2),
                    win={"%g..%g" % ab: (lv(y, xo, *ab), lv(mod1, xo, *ab)) for ab in WIN},
                    weak={"%g..%g" % ab: (lv(y, xw, *ab), lv(mod1, xw, *ab)) for ab in ((1, 3), (3, 10))})
        o["_" + v] = (mod1, Pj, p1[0] + p1[1] * Pq)
    o["_y"] = y; out.append(o); f_, s_ = o["fast"], o["slow"]
    print("%.2f mV w0 %5.2f u0 %5.2f | s=1: q %.2f rms fast %.3f slow %.3f | free: fast s %.2f q %.2f h %.2f q_t %.2f rms %.3f; slow s %.2f q %.2f rms %.3f | "
          "data/fast/slow %s | weak 1..3 %.2f/%.2f/%.2f" % (
              r["V"], w0, u0, f_["q1"], f_["rms1"], s_["rms1"], f_["s"], f_["q"], f_["h"], f_["qt"], f_["rms2"], s_["s"], s_["q"], s_["rms2"],
              " ".join("%s %.1f/%.1f/%.1f" % (kw, f_["win"][kw][0], f_["win"][kw][1], s_["win"][kw][1]) for kw in ("1..1.6", "3..6", "10..20", "-1.6..-1")),
              f_["weak"]["1..3"][0], f_["weak"]["1..3"][1], s_["weak"]["1..3"][1]))
sel = [o for o in out if round(o["V"], 2) in (0.8, 1.65, 2.85, 4.92)]
fig, ax = plt.subplots(2, 2, figsize=(10, 7.4), sharey=True); ax = ax.ravel()
for a, o in zip(ax, sel):
    y = o["_y"]; mod, Pj, Pq = o["_fast"]; mm = (df > -25) & (df < 45) & (np.abs(df) > 0.4) & OK
    nan = lambda v: np.where(mm, v, np.nan); cut = (df > -25) & (df < 45)
    a.plot(df[cut], nan(y)[cut], color="0.55", lw=0.6, label="data")
    a.plot(df[cut], nan(mod)[cut], color="C3", lw=1.1, label="fast jitter + narrow pair (s = 1)")
    a.plot(df[cut], nan(o["_slow"][0])[cut], color="C2", lw=0.9, ls="--", label="slow jitter + narrow pair (s = 1)")
    a.plot(df[cut], nan(Pj)[cut], color="C1", lw=0.8, label="fast jittered part")
    a.plot(df[cut], nan(Pq)[cut], color="C0", lw=0.8, label="narrow pair + N")
    a.axvspan(-25, 0, color="0.93", zorder=0)
    a.set(yscale="log", ylim=(0.2 if N == "1" else 0.05, 300), xlabel=r"$f-f_F$ (kHz)", title="#%s %.2f mV, %s" % (N, o["V"], SB.TMK[N]))
ax[0].set_ylabel("PSD (fW/Hz)"); ax[2].set_ylabel("PSD (fW/Hz)"); ax[0].legend(fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(SB.HERE, "%s_qjitter.png" % TAG), dpi=120); plt.close(fig)
V = np.array([o["V"] for o in out]); g = lambda v, kk: np.array([o[v][kk] for o in out])
fig, a = plt.subplots(figsize=(5.2, 3.6))
if N == "1":
    a.axhspan(0, 0.1, color="0.9", zorder=0); a.text(0.6, 0.03, "undriven line: at most 0.05-0.1 without jitter", fontsize=7, color="0.4")
for kk, c, nm in (("h", "k", "$h=s+q$: weight / undriven"), ("s", "C1", "$s$: jittered (shoulder)"), ("q", "C0", "$q$: narrow pair"),
                  ("qt", "C3", "$q_t=q/h$: share of time without jitter")):
    a.plot(V, g("fast", kk), "o-", color=c, ms=4, lw=1, label=nm)
a.plot(V, g("slow", "h"), "k--", lw=0.8, label="$h$, slow limit")
a.set(xscale="log", xlabel="drive (mV)", ylabel="fraction of the undriven weight", ylim=(0, max(1.45, 1.1 * np.nanmax(g("fast", "h")))),
      title="#%s, fast limit, fit on the upper side, %s" % (N, SB.TMK[N]))
a.set_xticks([0.5, 1, 2, 5]); a.set_xticklabels(["0.5", "1", "2", "5"]); a.legend(fontsize=6.5, ncol=2, loc="center", bbox_to_anchor=(0.5, 0.42))
fig.tight_layout(); fig.savefig(os.path.join(SB.HERE, "%s_qjitter_w.png" % TAG), dpi=120); plt.close(fig)
json.dump(dict(fe=fe, Wu=Wu, rows=[{k_: v_ for k_, v_ in o.items() if not k_.startswith("_")} for o in out]),
          open(os.path.join(SB.HERE, "%s_qjitter.json" % TAG), "w"), indent=1, default=float)
