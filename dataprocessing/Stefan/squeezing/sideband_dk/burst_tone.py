"""#1 slow f0 noise within a run (0.7-97 s) from the bursts: at fixed drive in the strong-drive Duffing regime an f0 shift leaves w_j almost
unchanged but moves the tone power (n_d) and R. Per drive: scatter of 10-burst blocks (~7 s) of tone power, window sums and R against the
white-noise expectation; Duffing sensitivities at the best single detuning of sideband_1_win -> bound on slow f0 noise.
usage: python burst_tone.py -> burst_tone.png, burst_tone.json"""
import os, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import burst_view as BV
DB = json.load(open(os.path.join(BV.HERE, "win_1.json")))["db"]; NB = 10
u_of = lambda w, d: (2 * d + np.sqrt(d ** 2 + 3 * w ** 2)) / 3
lnR = lambda u, d: 2 * np.log(1 / np.tanh(np.log((3 * u - d) / (u - d)) / 4))


def sens(w, d, e=0.05):
    """d ln n_d/df0, d ln R/df0 (1/kHz), d w_j/df0 at fixed drive: u (u - d)^2 = const"""
    u0 = u_of(w, d); C = u0 * (u0 - d) ** 2; o = []
    for dd in (d - e, d + e):
        r = np.roots([1, -2 * dd, dd ** 2, -C]); r = r[abs(r.imag) < 1e-9].real; u = r[np.argmin(abs(r - u0))]
        o.append((np.log(u), lnR(u, dd), np.sqrt((u - dd) * (3 * u - dd))))
    return [(b - a) / (2 * e) for a, b in zip(*o)]


def blk(y):
    return y[:len(y) // NB * NB].reshape(-1, NB).sum(1)


out = []
for drv in [int(round(r["V"] * 1e3)) for r in BV.W]:
    D = BV.bursts(drv); Pt, Ap, Am = D["Pt"], D["Ap"], D["Am"]
    wh = {k: np.std(np.diff(y / y.mean())) / np.sqrt(2) for k, y in (("t", Pt), ("p", Ap), ("m", Am))}   # burst-to-burst (white) rms
    lb = {"t": np.log(blk(Pt)), "p": np.log(blk(Ap)), "m": np.log(blk(Am))}; lb["R"] = lb["p"] - lb["m"]
    ex = {"t": wh["t"] / np.sqrt(NB), "p": wh["p"] / np.sqrt(NB), "m": wh["m"] / np.sqrt(NB)}; ex["R"] = np.hypot(ex["p"], ex["m"])
    sn, sR, sw = sens(D["w"], DB)
    o = dict(V=drv / 1e3, w=D["w"], sn=sn, sR=sR, sw=sw, **{"wh_" + k: v for k, v in wh.items()},
             **{"blk_" + k: float(np.std(v)) for k, v in lb.items()}, **{"ex_" + k: float(v) for k, v in ex.items()},
             r_tp=np.corrcoef(Pt, Ap)[0, 1], r_tm=np.corrcoef(Pt, Am)[0, 1], r_tR=np.corrcoef(Pt, Ap / Am)[0, 1],
             zt=((lb["t"] - lb["t"].mean()) / sn).tolist(), zR=((lb["R"] - lb["R"].mean()) / sR).tolist())
    o["f0_t"] = o["blk_t"] / sn; o["f0_R"] = o["blk_R"] / abs(sR); out.append(o)
    print("%.2f mV w %.2f | sens: dln n_d %.3f, dlnR %+.3f /kHz, dw_j %+.3f | 7-s blocks: tone %.1f%% (white %.1f), strong %.1f (%.1f), weak %.1f (%.1f), "
          "R %.1f (%.1f) | f0 bound: tone %.0f Hz, R %.0f Hz | burst corr. tone-strong %+.2f, tone-weak %+.2f, tone-R %+.2f" % (
              o["V"], o["w"], sn, sR, sw, 100 * o["blk_t"], 100 * ex["t"], 100 * o["blk_p"], 100 * ex["p"], 100 * o["blk_m"], 100 * ex["m"],
              100 * o["blk_R"], 100 * ex["R"], 1e3 * o["f0_t"], 1e3 * o["f0_R"], o["r_tp"], o["r_tm"], o["r_tR"]), flush=True)
zt, zR = np.concatenate([o["zt"] for o in out]), np.concatenate([o["zR"] for o in out]); sl = np.polyfit(zt, zR, 1)[0]
print("pooled 7-s blocks: f0 implied by R vs by tone power: slope %.2f (f0 noise 1, gain/drive drift 0), r %.2f, n %d" % (sl, np.corrcoef(zt, zR)[0, 1], len(zt)))
json.dump(dict(db=DB, nb=NB, slope=sl, rows=out), open(os.path.join(BV.HERE, "burst_tone.json"), "w"), indent=1, default=float)

V = [o["V"] for o in out]; fig, ax = plt.subplots(2, 2, figsize=(13, 9)); ax = ax.flat
for k, c, lab in (("t", "k", "tone power"), ("p", "C3", "strong window sum"), ("m", "C0", "weak window sum"), ("R", "C2", "$R$")):
    ax[0].plot(V, [100 * o["blk_" + k] for o in out], "o-", color=c, ms=4, label=lab)
    ax[0].plot(V, [100 * o["ex_" + k] for o in out], ":", color=c, lw=1)
ax[0].set(xscale="log", xlabel="drive (mV)", ylabel="rms of 7-s blocks (%)", title="slow variation within a run (dotted: from burst-to-burst noise)")
ax[0].legend(fontsize=8)
ax[1].plot(V, [1e3 * o["f0_t"] for o in out], "ko-", ms=4, label="from the tone power (all of its slow variation)")
ax[1].plot(V, [1e3 * o["f0_R"] for o in out], "o-", color="C2", ms=4, label="from $R$ (gain-free)")
ax[1].set(xscale="log", yscale="log", xlabel="drive (mV)", ylabel="slow f0 rms, upper bound (Hz)",
          title=r"implied slow f0 noise (Duffing at $\delta\omega$=%+.2f kHz)" % DB); ax[1].legend(fontsize=8)
for k, c, lab in (("r_tp", "C3", "tone vs strong"), ("r_tm", "C0", "tone vs weak"), ("r_tR", "C2", "tone vs $R$")):
    ax[2].plot(V, [o[k] for o in out], "o-", color=c, ms=4, label=lab)
ax[2].axhline(0, color="0.6", lw=0.8); ax[2].axhspan(-2 / np.sqrt(140), 2 / np.sqrt(140), color="0.85", lw=0, label="|r| < 2/sqrt(140)")
ax[2].set(xscale="log", xlabel="drive (mV)", ylabel="correlation per burst", title="correlation with the tone power, burst by burst"); ax[2].legend(fontsize=8)
ax[3].plot(1e3 * zt, 1e3 * zR, ".", color="0.3", ms=4)
xx = np.array([zt.min(), zt.max()]) * 1e3; ax[3].plot(xx, xx, "C3-", lw=1, label="f0 noise (slope 1)"); ax[3].axhline(0, color="C0", lw=1, label="gain or drive drift (slope 0)")
ax[3].set(xlabel="f0 shift implied by the tone power (Hz)", ylabel="f0 shift implied by $R$ (Hz)",
          title="7-s blocks, all drives: fitted slope %.2f" % sl); ax[3].legend(fontsize=8)
fig.suptitle("#1 (v2 951), fridge 34 mK: slow f0 noise within a run from the 140 bursts per slice (blocks of %d bursts)" % NB)
fig.tight_layout(); fig.savefig(os.path.join(BV.HERE, "burst_tone.png"), dpi=110); plt.close(fig)
