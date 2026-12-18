"""Curved higher lines (m*w_j) across a ladder, by stacking in the scaled coordinate u = x/w_j (handoff Sec. 5 Stage A, for #1, #4, #7).
Per row: bg-subtracted spectrum (sb_dk_fit.load70, 70 Hz bins), high-pass r = (y - running median over 2.9 kHz)/sigma, sigma = local
noise from neighbour differences (running median, 21 bins); fixed lines = bins with median r > 2.5 over the resolved rows (+-2 bins,
masked); w_j = tracked strong sideband of the main-text rows (kerr_v37 rowdata, wsat_kHz >= 2 kHz). A line that follows m*w_j lands at
u = m in every row and adds up; fixed lines spread out. usage: python harmonics.py 1 4 7 -> out_v1/harmonics_N.png, harmonics.json"""
import os, sys, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [os.path.join(HERE, "..", "sideband_dk"), os.path.join(HERE, "..")]
import sb_dk_fit as SB

rm = lambda y, k: np.array([np.median(y[max(0, i - k):i + k + 1]) for i in range(len(y))])
U = np.arange(-3.5, 3.5001, 0.01); OUT = os.path.join(HERE, "out_v1"); res = {}
for n in (sys.argv[1:] or ["1", "4", "7"]):
    LAB = [l for l in SB.LABELS if l.split()[0] == n][0]; x, sp, drives, fF, gt, excl = SB.load70(LAB); x = (x - fF) * 1e3; sp = np.asarray(sp) * 1e15
    _, db, bg, ids, tid, _, _ = [d for d in SB.KF.DATASETS if d[0] == LAB][0]; th_ts = SB.KF.cached(os.path.basename(db)[:-3], db, bg, ids, tid)[5]
    TL = "fridge %.1f-%.1f mK" % tuple(1e3 * t for t in SB.KF.temp_range_K(th_ts))
    rd = SB.rows_csv(LAB)[1]; W = {int(float(q["drive_uV"])): float(q["wsat_kHz"]) for q in rd if float(q["wsat_kHz"]) >= 2.0 and q.get("valid", "0") in ("1", "1.0", "True")}
    if len(W) < 4:
        W = {int(float(q["drive_uV"])): float(q["wsat_kHz"]) for q in rd if float(q["wsat_kHz"]) >= 2.0}
    if n in ("1", "3", "4", "6"):                                        # group A: 3.42 mV excluded (user rule)
        W.pop(3418, None)                                                  # excluded row (user rule)
    Rw = []
    for k, d in enumerate(drives):
        y = sp[k]; sg = rm(np.abs(np.diff(y, append=y[-1])), 10) / 0.6745 / np.sqrt(2); Rw.append((y - rm(y, 20)) / np.maximum(sg, 1e-6))
    Rw = np.array(Rw); res_rows = [k for k, d in enumerate(drives) if int(d) in W]
    fixed = rm(np.median(Rw[res_rows], 0), 0) > 2.5; fm = np.convolve(fixed, np.ones(5), "same") > 0
    Rm = np.where(fm[None, :] | (np.abs(x) < 0.7)[None, :], np.nan, Rw)
    stack, cnt = np.zeros_like(U), np.zeros_like(U)
    for k in res_rows:
        w = W[int(drives[k])]; v = np.interp(U * w, x, Rm[k], left=np.nan, right=np.nan); ok = np.isfinite(v); stack[ok] += v[ok]; cnt[ok] += 1
    prof = stack / np.maximum(cnt, 1); noise = np.nanstd(prof[(np.abs(np.abs(U) - 1.5) < 0.2) | (np.abs(np.abs(U) - 2.5) < 0.2)])
    pk = {m: float(np.nanmax(prof[np.abs(U - m) < 0.08])) for m in (-3, -2, -1, 1, 2, 3)}
    res[n] = dict(label=LAB, rows=[int(drives[k]) for k in res_rows], w=[W[int(drives[k])] for k in res_rows], peak=pk, off_noise=float(noise),
                  snr={m: v / noise for m, v in pk.items()}, profile=prof.tolist(), u=U.tolist())
    print("#%s %s: %d rows, w_j %.1f-%.1f kHz | stacked peak (in sigma of one row) at u: " % (n, LAB, len(res_rows), min(W.values()), max(W.values())) +
          "  ".join("%+d: %.2f (%.0fx off-noise)" % (m, v, v / noise) for m, v in pk.items()), flush=True)
    lv = np.log10(np.asarray(drives, float)); ed = np.r_[lv[0] - 0.04, (lv[1:] + lv[:-1]) / 2, lv[-1] + 0.04]
    fig, ax = plt.subplots(1, 3, figsize=(18, 6.2), gridspec_kw=dict(width_ratios=[2.2, 1.6, 1.2]))
    X = np.abs(x) < max(40, 3.3 * max(W.values())); xe = np.append(x[X] - 0.035, x[X][-1] + 0.035)
    a = ax[0]; pc = a.pcolormesh(xe, ed, np.clip(Rm[:, X], -3, 8), cmap="magma", vmin=-2, vmax=6, shading="flat")
    Wv = np.array([W.get(int(d), np.nan) for d in drives])
    for m, ls in ((2, "--"), (-2, "--"), (3, ":"), (-3, ":")):
        a.plot(m * Wv, lv, ls, color="c", lw=0.9)
    a.set(xlabel=r"$x = f - f_F$ (kHz)", ylabel=r"log$_{10}$(drive / $\mu$V)", title="#%s %s, %s: high-pass signal / noise (fixed lines masked)\ncyan: $\\pm2\\omega_j$ (dashed), $\\pm3\\omega_j$ (dotted)" % (n, LAB, TL))
    a.title.set_fontsize(9); fig.colorbar(pc, ax=a, pad=0.01, label="r (sigma)")
    a = ax[1]; M2 = np.full((len(res_rows), len(U)), np.nan)
    for i, k in enumerate(res_rows):
        M2[i] = np.interp(U * W[int(drives[k])], x, Rm[k], left=np.nan, right=np.nan)
    a.pcolormesh(np.append(U - 0.005, U[-1] + 0.005), np.arange(len(res_rows) + 1), np.clip(M2, -3, 8), cmap="magma", vmin=-2, vmax=6, shading="flat")
    a.set_yticks(np.arange(len(res_rows)) + 0.5); a.set_yticklabels(["%.2f" % (drives[k] / 1e3) for k in res_rows], fontsize=7)
    a.set(xlabel=r"$u = x/\omega_j$", ylabel="drive (mV)", title="resolved rows against the scaled offset"); a.title.set_fontsize(9)
    a = ax[2]; a.plot(U, prof, color="k", lw=0.8)
    for m in (-3, -2, -1, 1, 2, 3):
        a.axvline(m, color="C3" if m > 0 else "C0", lw=0.6, ls=":")
    a.set(xlabel=r"$u = x/\omega_j$", ylabel="mean r over rows (sigma)", ylim=(-1, max(3, 1.2 * np.nanmax(prof[np.abs(np.abs(U) - 2) < 0.3]))),
          title="stack: u = +-2: %.1f / %.1f (off-peak noise %.2f)" % (pk[2], pk[-2], noise)); a.title.set_fontsize(9)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "harmonics_%s.png" % n), dpi=100); plt.close(fig)
json.dump(res, open(os.path.join(OUT, "harmonics.json"), "w"), indent=1)
