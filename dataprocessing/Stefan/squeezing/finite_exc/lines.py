"""Fixed (drive-independent) narrow lines of #1, to be masked so that only the curved, drive-dependent sidebands are fitted.
Per row: narrow excess z = (y - running median over 21 bins)/sigma, y = P - N - floor, sigma = P/sqrt(1400). Candidate line = cluster of
adjacent bins with z > 4 in a row. Fixed line = an x position flagged in >= 3 rows whose strong-sideband positions w_j span > 0.5 kHz, and
not within 0.3 kHz of a sideband m*w_j (m = +-1, +-2, +-3) in most of those rows. Comb test: fraction of lines within 0.15 kHz of k*s.
usage: python lines.py -> out_v1/fixed_lines_1.json, fixed_lines_1.png"""
import os, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import fe_data as FD

x, rows, C = FD.data(None, with_bursts=False); bw = np.median(np.diff(x)); V = np.array([r["drive_uV"] for r in rows]) / 1e3
Y = np.array([r["P"] - r["N"] - r["floor"] for r in rows]); SIG = np.array([r["P"] for r in rows]) / np.sqrt(1400.0)
rm = lambda y, k=10: np.array([np.median(y[max(0, i - k):i + k + 1]) for i in range(len(y))])
Z = np.array([(y - rm(y)) / s for y, s in zip(Y, SIG)]); F = (Z > 4) & (np.abs(x) > 0.5)
# strong-sideband track (masking the lines found in a first pass)
first = np.where(F[V >= 1.0].sum(0) >= 3)[0]; mask1 = np.zeros_like(x, bool)
for i in first:
    mask1[max(0, i - 3):i + 4] = True
W = np.full(len(V), np.nan)
for k, (v, y) in enumerate(zip(V, Y)):
    if v >= 0.3:
        ys = np.convolve(y, np.ones(5) / 5, "same"); ok = (x > 0.7) & ~mask1 & (x < (2.5 if np.isnan(W[:k]).all() else np.nanmax(W[:k]) + 6))
        W[k] = x[ok][np.argmax(ys[ok])]
# cluster flagged bins (all rows) by x, then test fixed vs moving
cnt = F.sum(0); cand = np.where(cnt >= 3)[0]; groups = []
for i in cand:
    if groups and i - groups[-1][-1] <= 2:
        groups[-1].append(i)
    else:
        groups.append([i])
lines = []
for g in groups:
    rr = np.where(F[:, g].any(1))[0]; xc = float(np.average(x[g], weights=cnt[g]))
    w = W[rr]; near = np.array([np.nanmin([abs(xc - m * wj) for m in (1, -1, 2, -2, 3, -3)]) < 0.3 if np.isfinite(wj) else False for wj in w])
    span = np.nanmax(w) - np.nanmin(w) if np.isfinite(w).sum() >= 2 else 0.0
    fixed = len(rr) >= 3 and near.mean() < 0.5 and (span > 0.5 or (V[rr] < 0.3).mean() > 0.5)
    lines.append(dict(x=round(xc, 3), lo=float(x[g[0]] - bw / 2), hi=float(x[g[-1]] + bw / 2), n_rows=int(len(rr)), drive_min=float(V[rr].min()),
                      drive_max=float(V[rr].max()), zmax=float(Z[np.ix_(rr, g)].max()), near_sideband=float(near.mean()), fixed=bool(fixed)))
FL = [l for l in lines if l["fixed"]]
print("fixed lines (x kHz, rows, drive range mV, max z):")
for l in FL:
    print("  %+8.3f  %2d rows  %.3f-%.3f mV  z %.0f" % (l["x"], l["n_rows"], l["drive_min"], l["drive_max"], l["zmax"]))
print("moving (sideband-like) features dropped:", [(l["x"], l["n_rows"]) for l in lines if not l["fixed"]])
xs = np.array([abs(l["x"]) for l in FL if abs(l["x"]) > 3]); S_ = np.arange(6.0, 8.5, 0.005)
fr = [np.mean(np.abs(xs / s - np.round(xs / s)) * s < 0.15) for s in S_]; sb = float(S_[int(np.argmax(fr))])
print("comb test: best spacing %.3f kHz explains %.0f %% of %d lines with |x| > 3 kHz; 15 kHz: %.0f %%; 7.5 kHz: %.0f %%" % (
    sb, 100 * max(fr), len(xs), 100 * np.mean(np.abs(xs / 15 - np.round(xs / 15)) * 15 < 0.15), 100 * np.mean(np.abs(xs / 7.5 - np.round(xs / 7.5)) * 7.5 < 0.15)))
json.dump(dict(rule=__doc__.split("\n")[1:5], lines=lines, fixed=FL, comb_spacing=sb, W=W.tolist(), V=V.tolist(), pad_kHz=0.15),
          open(os.path.join(FD.OUT, "fixed_lines_1.json"), "w"), indent=1)

fig, ax = plt.subplots(2, 1, figsize=(14, 9), sharex=True, gridspec_kw=dict(height_ratios=[2, 1]))
a = ax[0]; lv = np.log10(V * 1e3)
for k in range(len(V)):
    j = np.where(F[k])[0]; a.plot(x[j], np.full(len(j), lv[k]), "|", color="0.4", ms=6)
for l in FL:
    a.axvspan(l["lo"] - 0.15, l["hi"] + 0.15, color="g", alpha=0.25, lw=0)
for m, ls in ((1, "-"), (-1, "-"), (2, "--"), (-2, "--"), (3, ":"), (-3, ":")):
    a.plot(m * W, lv, ls, color="C3" if m > 0 else "C0", lw=1)
a.set(ylabel=r"log$_{10}$(drive / $\mu$V)", title="#1: narrow excess > 4 sigma per row (ticks); green: fixed lines (masked); red/blue: curved sidebands $m\\,\\omega_j$ (track)")
a.title.set_fontsize(10)
a = ax[1]; a.plot(x, F[V >= 0.3].sum(0), color="k", lw=0.7); a.set(xlabel=r"$x = f - f_F$ (kHz)", ylabel="rows with a line (>= 0.3 mV)", xlim=(-62, 62))
for k in range(-8, 9):
    a.axvline(k * sb, color="C1", lw=0.6, ls=":")
a.text(0.01, 0.85, "orange dotted: multiples of %.3f kHz" % sb, transform=a.transAxes, fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(FD.OUT, "fixed_lines_1.png"), dpi=110); plt.close(fig)
