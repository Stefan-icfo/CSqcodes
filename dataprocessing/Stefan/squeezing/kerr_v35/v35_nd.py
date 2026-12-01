"""Memo v35: drive phonon number n_d of every row of every satellite ladder, under memo v34's assumption (mode at 200 mK, one
thermal calibration per gate group; workspace kerr_v34/).  n_d = P_tone/Area_th (nbar+1/2)/s with kerr_fit's tone estimator
(window max(10 gtone, 10 bins), at most 0.4 omega_j where satellites are fitted, thermal reference subtracted), where the tone
is measured: above 10x the noise and 10x the floor the lowest three rows show at the drive frequency (a residual that does not
grow with drive), and above 3x the thermal power in its own window.  Other rows: the Duffing steady state with the
ladder's own drive coupling, n[(Kn - dw)^2 + G^2] = alpha V^2, low-amplitude branch.  Writes nd_rows.csv, ridge_<label>.png
(heatmap on a drive axis, n_d on the right) and nd_vs_drive.png; prints the drive coupling per ladder."""
import os, sys, re, json, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, NullFormatter
os.environ["KERR_T200"] = "1"
W = os.path.dirname(os.path.abspath(__file__)); SQ = os.path.dirname(W); sys.path.insert(0, SQ)
import kerr_fit as K

V34 = K.HERE
CAL = json.load(open(os.path.join(V34, "cal_groups.json")))
STACK = json.load(open(os.path.join(SQ, "satfit_rows.json")))
SUM = pd.read_csv(os.path.join(V34, "kerr_summary.csv")).set_index("label")
COL = dict(A="#2a78d6", B="#1baf7a", C="#eb6834", D="#8a5cc2"); MK = "os^Dv"
fmt = FuncFormatter(lambda v, _: "%g" % v)
rows_out, res = [], {}
for d in K.DATASETS:
    lab, grp, opts = d[0], d[5], d[6]
    x, spec, drives, x_th, y_th, ts = K.cached(os.path.basename(d[1])[:-3], d[1], d[2], list(d[3]), d[4])
    p = os.path.join(V34, "rowdata", "rows_%s.csv" % lab.replace(" ", "_"))
    G, dw, f0, A, nb = [float(v) for v in re.findall(r"=([-0-9.e+]+)", open(p).readline())]
    rr = pd.read_csv(p, skiprows=1)
    x_th, y_th = K.thermal_override(lab, x_th, y_th)
    yth = (y_th[:len(x)] if len(y_th) >= len(x) else np.pad(y_th, (0, len(x) - len(y_th)), mode="edge")) * 1e15
    raw = spec
    fF, gt = K.find_tone(x, spec)
    if opts.get("notch_lines"):
        spec, yth = K.notch_fixed_lines(x, spec, yth, fF, **opts["notch_lines"])
    df, db = (x - fF) * 1e3, np.median(np.diff(x)) * 1e3
    wsat = dict(zip(rr.drive_uV.round(), rr.wsat_kHz))
    P, sg, Pt = np.zeros(len(drives)), np.zeros(len(drives)), np.zeros(len(drives))
    for k, v in enumerate(drives):
        w = max(10 * gt, 10 * db)
        w = max(min(w, 0.4 * wsat[round(v)]) if round(v) in wsat else w, 3 * db)
        z = spec[k] * 1e15 - yth; m = np.abs(df) <= w; off = (np.abs(df) > 5) & (np.abs(df) < 15)
        P[k], sg[k], Pt[k] = z[m].sum() * db * 1e3, np.std(z[off]) * np.sqrt(m.sum()) * db * 1e3, yth[m].sum() * db * 1e3
    s = CAL.get(lab, 1.0)
    ok = (P > 10 * np.maximum(sg, abs(np.median(P[:3])))) & (P > 3 * Pt)        # above 10x the floor of the lowest rows
    ok |= np.isin(drives.round(), rr.drive_uV[rr.valid == 1].round())          # rows with fitted satellites: the pipeline's n_d
    lowk = int(np.argmax(np.isin(drives.round(), rr.drive_uV[rr.valid == 1].round())))
    for k in range(lowk - 1, -1, -1):                                          # measured rows below must join the fitted block
        if not ok[k]:
            ok[:k] = False; break
    nd = P / A * (nb + 0.5) / s
    Kh = SUM.K_hz[lab] / 1e3
    u = np.array([rr.u_kHz[rr.drive_uV.round() == round(v)].iloc[0] if round(v) in wsat else Kh * n for v, n in zip(drives, nd)])
    alpha = nd * ((u - dw) ** 2 + G ** 2) / (drives / 1e3) ** 2
    fit = rr.set_index(rr.drive_uV.round())
    inK0 = np.array([round(v) in fit.index and fit.in_K_mean[round(v)] == 1 for v in drives])
    al, V2 = np.median(alpha[inK0]), (drives / 1e3) ** 2
    mod = np.array([min(t.real for t in np.roots([Kh ** 2, -2 * Kh * dw, dw ** 2 + G ** 2, -al * q]) if abs(t.imag) < 1e-9 * abs(t) and t.real > 0)
                    for q in V2])                                 # low-amplitude branch: smallest positive root
    trans = [mod[k] and nd[k] / mod[k] for k in range(len(drives)) if ok[k]][:3]
    first = int(np.argmax(ok))
    nd = np.where(ok, nd, mod)
    u = np.where(ok, u, Kh * nd)
    alpha = np.where(ok, alpha, al)
    chk = [nd[k] / fit.n_d[round(v)] for k, v in enumerate(drives) if round(v) in fit.index and fit.valid[round(v)] == 1]
    inK = np.array([round(v) in fit.index and fit.in_K_mean[round(v)] == 1 for v in drives])
    Tc = 500 * sum(K.temp_range_K(ts))
    fitted = np.isin(drives.round(), rr.drive_uV[rr.valid == 1].round())
    res[lab] = dict(grp=grp, V=drives / 1e3, nd=nd, ok=ok, alpha=alpha, inK=inK, fitted=fitted, f0=SUM.f0_MHz[lab], Tc=Tc, s=s)
    print("%-12s rows %2d, tone measured in %2d (from %.2f mV), measured/model at the lowest measured rows %s; n_d %.3g-%.3g; check against pipeline n_d %.3f (%.3f-%.3f); alpha(K rows) %.3g, measured rows 10-90%% %.3g-%.3g" % (
        lab, len(drives), ok.sum(), drives[first] / 1e3, " ".join("%.2f" % t for t in trans), nd.min(), nd.max(), np.median(chk), min(chk), max(chk),
        np.median(alpha[inK]), np.percentile(alpha[ok], 10), np.percentile(alpha[ok], 90)))
    for k in range(len(drives)):
        rows_out.append(dict(label=lab, group=grp, drive_mV=drives[k] / 1e3, P_tone_fW=P[k], sigma_fW=sg[k], measured=bool(ok[k]),
                             n_d=nd[k], u_kHz=u[k], alpha=alpha[k], in_K_mean=bool(inK[k])))

    # heatmap on a log drive axis, n_d on the right: frequency block-averaged to ~1200 columns as kerr_fit.plot_ridge
    Vm = drives / 1e3; o = np.argsort(Vm); ly = np.log10(Vm[o])
    z = raw[o] * 1e15; kk = max(1, z.shape[1] // 1200); n = z.shape[1] // kk * kk
    z = z[:, :n].reshape(z.shape[0], -1, kk).mean(2); xc = ((x - fF) * 1e3)[:n].reshape(-1, kk).mean(1)
    xe = np.r_[xc[0] - (xc[1] - xc[0]) / 2, (xc[1:] + xc[:-1]) / 2, xc[-1] + (xc[-1] - xc[-2]) / 2]
    dl = np.diff(ly); h = 1.5 * np.median(dl)                     # each row spans at most +-1.5 median spacings; wider gaps stay blank
    e, Z = [], []
    for i in range(len(ly)):
        lo_, hi_ = ly[i] - min(dl[i - 1] / 2 if i else h, h), ly[i] + min(dl[i] / 2 if i < len(dl) else h, h)
        if e and lo_ > e[-1] + 1e-9:
            Z.append(np.full(z.shape[1], np.nan)); e.append(lo_)
        e = e or [lo_]; Z.append(z[i]); e.append(hi_)
    e, Z = np.array(e), np.ma.masked_invalid(np.array(Z))
    fig, ax = plt.subplots(figsize=(12, 8))
    ax.set_facecolor("0.85")
    im = ax.pcolormesh(xe, 10 ** e, Z, cmap="plasma", vmin=0, vmax=np.percentile(z, 99.5), shading="flat", rasterized=True)
    ax.set_yscale("log"); ax.yaxis.set_major_formatter(fmt); ax.yaxis.set_minor_formatter(NullFormatter())
    fig.colorbar(im, ax=ax, pad=0.09, extend="max").set_label("PSD (fW/Hz)")
    j = {round(v): k for k, v in enumerate(drives)}
    fr = rr[rr.wsat_kHz > 0]; y = fr.drive_uV.values / 1e3
    lo, hi, one = (fr.I_minus_fW > 0).values, (fr.I_plus_fW > 0).values, (fr.n_sidebands == 1).values
    ax.plot(-fr.wsat_kHz[lo], y[lo], ".", ms=5, color="cyan", label=r"fitted $-\omega_j$")
    ax.plot(fr.wsat_kHz[hi], y[hi], ".", ms=5, color="lime", label=r"fitted $+\omega_j$")
    if one.any():
        ax.plot(np.where(fr.I_plus_fW > 0, fr.wsat_kHz, -fr.wsat_kHz)[one], y[one], "o", ms=9, mfc="none", mec="white", mew=.8, label="one-sided fit")
    st = STACK.get(lab) or {}
    for i, dv in enumerate(sorted(st.get("band") or [])):
        ax.plot([xe[0], xe[0] + 0.05 * (xe[-1] - xe[0])], [dv / 1e3] * 2, "-", color="w", lw=2, alpha=0.9,
                label="rows averaged, right panel (%d)" % len(st["band"]) if not i else None)
    if st.get("row"):
        ax.axhline(st["row"] / 1e3, color="w", lw=1.1, alpha=0.9, ls="--", label="single row, left panel (%.0f uV)" % st["row"])
    if first > 0:
        ax.axhline(np.sqrt(Vm[first - 1] * Vm[first]), color="0.8", lw=1, ls=":", label="below: tone not resolved, $n_d$ from the drive coupling")
    ax.set(xlabel="f - fF (kHz)", ylabel="drive at the instrument (mV)", ylim=(10 ** e[0], 10 ** e[-1]),
           title="%s  heatmap + tracked satellites  (%d of %d rows fitted)\n$n_d$ at 200 mK assumed (cryostat %.0f mK), %s" % (
               lab, len(rr), len(drives), Tc, "group A on #1's calibration" if grp == "A" else "group C on #9's calibration" if grp == "C" else "own reference"))
    ax.legend(loc="lower right", fontsize=9, framealpha=.6)
    a2 = ax.twinx(); a2.set_yscale("log"); a2.set_ylim(ax.get_ylim()); a2.yaxis.set_minor_formatter(NullFormatter())
    ln = np.log10(np.maximum.accumulate(nd[o]))                    # n_d(V), monotonic in V
    tk = [t for d in range(-4, 4) for t in (10.0 ** d, 3 * 10.0 ** d) if nd.min() <= t <= nd.max()]
    a2.set_yticks(10 ** np.interp(np.log10(tk), ln, ly)); a2.set_yticklabels(["%g" % t for t in tk])
    a2.set_ylabel("drive phonon number $n_d$ (from the drive at that row)")
    fig.tight_layout(); fig.savefig(os.path.join(W, "ridge_%s.png" % lab.replace(" ", "_")), dpi=140); plt.close(fig)
pd.DataFrame(rows_out).to_csv(os.path.join(W, "nd_rows.csv"), index=False)

# n_d against drive for all ladders, and the drive coupling alpha = n_d[(u-dw)^2+G^2]/V^2 (same force per volt => same alpha)
ga = {g: np.median([np.median(r["alpha"][r["inK"]]) for r in res.values() if r["grp"] == g]) for g in "ABCD"}
med = np.median(list(ga.values()))
fig, ax = plt.subplots(1, 2, figsize=(15, 5.6))
for lab, r in res.items():
    g = r["grp"]; jj = [l for l in res if res[l]["grp"] == g].index(lab); kw = dict(color=COL[g], marker=MK[jj % 5], mec="white", mew=0.6)
    ax[0].loglog(r["V"], r["nd"], "-", color=COL[g], lw=0.8, alpha=0.6)
    ax[0].loglog(r["V"][r["ok"]], r["nd"][r["ok"]], ls="none", ms=6, label="#%s (%s, %.1f MHz)" % (lab.split()[0], g, r["f0"]), **kw)
    ax[1].loglog(r["V"][r["fitted"]], r["alpha"][r["fitted"]], ls="none", ms=6, **kw)
for a in ax:
    a.grid(True, which="major", color="0.9", lw=0.6); a.xaxis.set_major_formatter(fmt); a.yaxis.set_major_formatter(fmt)
ax[1].axhspan(med / 2, med * 2, color="0.9", zorder=0); ax[1].axhline(med, color="0.5", lw=0.8, ls="--")
ax[0].set(xlabel="drive at the instrument (mV)", ylabel="drive phonon number $n_d$",
          title="(a) $n_d$ against drive (points: tone measured; lines: all rows)")
ax[1].set(xlabel="drive at the instrument (mV)", ylabel=r"$\alpha=n_d[(u-\delta\omega)^2+\Gamma^2]/V^2$ (phonons kHz$^2$/mV$^2$)",
          title="(b) drive coupling, rows with fitted satellites; band: x2 about the median")
ax[0].legend(fontsize=8, ncol=2, loc="upper left")
fig.suptitle("Mode at 200 mK assumed in every dataset (cryostat 34-157 mK); group A on #1's calibration, C on #9's", fontsize=11)
fig.tight_layout(); fig.savefig(os.path.join(W, "nd_vs_drive.png"), dpi=130)
print("group alpha (rows that set K):", {g: round(v, 1) for g, v in ga.items()}, " median of groups %.1f" % med)
for lab, r in res.items():
    a_own = np.median(r["alpha"][r["inK"]]) * r["s"]
    print("  %-12s alpha %.3g (x%.2f of median); own reference alpha %.3g -> same alpha as the median needs that reference at %.0f mK (cryostat %.0f mK)" % (
        lab, np.median(r["alpha"][r["inK"]]), np.median(r["alpha"][r["inK"]]) / med, a_own, 200 * med / a_own, r["Tc"]))
