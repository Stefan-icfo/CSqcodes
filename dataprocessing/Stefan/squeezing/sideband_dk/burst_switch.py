"""#1 repeat ladder: switching inside a 9-min run. Maps of both sidebands per 10-burst block (7 s, outward axis); per block core power, tone power, strong centroid, strong outer shoulder
and R; blocks split into two states at the median core power; mean spectra of the two states. usage: python burst_switch.py 1124 1164
-> burst_switch.png"""
import sys, re, numpy as np, matplotlib, os
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import burst_view as BV
from burst_slices import metrics, center, XS
RID = [int(a) for a in sys.argv[1:]] or [1124, 1164]
fig, ax = plt.subplots(5, len(RID), figsize=(7 * len(RID), 16), squeeze=False, gridspec_kw=dict(height_ratios=[1, 1, 1.1, 0.8, 1.1]))
for j, rid in enumerate(RID):
    nm = BV.q("SELECT e.name FROM runs r JOIN experiments e ON r.exp_id=e.exp_id WHERE r.run_id=?", rid)[0][0]; V = int(re.search(r"drive(\d+)u", nm).group(1)) / 1e3
    fs, S = BV.load(rid); df = (fs - fs[np.argmax(S.mean(0))]) / 1e3
    Sg = S - BV.B; Sg -= np.median(Sg[:, (np.abs(df) > 90) & (np.abs(df) < 110)], 1)[:, None]; M = Sg.mean(0)
    ys = np.convolve(M, np.ones(5) / 5, "same"); w = center(M, df, float(df[df > 0.7][np.argmax(ys[df > 0.7])]))
    B = Sg[:len(Sg) // 10 * 10].reshape(-1, 10, len(df)).mean(1); m, up, lo = metrics(B, df, w); t = (np.arange(len(B)) + 0.5) * 10 * 0.77
    pt = B[:, np.abs(df) < 0.3].sum(1); hi = m["core"] > np.median(m["core"])
    te, xe = np.arange(len(B) + 1) * 10 * 0.77, np.r_[XS - 0.0352, XS[-1] + 0.0352]
    for i, (Y, nm) in enumerate(((up, "strong"), (lo, "weak"))):
        a = ax[i, j]; pc = a.pcolormesh(te, xe, Y.T, cmap="magma", vmin=0, vmax=np.percentile(Y, 99.5)); fig.colorbar(pc, cax=a.inset_axes([1.01, 0, 0.015, 1]), label="fW/Hz")
        a.set(xlabel="time in the run (s)", ylabel="outward from %.2f kHz (kHz)" % w, title="%s sideband per 10-burst block (7 s), %.2f mV, run %d" % (nm, V, rid))
    a = ax[2, j]
    for y, c, lab in ((m["core"], "k", "core power (both sidebands)"), (pt, "C1", "tone power"), (m["up_out"], "C0", "strong outer shoulder / core"),
                      (m["R"], "C3", "$R$ (cores)")):
        a.plot(t, y / y.mean(), color=c, lw=1, label=lab)
    a.set(xlabel="time in the run (s)", ylabel="per 10 bursts / run mean", title="#1 repeat ladder, %.2f mV (run %d, 540 s), fridge 34 mK" % (V, rid)); a.legend(fontsize=7)
    a = ax[3, j]; a.plot(t, 1e3 * (m["cen"] - m["cen"].mean()), color="C2", lw=1); a.set(xlabel="time in the run (s)", ylabel="strong centroid - mean (Hz)")
    a = ax[4, j]; A_, B_ = Sg[np.repeat(hi, 10)].mean(0), Sg[np.repeat(~hi, 10)].mean(0)
    for Y, c, lab in ((A_, "C3", "blocks with high core power"), (B_, "C0", "blocks with low core power")):
        u_ = np.interp(XS + w, df, Y); l_ = np.interp(-(XS + w), df, Y)
        a.plot(XS, u_, color=c, lw=1.3, label="strong, " + lab); a.plot(XS, 10 * l_, "--", color=c, lw=1, label=r"weak $\times10$, " + lab)
    a.set(xlabel=r"outward from the sideband centre $\omega_j$=%.2f kHz (kHz)" % w, ylabel="signal (fW/Hz)", title="mean spectra of the two states"); a.legend(fontsize=7)
    print("%.2f mV run %d: high/low core blocks %d/%d | core %.2f, tone %.2f, R %.2f, strong shoulder %.2f, centroid %+.0f Hz (low minus high)" % (
        V, rid, hi.sum(), (~hi).sum(), m["core"][~hi].mean() / m["core"][hi].mean(), pt[~hi].mean() / pt[hi].mean(), m["R"][~hi].mean() / m["R"][hi].mean(),
        m["up_out"][~hi].mean() / m["up_out"][hi].mean(), 1e3 * (m["cen"][~hi].mean() - m["cen"][hi].mean())))
fig.tight_layout(); fig.savefig(os.path.join(BV.HERE, "burst_switch.png"), dpi=110); plt.close(fig)
