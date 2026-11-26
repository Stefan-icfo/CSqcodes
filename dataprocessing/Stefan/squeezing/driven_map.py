"""Driven softening: upward drive-frequency sweeps of the demodulated response against sensor gate (ch06),
one ladder per drive level, as red 2D maps with the tracked foldover peak."""
import os, re, sys, json, sqlite3, datetime, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt, qcodes as qc
from matplotlib.colors import LogNorm
import foldover_fit as F
from kerr_fit import temp_range_K

R = r"D:\databases CD12_B5_F4"
HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, "cache")
# group: (db, [(first, last), ...] one per drive level, peak smoothing in bins -- below the linewidth, so the
# peak height is not cut: group B's line (HWHM ~140 Hz) is narrower than one 250 Hz bin)
GROUPS = {
    "v8_grpB":   ("v8", [(995, 1034), (954, 993), (913, 952), (773, 812), (732, 771), (691, 730), (650, 689)], 1),
    "v8_grpC":   ("v8", [(1263, 1292), (1246, 1260)], 3),
    "v7_grpA":   ("v7", [(15, 44)], 1),
    "v8_g2-3.735": ("v8", [(173, 202), (142, 171)], 1),
    "v7_g1-1.7": ("v7", [(429, 470), (472, 513), (515, 556), (558, 585)], 1),
}
# left out: v8 814-852 (frequency axis not the drive frequency), v8 857-896 (window 151.20-151.30 misses the mode)


def ladder(ver, r0, r1):
    """per run: sensor gate, drive, and the background-subtracted |response| (raw, unsmoothed) with its noise"""
    f = os.path.join(CACHE, "drvraw_%s_%d_%d.npz" % (ver, r0, r1))
    if os.path.exists(f):
        z = np.load(f)
        return {k: z[k] for k in z.files}
    qc.initialise_or_create_database_at(os.path.join(R, "CD12_B5_F4%s.db" % ver))
    V, amp, noise, fs, rs = [], [], [], [], []
    for rid in range(r0, r1 + 1):
        try:
            d = F.load_drive(rid)
        except Exception:
            d = None
        m = d and re.search(r"sitpos_\s*([\d.]+)mV", qc.load_by_id(rid).exp_name)
        if not m:
            continue
        p = F.peak(d, smooth=1)
        V.append(float(m.group(1))); amp.append(d["amp"]); noise.append(p[1] / p[4]); fs.append(p[2]); rs.append(p[3])
    n = max(map(len, fs))      # an aborted run is shorter: pad with NaN rather than cut the whole ladder
    pad = lambda a: np.r_[a, np.full(n - len(a), np.nan)]
    out = dict(V=np.array(V), amp=np.array(amp), noise=np.array(noise),
               f=np.array([pad(x) for x in fs]), r=np.array([pad(x) for x in rs]))
    os.makedirs(CACHE, exist_ok=True)
    np.savez_compressed(f, **out)
    return out


def top(V, y):
    """sensor-peak top = transduction zero: the point with the deepest dip below the lower of its two flanking maxima"""
    o = np.argsort(V); V, y = V[o], np.convolve(y[o], [0.25, 0.5, 0.25], "same")
    lm, rm = np.maximum.accumulate(y), np.maximum.accumulate(y[::-1])[::-1]
    i = 1 + int(np.argmax(np.minimum(lm[:-2], rm[2:]) / np.maximum(y[1:-1], 1e-12)))
    a, b, c = y[i - 1:i + 2]
    d = a - 2 * b + c
    return V[i] + (0.5 * (a - c) / d if d > 0 else 0.0) * (V[i + 1] - V[i - 1]) / 2


def peaks(d, smooth):
    """foldover peak per run: where the upper branch collapses, i.e. the steepest drop between the response maximum and
    its fall below 30 % of it (a saturated readout turns the branch into a plateau whose maximum sits before the
    collapse); V_pk = the maximum, SNR from it"""
    k = np.ones(smooth) / smooth
    rs = np.array([np.convolve(np.nan_to_num(r), k, "same") for r in d["r"]])
    i = np.nanargmax(rs, 1); j = np.arange(len(i))
    c = i.copy()
    for n, (row, m) in enumerate(zip(rs, i)):
        e = m
        while e + 1 < len(row) and row[e + 1] > 0.3 * row[m]:
            e += 1
        c[n] = m + int(np.argmin(np.diff(row[m:e + 3]))) if e + 3 <= len(row) else m
    edge = (i < 2) | (c > np.isfinite(d["f"]).sum(1) - 3)          # at the window edge: not a foldover peak
    return d["f"][j, c], rs[j, i], np.where(edge, 0, rs[j, i] / d["noise"])


def load(name):
    ver, lads, sm = GROUPS[name]
    out = []
    for rr in lads:
        d = ladder(ver, *rr)
        d["fpk"], d["Rpk"], d["snr"] = peaks(d, sm)
        out.append((rr, d))
    return ver, out


def plot_group(name, show_top=True):
    ver, L = load(name)
    con = sqlite3.connect("file:%s?mode=ro" % os.path.join(R, "CD12_B5_F4%s.db" % ver).replace("\\", "/"), uri=True)
    ts = lambda rid: con.execute("select run_timestamp from runs where run_id=?", (rid,)).fetchone()[0]
    ins = json.loads(con.execute("select snapshot from runs where run_id=?", (L[0][0][0],)).fetchone()[0])["station"]["instruments"]
    sm_ = ins[next(k for k in ins if "dac" in k.lower())]["submodules"]
    g = [sm_["ch%02d" % i]["parameters"]["dc_constant_V"]["value"] for i in range(1, 8)]
    nc = min(len(L), 4); nr = int(np.ceil(len(L) / nc))
    fig, ax = plt.subplots(nr, nc, figsize=(max(5.0 * nc, 9.0), 4.1 * nr + 0.7), squeeze=False)
    t0, t1 = min(ts(rr[0]) for rr, d in L), max(ts(rr[1]) for rr, d in L)
    for a, ((r0, r1), d) in zip(ax.flat, L):
        o = np.argsort(d["V"]); V, r, f = d["V"][o], d["r"][o] * 1e6, d["f"][o] / 1e6
        dV = np.median(np.diff(V)) if len(V) > 1 else 0.1
        lo = max(np.nanpercentile(r, 20), 1e-3)
        im = a.imshow(np.clip(r, lo, None), aspect="auto", origin="lower", interpolation="nearest", cmap="Reds",
                      norm=LogNorm(lo, np.nanmax(r)), extent=[np.nanmin(f), np.nanmax(f), V[0] - dV / 2, V[-1] + dV / 2])
        ok = (d["snr"][o] > 8) & show_top
        a.plot(d["fpk"][o][ok] / 1e6, V[ok], ".", color="k", ms=2.5)
        vt = top(d["V"], np.where(d["snr"] > 8, d["Rpk"], 0)) if show_top else np.nan
        if np.isfinite(vt):
            a.axhline(vt, color="0.4", ls="--", lw=0.8)
        a.set(xlabel="drive frequency (MHz)", ylabel="V_ch06 (mV)")
        a.set_title("%s runs %d-%d, %.3g mV drive, %s%s" % (ver, r0, r1, np.median(d["amp"]),
                    datetime.datetime.fromtimestamp(ts(r0)).strftime("%m-%d %H:%M"),
                    ("\nsensor peak (dashed) %.2f mV" % vt) if np.isfinite(vt) else ""), fontsize=8.5)
        plt.colorbar(im, ax=a, label="|V_r| (uV)")
    for a in ax.flat[len(L):]:
        a.set_visible(False)
    (Tlo, Thi), (Tlo1, Thi1) = temp_range_K(t0), temp_range_K(t1)
    fig.suptitle("driven softening, %s: upward sweeps vs sensor gate (black: foldover peak)\nT = %.0f-%.0f mK   %s"
                 % (name, min(Tlo, Tlo1) * 1e3, max(Thi, Thi1) * 1e3,
                    datetime.datetime.fromtimestamp(t0).strftime("%Y-%m-%d")))
    fig.text(0.5, 0.005, "gates: " + ", ".join("ch%02d = %s" % (i + 1, "swept" if i == 5 else "%.4g V" % v)
                                              for i, v in enumerate(g) if v is not None), ha="center", fontsize=10)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(os.path.join(HERE, "figs", "drivensoft_%s.png" % name), dpi=130); plt.close(fig)
    print(name, [(rr, len(d["V"]), "%.3g mV" % np.median(d["amp"])) for rr, d in L])

if __name__ == "__main__":
    for g in (sys.argv[1:] or GROUPS):
        plot_group(g, show_top=g != "v7_g1-1.7")
