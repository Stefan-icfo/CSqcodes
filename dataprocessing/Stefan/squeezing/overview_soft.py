"""Per gate configuration, side by side on the sensor-peak axis V_rel = V - V_top: thermal softening (green), driven
softening (red; the foldover-peak track of every drive overlaid) and K from both, with the memo datasets at their sit
positions (satellites: squares, thermal lineshape: diamonds)."""
import os, csv, sys, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt, qcodes as qc
from matplotlib.colors import LogNorm
import driven_map as D, backbone_soft as B, v7_K
from kerr_fit import load_psd, CACHE as KCACHE

HERE = os.path.dirname(os.path.abspath(__file__))
SUM = {r["label"]: r for r in csv.DictReader(open(os.path.join(HERE, "kerr_summary.csv")))}
PTS = {r["tag"]: r for r in csv.DictReader(open(os.path.join(HERE, "rowdata", "thermal_points.csv")))}
CONF = [
    dict(key="A", title="group A (ch01 -1.88, ch02 -3, ch03-05 0.6 V): thermal v3 131-192 (4-5 Aug), driven v7 15-44 (10 Aug)",
         th=("softening_v3_132", 0.0335), drv="v7_grpA", bg=0, xl=((-90, 25), (-90, 110)), memo=["1 v2 951", "4 v4 152", "6 v5 66"]),
    dict(key="B", title="group B (ch01 1, ch02 0.3, ch03 -4.7, ch04-05 0.3 V): thermal v8 1975-2230 (16 Sep), driven v8 650-1034 (12-13 Sep)",
         th=("softening_v8_1976", 0.1395), drv="v8_grpB", bg=2, xl=((-40, 40), (-40, 140)), memo=["7 v8 1074"], pts=["B_v8_1156"], top_pts=822.15),
    dict(key="C", title="group C (ch01 0.3, ch02 -3.725, ch03-05 0.3 V): thermal v8 1489-1640 (15 Sep), driven v8 1246-1292 (14 Sep)",
         th=("softening_v8_1490", 0.1365), drv="v8_grpC", bg=0, xl=((-200, 100), (-200, 100)), tops={1: 872.34}, memo=["8 v8 1381", "9 v8 1708"]),
    dict(key="g2", title="ch02 -3.735 V (ch01, ch03-05 0.3 V): thermal runs 225, 253 (11 Sep), driven v8 142-202 (10-11 Sep)",
         strips=[("v8", 225, 255, 864.5), ("v8", 253, 255, 864.9)], top_pts=864.74, pts=["g2_v8_225", "g2_v8_253"],
         drv="v8_g2-3.735", bg=0, xl=((-60, 60), (-400, 1400))),
    dict(key="g1", title="ch01 -1.7 V (ch02 -3, ch03-05 0.6 V): thermal run 390, driven v7 429-585 and sweep 327 (14-15 Aug)",
         strips=[("v7", 390, 392, 962.9)], top_pts=v7_K.TOP_G1, drv="v7_g1-1.7", bg=2, top_all=v7_K.TOP_G1, xl=((-45, 75), (-200, 40))),
    dict(key="v7b", title="ch01 -1.92, ch02 -3, ch03-05 0.5 V: thermal v7 741-780 (27 Aug); no driven ladder",
         th=("softening_v7_742", 0.919)),
]


def memo_points(labels):
    out = []
    for lab in labels:
        z = np.load(os.path.join(KCACHE, "cb_%s.npz" % lab.replace(" ", "_")))
        r = SUM[lab]
        out.append(("#" + lab.split()[0], (float(z["sit"]) - float(z["peak"])) * 1e3, float(r["K_hz"]), float(r["K_unc_hz"]), float(r["K_th_hz"])))
    return out


def strip(ver, th, bg, dec=8):
    qc.initialise_or_create_database_at(os.path.join(D.R, "CD12_B5_F4%s.db" % ver))
    x, y, _ = load_psd(th); xb, yb, _ = load_psd(bg)
    n = min(len(y), len(yb)) // dec * dec
    z = (y[:n] - yb[:n]).reshape(-1, dec).mean(1) * 1e15
    return x[:n].reshape(-1, dec).mean(1), np.convolve(z, np.ones(15) / 15, "same")


def thermal_panel(a, c):
    if "th" in c:
        tag, T = c["th"]
        m = np.load(os.path.join(HERE, "cache", tag + "_map.npz"))
        top = B.thermal(tag, T)["top"]
        x, V, sm, f0, fref = m["x"], m["V"], m["sm"], m["f0"], float(m["fref"])
        dV = np.median(np.diff(V)); vmin = np.nanpercentile(sm[sm > 0], 30)
        im = a.imshow(np.clip(sm, vmin, None), aspect="auto", origin="lower", interpolation="nearest", cmap="Greens",
                      norm=LogNorm(vmin, np.nanmax(sm)),
                      extent=[(x[0] - fref) * 1e3, (x[-1] - fref) * 1e3, V[0] - top - dV / 2, V[-1] - top + dV / 2])
        a.plot((f0 - fref) * 1e3, V - top, ".", color="C3", ms=2.5)
        if bool(m["lsb"]):
            a.set_xlim((x[0] - fref) * 1e3, (float(m["xs"]) - fref) * 1e3 + 5)
        a.set_xlabel("f - %.4f MHz (kHz)" % fref)
        a.set_title("thermal softening (green; red: tracked mode)", fontsize=9)
        return (V[0] - top, V[-1] - top)
    sts = [(s, strip(*s[:3])) for s in c["strips"]]
    fref = np.mean([x[np.argmax(z)] for s, (x, z) in sts])
    vmax = max(np.nanmax(z) for s, (x, z) in sts); vmin = vmax * 3e-3
    for s, (x, z) in sts:
        vr = s[3] - c["top_pts"]
        a.imshow(np.clip(z, vmin, None)[None, :], aspect="auto", cmap="Greens", norm=LogNorm(vmin, vmax),
                 extent=[(x[0] - fref) * 1e3, (x[-1] - fref) * 1e3, vr - 0.04, vr + 0.04])
        a.text((x[0] - fref) * 1e3, vr + 0.06, " run %d" % s[1], fontsize=7)
    a.set_xlabel("f - %.4f MHz (kHz)" % fref)
    a.set_title("thermal: single spectra only (no ladder)", fontsize=9)
    vrs = [s[3] - c["top_pts"] for s in c["strips"]]
    return (min(vrs) - 0.1, max(vrs) + 0.1)


def driven_panel(a, c):
    if "drv" not in c:
        a.text(0.5, 0.5, "no driven ladder", ha="center", va="center", transform=a.transAxes)
        a.set_title("driven softening", fontsize=9)
        return None
    ver, L = D.load(c["drv"])
    tops = []
    for j, (rr, d) in enumerate(L):
        t = c.get("top_all") or c.get("tops", {}).get(j) or D.top(d["V"], np.where(d["snr"] > 8, d["Rpk"], 0))
        tops.append(t)
    amps = [np.median(d["amp"]) for rr, d in L]
    lo = int(np.argmin(amps)); ok = L[lo][1]["snr"] > 8
    fref = np.nanmedian(L[lo][1]["fpk"][ok]) if ok.sum() > 3 else np.nanmean(L[lo][1]["f"])
    (r0, r1), d = L[c["bg"]]
    o = np.argsort(d["V"]); V, r, f = d["V"][o] - tops[c["bg"]], d["r"][o] * 1e6, d["f"][o]
    dV = np.median(np.diff(V)); vmin = max(np.nanpercentile(r, 20), 1e-3)
    a.imshow(np.clip(r, vmin, None), aspect="auto", origin="lower", interpolation="nearest", cmap="Reds",
             norm=LogNorm(vmin, np.nanmax(r)), extent=[(np.nanmin(f) - fref) / 1e3, (np.nanmax(f) - fref) / 1e3, V[0] - dV / 2, V[-1] + dV / 2])
    cm = plt.cm.viridis(np.linspace(0, 0.9, len(L)))
    for (rr, dd), t, cc, amp in zip(L, tops, cm, amps):
        g = dd["snr"] > 8
        if c.get("top_all") is None and g.sum():
            oo = np.argsort(dd["V"][g])
            a.plot((dd["fpk"][g][oo] - fref) / 1e3, (dd["V"][g] - t)[oo], ".-", color=cc, ms=2.5, lw=0.7, label="%.3g mV" % amp)
    if c["key"] == "g1":
        r_, g = v7_K.g1()
        p = g["runs"][0]
        a.plot((p["fpk"] - fref) / 1e3, g["Vr"], "*", color="k", ms=10, label="16 mV sweep 327")
        a.axvline((r_["f0"] - fref) / 1e3, color="g", ls=":", lw=1, label="thermal f0 (390)")
    a.legend(fontsize=6, loc="best", ncol=2)
    a.set_xlabel("drive f - %.4f MHz (kHz)" % (fref / 1e6))
    a.set_title("driven softening: %s %d-%d (map), foldover peak of each drive" % (ver, r0, r1), fontsize=9)
    return (V[0], V[-1])


def k_panel(a, c):
    vals = []
    if "th" in c:
        th = B.thermal(*c["th"])
        a.errorbar(th["K"], th["VrK"], xerr=th["dK"], fmt=".", color="C2", ms=4, elinewidth=0.5, label=r"$K_{th}$, thermal slices")
        vals += list(np.percentile(th["K"], [10, 90]))
    for tag in c.get("pts", []):
        P = PTS[tag]; vr = float(P["V_mV"]) - c["top_pts"]
        a.plot(float(P["K_th_Hz"]), vr, "D", mfc="none", color="C2", ms=7, label=r"$K_{th}$, run %s" % tag.split("_")[-1])
        vals.append(float(P["K_th_Hz"]))
    if c["key"] == "g1":
        r_, g = v7_K.g1()
        a.plot(r_["K_th"], g["Vr_th"], "D", mfc="none", color="C2", ms=7, label=r"$K_{th}$, run 390")
        a.plot([min(g["K"]), max(g["K"])], [g["Vr"]] * 2, "-", color="C3", lw=3, label="driven, 327 (single trace)")
        vals += [r_["K_th"], max(g["K"])]
    if c["key"] == "A":
        ga = v7_K.group_A(); ks = [o["K"] for o in ga]; vrs = [o["Vr"] for o in ga]
        a.add_patch(plt.Rectangle((min(ks), min(vrs)), max(ks) - min(ks), max(vrs) - min(vrs), color="C3", alpha=0.3,
                                  label="driven, 0.1 vs 0.506 mV (order of mag.)"))
        vals += [min(ks), max(ks)]
    if c["key"] == "B":
        th_, tops_, s_, vr_ref, f0ref, rows = B.group_B()
        for r in rows:
            a.errorbar(r["K"], r["Vr"], xerr=r["dK"], fmt="o", color="C3", mfc="C3" if r["core"] else "none", ms=5, capsize=2)
            vals.append(r["K"])
        a.plot([], [], "o", color="C3", label="driven backbone (open: lobe edge)")
    if c["key"] == "g2":
        for r in B.g2_points():
            a.plot(r["K5"], r["Vr"], "o", color="C3", ms=6)
            a.plot(r["K2d"], r["Vr"], "o", mfc="none", color="C3", ms=6)
            vals += [r["K5"], r["K2d"]]
        a.plot([], [], "o", color="C3", label="driven, 5 mV single trace")
        a.plot([], [], "o", mfc="none", color="C3", label=r"driven, 5$\to$10 mV, amp. $\propto$ drive")
    if c["key"] == "C":
        a.text(0.03, 0.04, "driven: not determined\n(ladder alignment, see text)", transform=a.transAxes, fontsize=8, color="C3")
    for lab, vr, K, dK, Kth in memo_points(c.get("memo", [])):
        a.errorbar(K, vr, xerr=dK, fmt="s", color="k", ms=6, capsize=2)
        a.plot(Kth, vr, "D", color="k", mfc="none", ms=6)
        a.annotate(lab, (K, vr), textcoords="offset points", xytext=(4, 4), fontsize=8)
        vals += [K, Kth]
    if c.get("memo"):
        a.plot([], [], "s", color="k", label="memo: satellites"); a.plot([], [], "D", mfc="none", color="k", label=r"memo: $K_{th}$")
    a.axvline(0, color="0.6", lw=0.6)
    if vals:
        lo, hi = min(vals + [0]), max(vals + [0]); pad = 0.12 * (hi - lo + 1)
        a.set_xlim(lo - pad, hi + pad)
    a.set_xlabel("K (Hz)")
    a.set_title("Kerr coefficient", fontsize=9)
    a.legend(fontsize=6, loc="best")


def figure(c):
    fig, ax = plt.subplots(1, 3, figsize=(18, 4.9), sharey=True, gridspec_kw=dict(width_ratios=[1.15, 1.15, 1]))
    yr = [r for r in (thermal_panel(ax[0], c), driven_panel(ax[1], c)) if r]
    for a, xl in zip(ax, c.get("xl", ())):
        a.set_xlim(*xl)
    k_panel(ax[2], c)
    lo, hi = min(min(r) for r in yr), max(max(r) for r in yr)
    ax[0].set_ylim(max(lo, -1.6), min(hi, 1.6))
    ax[0].set_ylabel(r"$V_{rel}=V_{ch06}-V_{top}$ (mV)")
    for a in ax:
        a.axhline(0, color="0.5", ls="--", lw=0.7)
    fig.suptitle(c["title"], fontsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "figs", "overview_%s.png" % c["key"]), dpi=130); plt.close(fig)
    print("wrote overview_%s.png" % c["key"])


if __name__ == "__main__":
    for c in CONF:
        if not sys.argv[1:] or c["key"] in sys.argv[1:]:
            figure(c)
