"""f0 and the drive-induced peak shift of every automated find_mech ladder (10 -> 0.05 mV upward drive sweeps, then
thermal spectra), against the gate voltages: the f0(Vg) and K(f0) tests of memo sec. origin (d).
Per sweep: K = (f_pk - f0) 50 Area_th / (V_pk^2 (nbar+1/2)) (single-trace estimate, as foldover_fit)."""
import os, re, sys, sqlite3, numpy as np, pandas as pd
from multiprocessing import Pool
from scipy import constants as C

R = r"D:\databases CD12_B5_F4"
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "rowdata", "f0_vs_gate.csv")
TL = os.path.join(HERE, "..", "metadata_timeline", "gate_timeline.csv")
TEMP = os.path.join(HERE, "..", "..", "..", "minmaxtemp_triton2_CD12_B5_F4.txt")
_amp = re.compile(r"simple_mech__([0-9.]+)mV")


def q(c, rid, col, setp):
    tab, = c.execute("select result_table_name from runs where run_id=?", (rid,)).fetchone()
    return np.array(c.execute('select %s, %s from "%s" where %s is not null order by id' % (setp, col, tab, col)).fetchall(),
                    float).reshape(-1, 2)


def driven(c, rid):
    a, p = q(c, rid, "V_r", "zurich_oscs0_freq"), q(c, rid, "Phase", "zurich_oscs0_freq")
    n = min(len(a), len(p))
    if n < 200:
        return None
    f, z = a[:n, 0], a[:n, 1] * np.exp(1j * p[:n, 1])
    m = (np.arange(n) < n // 10) | (np.arange(n) >= n - n // 10)
    z = z - np.median(z[m].real) - 1j * np.median(z[m].imag)
    r = np.convolve(np.abs(z), np.ones(5) / 5, mode="same")
    i = int(np.argmax(r))
    return f[i], r[i], r[i] / np.std(np.abs(z[m])), f.min(), f.max()


def thermal(c, rid):
    a = q(c, rid, "avg_avg_psd_nodrive", "freq_param")
    a = a[np.argsort(a[:, 0])]
    f, y = a[:, 0], a[:, 1]
    k = max(len(y) // 10, 5)
    e = np.r_[y[:k], y[-k:]]
    fl = np.median(e)
    s = np.convolve(y, np.ones(9) / 9, mode="same")
    i = int(np.argmax(s[5:-5])) + 5
    hm = np.where(s > fl + (s[i] - fl) / 2)[0]
    return f[i], np.sum(y - fl) * np.median(np.diff(f)), f[hm.max()] - f[hm.min()], (s[i] - fl) / np.std(e)


def one_db(db):
    c = sqlite3.connect("file:%s\\%s.db?mode=ro" % (R, db), uri=True)
    runs = c.execute("select r.run_id, e.name, r.parameters from runs r join experiments e on r.exp_id=e.exp_id order by r.run_id").fetchall()
    rows = []
    for j, (rid, name, _) in enumerate(runs):
        if "find_mech_start" not in name:
            continue
        drv, th = [], []
        for r2, n2, p2 in runs[j:j + 16]:
            if r2 > rid and "find_mech_start" in n2:
                break
            if "simple_mech" in n2 and _amp.search(n2):
                drv.append((r2, float(_amp.search(n2).group(1))))
            elif "avg_avg_psd_nodrive" in (p2 or "") and "background" not in n2.lower():
                th.append(r2)
        t = []
        for r2 in th:
            try:
                t.append(thermal(c, r2))
            except Exception:
                pass
        t = np.median(np.array(t), axis=0) if t else [np.nan] * 4
        for r2, amp in drv:
            try:
                d = driven(c, r2)
            except Exception:
                d = None
            if d:
                rows.append(dict(db=db, start=rid, rid=r2, amp=amp, f_pk=d[0], V_pk=d[1], snr=d[2], f_lo=d[3], f_hi=d[4],
                                 f_th=t[0], area=t[1], fwhm=t[2], snr_th=t[3], th_runs=",".join(map(str, th))))
    print(db, len(rows), flush=True)
    return rows


def build(dbs):
    with Pool(6) as p:
        rows = sum(p.map(one_db, dbs), [])
    d = pd.DataFrame(rows)
    g = pd.read_csv(TL).rename(columns={"run_id": "start"})
    d = d.merge(g[["db", "start", "time"] + ["ch%02d" % i for i in range(1, 8)]], on=["db", "start"], how="left")
    T = pd.read_csv(TEMP, sep="\t", header=0, names=["day", "tmin", "tmax"])
    T["day"] = T.day.astype(str)
    d["day"] = d.time.astype(str).str[:10]
    d = d.merge(T, on="day", how="left")
    # f0: thermal peak if clear and next to the weakest clear driven peak, else that driven peak
    w = d[d.snr >= 8].sort_values("amp").groupby(["db", "start"]).f_pk.first().rename("f_weak")
    d = d.merge(w, on=["db", "start"], how="left")
    ok = (d.snr_th > 100) & ((d.f_th - d.f_weak).abs() < np.maximum(3 * d.fwhm, 20e3))
    d["f0"] = d.f_th.where(ok, d.f_weak)
    d["cal"] = ok
    nb = 1 / np.expm1(C.h * d.f0 / (C.k * (d.tmin + d.tmax) / 2)) + 0.5
    d["K"] = ((d.f_pk - d.f0) * 50 * d.area / (d.V_pk ** 2 * nb)).where(ok)
    d.to_csv(OUT, index=False)
    return d


def ladders(d):
    """one row per ladder: K and shift sign from the sweeps >= 2 mV whose peak moved by more than 3 frequency steps"""
    # sign from the shift against the weakest sweep with snr >= 20 (the thermal axis can sit kHz off, v41 276); a sign needs
    # >= 2 such sweeps >= 2 mV, all moved the same way and further with drive
    ref = d[d.snr >= 20].sort_values("amp").groupby(["db", "start"]).f_pk.first().rename("f_ref")
    d = d.merge(ref, on=["db", "start"], how="left")
    d = d.assign(sh=d.f_pk - d.f_ref, res=(d.f_hi - d.f_lo) / 2000)
    g = d[(d.amp >= 2) & (d.snr >= 20) & (d.sh.abs() > 3 * d.res)].sort_values("amp")
    mono = lambda x: np.all(np.diff(np.abs(x)) >= 0)
    s = g.groupby(["db", "start"]).agg(Km=("K", "median"), n=("sh", "size"), up=("sh", lambda x: (x > 0).mean()), mono=("sh", mono))
    L = d.groupby(["db", "start"]).first()[["time", "ch01", "ch02", "ch03", "ch04", "ch05", "f0", "cal", "fwhm", "snr_th",
                                             "tmin", "tmax"]].join(s)
    ok = (L.n >= 2) & (L.mono == True)
    L["sign"] = np.select([ok & (L.up == 1), ok & (L.up == 0)], [1, -1], 0)
    return L.reset_index()


def trace(con, rid):
    a, p = q(con, rid, "V_r", "zurich_oscs0_freq"), q(con, rid, "Phase", "zurich_oscs0_freq")
    n = min(len(a), len(p)); z = a[:n, 1] * np.exp(1j * p[:n, 1]); z = np.abs(z - np.median(z[:n // 10]))
    return a[:n, 0], z / z.max()


def plot():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    d = pd.read_csv(OUT)
    L = ladders(d)
    L = L[(L.time < "2025-12-12") & L.f0.notna() & L[["ch03", "ch04", "ch05"]].apply(lambda c: c.between(.25, .45)).all(axis=1)]
    one = L.ch01.between(.25, .45)                                       # g2 stepped alone, g1 = g3..g5 = 0.3-0.4 V
    fig, ax = plt.subplots(2, 2, figsize=(15, 12)); ax = ax.flat
    col = {1: "C3", -1: "C0", 0: "0.65"}
    for s, lab in ((1, "hardening"), (-1, "softening"), (0, "sign undetermined")):
        for m in (True, False):
            b = L[(L.sign == s) & (one == m)]
            ax[0].plot(b.ch02, b.f0 / 1e6, "o", ms=6 if m else 4, color=col[s], mfc=col[s] if m else "none",
                       label="%s, %s" % (lab, "g2 alone" if m else "g1 co-varied") if len(b) else None)
    ax[0].text(-3.9, 150, "upper polarisation", color="0.3"); ax[0].text(-1.2, 137, "lower polarisation", color="0.3")
    ax[0].set(xlabel="$g_2$ (V)", ylabel="$f_0$ (MHz)", title="(a) $f_0(g_2)$, every find_mech ladder 23 Sep - 4 Dec (one cooldown,\n"
              "T = %.2f-%.2f K), g3-g5 = 0.3-0.4 V; sign of the drive-induced peak shift" % (L.tmin.min(), L.tmax.max()))
    ax[0].legend(fontsize=7, loc="upper center")
    # calibration checked only for v11 to 3 Oct (foldover_fit); later ladders give K 1e3-1e4 Hz, thermal and driven chains differ
    C_ = L[L.cal & L.Km.notna() & (L.snr_th > 300) & (L.db == "CD12_B5_F4v11") & (L.start <= 3200)]
    for up, mk in ((False, "o"), (True, "s")):
        for full in (True, False):
            b = C_[((C_.f0 > 147e6) == up) & ((C_.n >= 2) == full)]
            ax[1].scatter(b.f0 / 1e6, b.Km, c=b.ch02 if full else "none", edgecolors=None if full else plt.cm.coolwarm((b.ch02 + 4) / 8),
                          cmap="coolwarm", vmin=-4, vmax=4, marker=mk, s=45, lw=0.6 if full else 1.2,
                          label="%s polarisation%s" % ("upper" if up else "lower", "" if full else ", one sweep only") if len(b) else None)
    ax[1].text(140, 108, "lower, upturn: $g_2$ = -3.12 ... -3.92 V", ha="center", fontsize=8, color="0.3")
    ax[1].text(136.3, -100, "+2.83 V", ha="center", fontsize=8, color="0.3"); ax[1].text(136.9, 70, "+3.00 V", fontsize=8, color="0.3")
    ax[1].axhline(0, color="0.5", lw=0.5)
    ax[1].set(xlabel="$f_0$ (MHz)", ylabel="K (Hz per phonon)", ylim=(-110, 130), xlim=(134.5, 154),
              title="(b) K (median single-sweep, drives $\\geq$ 2 mV) against $f_0$, v11 26 Sep - 3 Oct\n"
                    "(T = 0.13-0.16 K); colour: $g_2$ (blue -4, red +4 V); own $f_{00}$ per polarisation")
    ax[1].legend(fontsize=7, loc="upper right")
    con = sqlite3.connect("file:%s\\CD12_B5_F4v11.db?mode=ro" % R, uri=True)
    for st, c in ((1479, "C3"), (1540, "C0")):
        for r in d[(d.db == "CD12_B5_F4v11") & (d.start == st) & d.amp.isin([9.375, 37.5])].itertuples():
            f, z = trace(con, r.rid)
            ax[2].plot((f - r.f0) / 1e3, z + (1.1 if r.amp > 10 else 0), color=c, lw=0.8,
                       label="$g_2$ = %.2f V, $f_0$ = %.2f MHz" % (r.ch02, r.f0 / 1e6) if r.amp > 10 else None)
    ax[2].text(-95, 2.0, "37.5 mV"); ax[2].text(-95, 0.9, "9.4 mV")
    ax[2].set(xlim=(-100, 110), xlabel="$f - f_0$ (kHz), upward sweeps", yticks=[], ylabel="|response|, normalised",
              title="(c) lower polarisation, v11 27-28 Sep (T = 0.16 K): sign flip at nearly fixed $f_0$,\n"
                    "$g_2$ = 3.00 V (runs 1479-) against 2.83 V (1540-, and repeats 1645-, 1697-)")
    ax[2].legend(fontsize=7, loc="upper right")
    con = sqlite3.connect("file:%s\\CD12_B5_F4v41_01_12_25_repaired.db?mode=ro" % R, uri=True)
    for k, (rid, c, g2) in enumerate([(r, "C3", -2.49) for r in (46, 54, 62, 70)] + [(r, "C0", -2.93) for r in (8, 14, 20, 26)]):
        f, z = trace(con, rid); i = int(np.argmax(np.convolve(z, np.ones(3) / 3, "same")))
        ax[3].plot((f - f[i]) / 1e3, z + 0.6 * k, color=c, lw=0.8,
                   label="$g_2$ = %.2f V, $f_{pk}$ = %.2f MHz" % (g2, f[i] / 1e6) if k in (0, 4) else None)
    ax[3].set(xlim=(-150, 150), xlabel="$f - f_{pk}$ (kHz), upward sweeps, 5 mV", yticks=[], ylabel="|response|, normalised, offset",
              title="(d) upper polarisation, g2 alone, v41 1 Dec (T = 0.20-0.21 K), driven_vs_sitpos:\n"
                    "-2.49 V hardens (4 of 48 sensor positions), -2.93 V softens (4 of 24, all 24 soften)")
    ax[3].legend(fontsize=7, loc="upper right")
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "figs", "f0_vs_gate.png"), dpi=110)
    print(C_[["db", "start", "time", "ch01", "ch02", "f0", "fwhm", "snr_th", "Km", "n", "sign"]].to_string())


UPPER = [("v39_646", -0.427), ("v39_16", -0.644), ("v41_285", -1.30), ("v39_174", -1.615), ("v39_332", -2.055),
         ("v39_490", -2.49), ("v41_126", -2.74), ("v40_84", -2.922)]     # softening_map series on the upper line, g2 alone


def upper():
    """upper line, 29 Nov - 2 Dec: free thermal Kerr fit per slice (softening_map) against f0, with the driven sign"""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    L = ladders(pd.read_csv(OUT))
    DRV = {-1.615: "hard", -2.055: "hard", -2.49: "hard", -2.74: "hard", -2.922: "soft"}   # find_mech + v41 sitpos sweeps
    fig, ax = plt.subplots(figsize=(9, 5.6))
    print("series     g2      f0 MHz  Gamma  n  neg  K_th med (IQR) Hz   ladder sign")
    for t, g2 in UPPER:
        z = np.loadtxt(os.path.join(HERE, "rowdata", "softening_%s.csv" % t), delimiter=",", ndmin=2)
        ok = np.isfinite(z[:, 3]) & (z[:, 4] < 3 * abs(z[:, 3]) + 50) & (z[:, 5] < 1e4)       # as softening_map's plot
        f, K, G = np.nanmedian(z[:, 1]), z[ok, 3], np.median(z[ok, 5])
        q1, md, q3 = np.percentile(K, [25, 50, 75])
        nar = G < 450                                                          # narrow (0.28-0.38 kHz) or broad line (0.53-1.1 kHz)
        c = "k" if nar else "0.55"
        ax.plot(np.full(len(K), f) + np.random.default_rng(1).uniform(-.05, .05, len(K)), np.clip(K, -24, 34), ".", color=c, ms=3, alpha=.6)
        ax.errorbar(f, md, [[md - q1], [min(q3, 34) - md]], fmt="v", mfc=c if nar else "none", color=c, ms=9, capsize=3,
                    label=("narrow line (median, quartiles)" if t == "v39_174" else "broad line" if t == "v39_646" else None))
        ax.annotate("%.2f V%s" % (g2, "\ndriven: " + DRV[g2] if g2 in DRV else ""), (f, -16.5 if g2 in (-1.615, -2.49, -0.427) else -21.5),
                    ha="center", fontsize=7,
                    color="C0" if DRV.get(g2) == "soft" else "C3" if g2 in DRV else "0.4")
        s = L[L.db.str.contains(t.split("_")[0]) & ((L.ch02 - g2).abs() < .01)].sign
        print("%-8s %6.3f  %8.4f %5.0f %3d %3d  %+6.1f (%+.1f..%+.1f)   %s" % (t, g2, f, G, len(K), (K < 0).sum(), md, q1, q3, list(s)))
    ax.axhline(0, color="0.5", lw=0.6)
    ax.set(xlabel="$f_0$ (MHz)", ylabel="$K_{th}$ (Hz), free fit per slice (clipped at -24, +34)", ylim=(-25, 35),
           title="Upper polarisation, $g_2$ alone, 29 Nov - 2 Dec (T = 0.19-0.21 K):\nthermal $K_{th}$ per slice (dots) against the driven foldover sign")
    ax.legend(fontsize=8, loc="upper right")
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "figs", "f0_vs_gate_upper.png"), dpi=130)


if __name__ == "__main__" and sys.argv[1:] == ["plot"]:
    plot()
elif __name__ == "__main__" and sys.argv[1:] == ["upper"]:
    upper()
elif __name__ == "__main__":
    tl = pd.read_csv(TL)
    dbs = sorted(tl[tl.exp.astype(str).str.contains("find_mech_start")].db.unique(), key=lambda s: int(re.search(r"v(\d+)", s).group(1)))
    build(sys.argv[1:] or dbs)
