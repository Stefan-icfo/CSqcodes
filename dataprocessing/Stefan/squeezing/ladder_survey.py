"""Survey every drive ladder in every CD12_B5_F4 database: plot it, apply the linear-transduction
test, and where a thermal spectrum exists at the same sensor position, extract K.

Resumable -- skips ladders whose figure already exists. Writes ladders_catalogue.csv incrementally.
Read-only on the databases.
"""
import os, sys, json, itertools, csv, traceback, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import qcodes as qc
import kerr_fit as K
import foldover_fit as F

ROOT = r"D:\databases CD12_B5_F4"
HERE = os.path.dirname(os.path.abspath(__file__))
OUTD = os.path.join(K.FIGS, "ladders")
CSV = os.path.join(HERE, "ladders_catalogue.csv")
MIN_LEVELS = 5
FLAT = 0.6                      # V_pk/drive must stay within this fraction of its max to count linear

IDX = json.load(open(os.path.join(HERE, "db_index.json")))


def build_ladders():
    mech = [r for r in IDX if r["kind"] == "mech" and r["mV"] is not None and r["ts"]]
    key = lambda r: (r["db"], r["gcs"], tuple(round(v, 5) for v in r["g"]) if r["g"] else None)
    mech.sort(key=lambda r: (str(key(r)), r["ts"]))
    out = []
    for k, grp in itertools.groupby(mech, key=key):
        grp = list(grp)
        cur = [grp[0]]
        for r in grp[1:]:
            if r["ts"] - cur[-1]["ts"] <= 6 * 3600:
                cur.append(r)
            else:
                out.append((k, cur)); cur = [r]
        out.append((k, cur))
    lad = []
    for k, L in out:
        if len({r["mV"] for r in L}) >= MIN_LEVELS:
            lad.append((k, sorted(L, key=lambda r: r["mV"])))
    # most promising first: many levels over a wide drive range
    lad.sort(key=lambda x: -(len({r["mV"] for r in x[1]})
                             * np.log10(max(r["mV"] for r in x[1]) / max(min(r["mV"] for r in x[1]), 1e-3) + 1)))
    return lad


def volts(g):
    """names give the sensor gate in V ('gcs=0.95748') or in mV ('thermal_gcs=957.482 mV')"""
    return None if g is None else (g / 1e3 if abs(g) > 10 else g)


def find_thermal(db, gcs, ts, tol_V=5e-5, dt_h=36):
    """thermal spectrum at the same sensor position, and the nearest background in the same file"""
    gcs = volts(gcs)
    th = [r for r in IDX if r["db"] == db and r["ts"] and "thermal" in (r["name"] or "").lower()
          and volts(r["gcs"]) is not None and abs(volts(r["gcs"]) - gcs) < tol_V
          and abs(r["ts"] - ts) < dt_h * 3600]
    if not th:
        return None, None
    th.sort(key=lambda r: abs(r["ts"] - ts))
    bg = [r for r in IDX if r["db"] == db and r["ts"] and "background" in (r["name"] or "").lower()
          and abs(r["ts"] - ts) < dt_h * 3600]
    if not bg:
        return th[0]["rid"], None
    bg.sort(key=lambda r: abs(r["ts"] - th[0]["ts"]))
    return th[0]["rid"], bg[0]["rid"]


def do_ladder(k, L):
    dbn, gcs, g = k
    tag = "%s_%d-%d" % (dbn.replace("CD12_B5_F4", ""), L[0]["rid"], L[-1]["rid"])
    png = os.path.join(OUTD, "ladder_%s.png" % tag)
    db = os.path.join(ROOT, dbn + ".db")
    qc.config["core"]["db_location"] = db
    qc.initialise_or_create_database_at(db)
    rows = [r for r in (F.load_drive(r["rid"]) for r in L) if r]
    if len(rows) < MIN_LEVELS:
        return None
    pk = [F.peak(r) for r in rows]
    keep = [j for j, p in enumerate(pk) if p[4] > 6.0]
    if len(keep) < MIN_LEVELS:
        return None
    rows, pk = [rows[j] for j in keep], [pk[j] for j in keep]
    amp = np.array([r["amp"] for r in rows])
    fpk = np.array([p[0] for p in pk])
    Rpk = np.array([p[1] for p in pk])
    o = np.argsort(amp)
    amp, fpk, Rpk = amp[o], fpk[o], Rpk[o]
    rids = np.array([rows[i]["rid"] for i in o])
    pk = [pk[i] for i in o]

    ratio = Rpk / (amp * 1e-3)
    lin = ratio >= FLAT * np.max(ratio)
    if lin.sum() < 3:
        return None
    u = (Rpk * 1e6) ** 2
    f0b, c, ce, r2 = F._lin(u[lin], fpk[lin])

    # Record the matched thermal/background but do NOT fit here: the 13-seed thermal fit costs
    # ~10 min, so absolute K is computed for selected ladders afterwards by ladder_K.py.
    th_id, bg_id = find_thermal(dbn, gcs, L[0]["ts"]) if gcs else (None, None)
    Kf = f0t = Gam = np.nan

    if os.path.exists(png):                       # keep the figure, still refresh the numbers
        return dict(db=dbn, first=int(rids.min()), last=int(rids.max()), gcs=gcs,
                    g="|".join("%.5g" % v for v in g) if g else "", n_levels=len(amp),
                    n_linear=int(lin.sum()), amp_lo=float(amp.min()), amp_hi=float(amp.max()),
                    amp_lin_hi=float(amp[lin].max()), r2=float(r2), slope=float(c),
                    f0_backbone=float(f0b), th_id=th_id or "", bg_id=bg_id or "",
                    f0_thermal=float(f0t) if np.isfinite(f0t) else "",
                    Gamma=float(Gam) if np.isfinite(Gam) else "",
                    f0_miss_kHz=float((f0t - f0b) / 1e3) if np.isfinite(f0t) else "",
                    K_Hz=float(Kf) if np.isfinite(Kf) else "", fig=os.path.basename(png))

    fig, ax = plt.subplots(1, 3, figsize=(15.5, 4.0))
    cm = plt.cm.viridis(np.linspace(0, 1, len(rows)))
    for c_, p, uu in zip(cm, pk, lin):
        ax[0].plot(p[2] / 1e6, p[3] * 1e6, color=c_, lw=0.9 if uu else 0.4, alpha=1.0 if uu else 0.4)
    ax[0].plot(fpk[lin] / 1e6, Rpk[lin] * 1e6, "r.-", ms=5, lw=1.0, label="backbone, used")
    if (~lin).any():
        ax[0].plot(fpk[~lin] / 1e6, Rpk[~lin] * 1e6, "x", ms=5, color="0.45", label="saturated")
    if np.isfinite(f0t):
        ax[0].axvline(f0t / 1e6, color="g", ls=":", lw=1.2, label=r"thermal $f_0$")
    ax[0].set_xlabel("drive frequency (MHz)"); ax[0].set_ylabel(r"$|V_r|$ ($\mu$V)")
    ax[0].legend(fontsize=7)
    ax[0].set_title("%s runs %d-%d, gcs=%s" % (dbn.replace("CD12_B5_F4", ""), rids.min(), rids.max(),
                                               ("%.4f" % gcs) if gcs else "?"), fontsize=9)
    ax[1].loglog(amp[lin], ratio[lin], "o", ms=5, label="linear")
    if (~lin).any():
        ax[1].loglog(amp[~lin], ratio[~lin], "x", ms=6, color="0.45", label="saturated")
    ax[1].axhline(np.max(ratio), color="r", ls="--", lw=1)
    ax[1].set_xlabel("drive (mV)"); ax[1].set_ylabel(r"$V_{pk}/$drive")
    ax[1].legend(fontsize=7); ax[1].set_title("transduction test", fontsize=9)
    ax[2].plot(u[lin], fpk[lin] / 1e6, "o", ms=5)
    xx = np.linspace(0, u[lin].max() * 1.05, 50)
    ax[2].plot(xx, (f0b + c * xx) / 1e6, "r-", lw=1.2, label=r"$R^2$=%.4f" % r2)
    if np.isfinite(f0t):
        ax[2].axhline(f0t / 1e6, color="g", ls="--", lw=1,
                      label=r"thermal $f_0$ (%+.1f kHz)" % ((f0t - f0b) / 1e3))
    ax[2].set_xlim(0, u[lin].max() * 1.05)
    ax[2].set_xlabel(r"$V_{pk}^2$ ($\mu$V$^2$)"); ax[2].set_ylabel(r"$f_{pk}$ (MHz)")
    ax[2].legend(fontsize=7)
    ax[2].set_title("K = %s Hz" % ("%.3g" % Kf if np.isfinite(Kf) else "no matched thermal"), fontsize=9)
    plt.tight_layout(); plt.savefig(png, dpi=110); plt.close(fig)

    return dict(db=dbn, first=int(rids.min()), last=int(rids.max()), gcs=gcs,
                g="|".join("%.5g" % v for v in g) if g else "", n_levels=len(amp),
                n_linear=int(lin.sum()), amp_lo=float(amp.min()), amp_hi=float(amp.max()),
                amp_lin_hi=float(amp[lin].max()), r2=float(r2), slope=float(c),
                f0_backbone=float(f0b),
                th_id=th_id or "", bg_id=bg_id or "", f0_thermal=float(f0t) if np.isfinite(f0t) else "",
                Gamma=float(Gam) if np.isfinite(Gam) else "",
                f0_miss_kHz=float((f0t - f0b) / 1e3) if np.isfinite(f0t) else "",
                K_Hz=float(Kf) if np.isfinite(Kf) else "", fig=os.path.basename(png))


if __name__ == "__main__":
    os.makedirs(OUTD, exist_ok=True)
    lad = build_ladders()
    print("%d ladders with >=%d drive levels" % (len(lad), MIN_LEVELS), flush=True)
    cols = ["db", "first", "last", "gcs", "g", "n_levels", "n_linear", "amp_lo", "amp_hi",
            "amp_lin_hi", "r2", "slope", "f0_backbone", "th_id", "bg_id", "f0_thermal", "Gamma",
            "f0_miss_kHz", "K_Hz", "fig"]
    new = not os.path.exists(CSV)
    fh = open(CSV, "a", newline="")
    w = csv.DictWriter(fh, fieldnames=cols)
    if new:
        w.writeheader(); fh.flush()
    done = 0
    for i, (k, L) in enumerate(lad):
        try:
            r = do_ladder(k, L)
        except Exception as e:
            print("  [%d/%d] %s FAILED %r" % (i + 1, len(lad), k[0], e), flush=True)
            continue
        if r:
            w.writerow(r); fh.flush(); done += 1
            print("  [%d/%d] %s %d-%d  %d levels (%d linear)  R2=%.4f  thermal=%s"
                  % (i + 1, len(lad), r["db"], r["first"], r["last"], r["n_levels"],
                     r["n_linear"], r["r2"], r["th_id"] or "none"), flush=True)
    fh.close()
    print("\ndone: %d ladders plotted -> %s" % (done, OUTD), flush=True)
