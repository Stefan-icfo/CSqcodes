"""Absolute K for the ladders that have a thermal spectrum at their own sensor position.
Uses the cached thermal fit, seeded from a short eta scan, so each costs minutes not tens of minutes.
Reads ladders_catalogue.csv (written by ladder_survey.py) and writes ladders_K.csv."""
import os, csv, numpy as np
import qcodes as qc
import kerr_fit as K
import foldover_fit as F

ROOT = r"D:\databases CD12_B5_F4"
HERE = os.path.dirname(os.path.abspath(__file__))
SEEDS = (-2.5, 0.0, 2.5)

rows = [r for r in csv.DictReader(open(os.path.join(HERE, "ladders_catalogue.csv")))
        if r["th_id"] and r["bg_id"] and float(r["r2"]) > 0.9]
rows.sort(key=lambda r: -float(r["r2"]))
print("%d ladders with a matched thermal and R2>0.9\n" % len(rows))

out = []
for r in rows:
    db = os.path.join(ROOT, r["db"] + ".db")
    qc.config["core"]["db_location"] = db
    qc.initialise_or_create_database_at(db)
    th_id, bg_id = int(r["th_id"]), int(r["bg_id"])
    tag = "%s_%s" % (r["db"], th_id)
    try:
        x_th, y_th, ds = F.load_psd(th_id)
        x_bg, y_bg, _ = F.load_psd(bg_id)
        n = min(len(y_th), len(y_bg))
        x, y = x_th[:n], y_th[:n] - y_bg[:n]
        th = K.fit_thermal_kerr_cached(tag, x, y, seeds=SEEDS)
        ts = ds.run_timestamp_raw
        lo, hi = K.temp_range_K(ts)
        T = 0.5 * (lo + hi)
        nbar = 1.0 / np.expm1(K.h * th["f0"] / (K.kB * T))
        slope = float(r["slope"])                 # Hz per uV^2 of V_pk^2, from the backbone fit
        Kf = slope * 1e12 * 50.0 * th["area_W"] / (nbar + 0.5)
        miss = (th["f0"] - float(r["f0_backbone"])) / 1e3
        print("%-22s %5s-%-5s gcs=%s  R2=%s" % (r["db"], r["first"], r["last"], r["gcs"], r["r2"]))
        print("   thermal %d - bg %d: f0=%.6f MHz  Gamma=%.0f Hz  T=%.1f mK  nbar=%.2f"
              % (th_id, bg_id, th["f0"] / 1e6, th["Gamma"], T * 1e3, nbar))
        print("   backbone f0 miss = %+.2f kHz (%.1f linewidths)   K = %.4g Hz\n"
              % (miss, abs(miss * 1e3 / th["Gamma"]), Kf))
        out.append(dict(db=r["db"], first=r["first"], last=r["last"], gcs=r["gcs"], g=r["g"],
                        n_levels=r["n_levels"], n_linear=r["n_linear"], r2=r["r2"],
                        th_id=th_id, bg_id=bg_id, f0_thermal=th["f0"], Gamma=th["Gamma"],
                        T_mK=T * 1e3, nbar=nbar, f0_miss_kHz=miss, K_Hz=Kf, fig=r["fig"]))
    except Exception as e:
        print("%-22s %5s-%-5s FAILED %r\n" % (r["db"], r["first"], r["last"], e))

if out:
    with open(os.path.join(HERE, "ladders_K.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
        w.writeheader()
        for o in out:
            w.writerow(o)
    print("wrote ladders_K.csv with %d rows" % len(out))
    kk = np.array([o["K_Hz"] for o in out])
    print("K range: %.3g .. %.3g Hz" % (kk.min(), kk.max()))
