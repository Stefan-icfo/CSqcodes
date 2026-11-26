"""Order-of-magnitude K from the v7 driven data, n_d = V_pk^2 (nbar+1/2)/(50 A_th).
g1=-1.7 V: the 16 mV sweep (327) against the same-day thermal run 390 (f0, area), single trace K ~ (f_pk - f0)/n_d.
Group-A gates: no thermal spectrum covers the 137.71 MHz mode (run 185's window, 137.53-137.64 MHz, shows none), so the
area is the group-A one of the v3 softening slices at the same position relative to the sensor peak; f0-free estimate from
the drive dependence of the peak at that position: 0.1 mV ladder (10 Aug) against the 0.506/2 mV sweeps 194/195 (11 Aug)."""
import numpy as np, qcodes as qc
from scipy.constants import h, k as kB
from kerr_fit import load_psd, temp_range_K, fit_thermal_kerr_cached
import foldover_fit as F
import driven_map as D
from backbone_soft import thermal as slices, at

DB = r"D:\databases CD12_B5_F4\CD12_B5_F4v7.db"
TOP_G1 = 962.40        # g1=-1.7 V sensor peak (conductance sweeps 217, 237 on 11 and 13 Aug); none on 14 Aug


def thermal(th, bg, dec=8, win_kHz=40):
    qc.initialise_or_create_database_at(DB)
    x, y, ds = load_psd(th); xb, yb, _ = load_psd(bg)
    n = (min(len(y), len(yb)) // dec) * dec
    x, z = x[:n].reshape(-1, dec).mean(1), (y[:n] - yb[:n]).reshape(-1, dec).mean(1)
    i = np.argmax(np.convolve(z, np.ones(7) / 7, "same"))
    m = abs(x - x[i]) < win_kHz * 1e-3
    r = fit_thermal_kerr_cached("v7_%d" % th, x[m], z[m])
    r["T"] = np.mean(temp_range_K(ds.run_timestamp_raw))
    r["K_th"] = r["beta"] * h * r["f0"] / (kB * r["T"])
    return r


def nd(R, A_fW, f0, T):
    return R ** 2 / (50 * A_fW * 1e-15) * (1 / np.expm1(h * f0 / (kB * T)) + 0.5)


def g1():
    """16 mV sweep 327 (963.06 mV) against thermal run 390 (962.9 mV), both 14 Aug"""
    r = thermal(390, 392)
    qc.initialise_or_create_database_at(DB)
    out = []
    p = F.peak(F.load_drive(327), smooth=1)
    raw = dict(f=p[2][None, :], r=p[3][None, :], noise=np.array([p[1] / p[4]]))
    for sm in (3, 9):
        f, R, s = D.peaks(raw, sm)                       # collapse of the upper branch, as for the v8 ladders
        n = nd(R[0], r["area_W"] * 1e15, r["f0"], r["T"])
        out.append(dict(fpk=f[0], R=R[0], n=n, K=(f[0] - r["f0"]) / n))
    return r, dict(Vr=963.06 - TOP_G1, Vr_th=962.9 - TOP_G1, K=[o["K"] for o in out], runs=out)


def group_A():
    """0.1 mV ladder (10 Aug) vs sweeps 194/195 (11 Aug, 966.0 mV); 11-Aug sensor peak 966.20-966.50 mV"""
    th = slices("softening_v3_132", 0.0335)
    d = D.load("v7_grpA")[1][0][1]
    tl = D.top(d["V"], np.where(d["snr"] > 8, d["Rpk"], 0))
    qc.initialise_or_create_database_at(DB)
    sw = {rid: F.peak(F.load_drive(rid), smooth=21) for rid in (194, 195)}   # noisy sweeps: envelope of the resonance
    out = []
    for top11 in (966.20, 966.35, 966.50):
        vr = 966.0 - top11
        A = at(th, "A", vr)[0]
        k = int(np.argmin(abs(d["V"] - tl - vr)))
        f1, n1 = d["fpk"][k], nd(d["Rpk"][k], A, 137.71e6, 0.0375)
        for rid, p in sw.items():
            n2 = nd(p[1], A, 137.71e6, 0.0375)
            out.append(dict(top=top11, Vr=vr, A=A, rid=rid, f1=f1, n1=n1, f2=p[0], R2=p[1], n2=n2, K=(p[0] - f1) / (n2 - n1)))
    return out


if __name__ == "__main__":
    r, g = g1()
    print("g1=-1.7: thermal 390: f0 %.5f MHz, Gamma %.1f kHz, area %.3g fW, T %.1f mK, K_th %.0f Hz"
          % (r["f0"] / 1e6, r["Gamma"] / 1e3, r["area_W"] * 1e15, r["T"] * 1e3, r["K_th"]))
    for o in g["runs"]:
        print("  sweep 327 (16 mV): f_pk %.5f MHz  V_pk %.1f uV  n_d %.2f  K ~ %.2g Hz" % (o["fpk"] / 1e6, o["R"] * 1e6, o["n"], o["K"]))
    for o in group_A():
        print("  group A, top %.2f (V_rel %+.2f, A %.3g fW): ladder f %.5f n_d %.0f | sweep %d f %.5f V_pk %.0f uV n_d %.3g | K ~ %.2g Hz"
              % (o["top"], o["Vr"], o["A"], o["f1"] / 1e6, o["n1"], o["rid"], o["f2"] / 1e6, o["R2"] * 1e6, o["n2"], o["K"]))
