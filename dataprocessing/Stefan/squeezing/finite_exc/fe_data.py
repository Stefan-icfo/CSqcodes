"""Data access for the finite-excursion (D2) fits of #1 (v2, group A), handoff HANDOFF_finite_excursion_K2_fitting.pdf.
Raw data: 1D slices = odd runs 951-1025 (freq_param, avg_avg_psd_nodrive, W/Hz), their bursts = even runs 950-1024 (time_param x
freq_param, avg_psd), background run 1187 (1D, probe detuned), undriven reference 1185. Read-only sqlite.
Processed: P = slice PSD in fW/Hz (x1e15) on the stored 70.4 Hz bins (= mean of 21 FFT bins of RBW 3.353 Hz, 0.298-s records);
x = f - f_F in kHz with f_F = zurich_freq1 of the burst run (137.977 MHz); N = background run 1187 (fW/Hz); floor = median of P - N at
90 < |x| < 110 kHz; M = effective number of averages per bin = 140 bursts x mean^2 / variance over the bursts (running median, 9 bins).
Tone = the single bin at f_F. Cache: out_v1/cache_1.npz."""
import os, re, json, sqlite3, numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); INP = os.path.join(HERE, "out_v1")       # data cache, fixed lines, tracked sidebands (any method)
FILT = os.environ.get("FE_FILTER", "")   # readout filter (memos/readout_filter/readout_filter_v2): "" = original (signal added to N unfiltered);
                                         # "emp": signal and flat background x h = smoothed background / its value at the tone; "tank": h = tank x lock-in
OUT = os.path.join(HERE, "out_filter", FILT, "v1") if FILT else INP
JOUT = os.path.join(HERE, "out_filter", FILT, "jacobi") if FILT else os.path.join(HERE, "out_jacobi")
os.makedirs(OUT, exist_ok=True); os.makedirs(JOUT, exist_ok=True)
DB = "D:/databases CD12_B5_F4/CD12_B5_F4v2.db"
con = sqlite3.connect("file:%s?mode=ro" % DB, uri=True)
q = lambda s, *a: con.execute(s, a).fetchall()
BG, UND = 1187, 1185


def load(rid):
    t = q("SELECT result_table_name FROM runs WHERE run_id=?", rid)[0][0]
    if "time_param" in [c[1] for c in q('PRAGMA table_info("%s")' % t)]:
        d = np.array(q('SELECT time_param, freq_param, avg_psd FROM "%s" WHERE avg_psd IS NOT NULL' % t), float)
        ts, fs = np.unique(d[:, 0]), np.unique(d[:, 1]); S = np.full((len(ts), len(fs)), np.nan)
        S[np.searchsorted(ts, d[:, 0]), np.searchsorted(fs, d[:, 1])] = d[:, 2]
        return fs, S * 1e15
    d = np.array(q('SELECT freq_param, avg_avg_psd_nodrive FROM "%s" WHERE avg_avg_psd_nodrive IS NOT NULL ORDER BY freq_param' % t), float)
    return d[:, 0], d[:, 1] * 1e15


def ladder():
    """#1 rows: drive (uV), 1D and burst run ids, timestamps, acquisition metadata of the burst run"""
    rows = {}
    for rid, nm, t0, t1 in q("SELECT r.run_id, e.name, r.run_timestamp, r.completed_timestamp FROM runs r JOIN experiments e ON r.exp_id=e.exp_id "
                             "WHERE r.run_id BETWEEN 950 AND 1025"):
        m = re.match(r"Spectrum_0\.035_drive(\d+)u(_1D)?cs", nm)
        if m:
            rows.setdefault(int(m.group(1)), {})["1D" if m.group(2) else "2D"] = dict(rid=rid, t0=t0, t1=t1)
    C = ["zurich_freq1", "zurich_freq0", "rbw", "filter_bw", "nr_bursts", "nr_reps_nodrive", "gateampatinstr", "qdac_ch06_dc_constant_V",
         "qdac_ch02_dc_constant_V", "qdac_ch03_dc_constant_V", "qdac_ch04_dc_constant_V", "qdac_ch05_dc_constant_V"]
    out = []
    for drv, r in sorted(rows.items()):
        md = dict(zip(C, q("SELECT %s FROM runs WHERE run_id=?" % ",".join(C), r["2D"]["rid"])[0]))
        out.append(dict(drive_uV=drv, rid=r["1D"]["rid"], rid_b=r["2D"]["rid"], t_start=r["1D"]["t0"], duration_s=r["1D"]["t1"] - r["1D"]["t0"],
                        fF_Hz=md["zurich_freq1"], probe_Hz=md["zurich_freq0"], rbw_Hz=md["rbw"], filter_bw_Hz=md["filter_bw"],
                        bursts=(md["nr_bursts"] or 0) * (md["nr_reps_nodrive"] or 0), drive_V_instr=md["gateampatinstr"],
                        gates_V=dict(ch06_sensor=md["qdac_ch06_dc_constant_V"], ch02=md["qdac_ch02_dc_constant_V"], ch03=md["qdac_ch03_dc_constant_V"],
                                     ch04=md["qdac_ch04_dc_constant_V"], ch05=md["qdac_ch05_dc_constant_V"])))
    return out


def hshape(x, N):
    """readout gain for the signal, normalised at the tone: "emp" = background run (41-bin running median); "tank" = measured tank x lock-in"""
    if FILT == "tank":
        T = json.load(open(os.path.join(HERE, "out_filter", "tank_sweep.json"))); return np.interp(x, T["x"], T["h_meas"])
    from scipy.ndimage import median_filter
    m = median_filter(N, 41, mode="nearest"); return m / np.interp(0.0, x, m)


def data(drives=None, with_bursts=True):
    """P, N, floor, M per row (cached). drives: list of uV values or None for all"""
    f = os.path.join(INP, "cache_1.npz"); C = dict(np.load(f, allow_pickle=True)) if os.path.exists(f) else {}
    L = ladder(); fF = L[0]["fF_Hz"]
    if "fs" not in C:
        fs, N = load(BG); C.update(fs=fs, N=N, und=load(UND)[1])
    fs = C["fs"]; x = (fs - fF) / 1e3; FAR = (np.abs(x) > 90) & (np.abs(x) < 110); new = False
    for r in L:
        if drives is not None and r["drive_uV"] not in drives:
            continue
        k = "P_%d" % r["drive_uV"]
        if k not in C:
            f1, P = load(r["rid"]); assert np.allclose(f1, fs); C[k] = P; new = True
        if with_bursts and "M_%d" % r["drive_uV"] not in C:
            f2, S = load(r["rid_b"]); assert np.allclose(f2, fs); S = S[np.isfinite(S).all(1)]
            m = S.mean(0); v = S.var(0, ddof=1); M = len(S) * m * m / v
            C["M_%d" % r["drive_uV"]] = np.array([np.median(M[max(0, i - 4):i + 5]) for i in range(len(M))]); C["nb_%d" % r["drive_uV"]] = len(S)
            C["dev_%d" % r["drive_uV"]] = np.abs(m - C[k]).max() / C[k].max(); new = True
    if new:
        np.savez(f, **C)
    it = int(np.argmin(np.abs(x))); h = hshape(x, C["N"]) if FILT else None
    rows = []
    for r in L:
        if drives is not None and r["drive_uV"] not in drives:
            continue
        P = C["P_%d" % r["drive_uV"]]; d = dict(r, x=x, P=P, N=C["N"], floor=0.0 if FILT else float(np.median((P - C["N"])[FAR])), itone=it, **({"h": h} if FILT else {}))
        if "M_%d" % r["drive_uV"] in C:
            d.update(M=C["M_%d" % r["drive_uV"]], nb=int(C["nb_%d" % r["drive_uV"]]), burst_dev=float(C["dev_%d" % r["drive_uV"]]))
        rows.append(d)
    return x, rows, C


def provenance():
    return dict(db=DB, slices="1D odd runs 951-1025: freq_param, avg_avg_psd_nodrive (W/Hz)", bursts="even runs 950-1024: avg_psd per burst",
                background="run %d (1D, probe detuned)" % BG, undriven_reference="run %d" % UND,
                transformation="P = 1e15 x slice PSD (fW/Hz); x = (freq_param - zurich_freq1)/1e3 kHz; signal = P - N - floor; "
                               "floor = median(P - N) at 90<|x|<110 kHz; M = n_bursts x mean^2/var over bursts (running median 9 bins)",
                bins="stored 70.4 Hz = 21 x 3.353 Hz FFT bins (rbw 3.353 Hz, records 0.298 s)", temperature_fridge="33.7-34.1 mK (minmaxtemp_triton2, 2 Aug 2025)")


if __name__ == "__main__":
    L = ladder()
    for r in L[:3] + L[-2:]:
        print({k: v for k, v in r.items()})
    x, rows, C = data([552, 5907])
    for r in rows:
        print(r["drive_uV"], "floor %.4f" % r["floor"], "M median %.0f (far %.0f, peak region %.0f)" % (np.median(r["M"]), np.median(r["M"][np.abs(r["x"]) > 50]),
              np.median(r["M"][(r["x"] > 1) & (r["x"] < 12)])), "nb", r["nb"], "burst mean vs 1D %.1e" % r["burst_dev"],
              "tone bin x %.4f kHz, P tone %.1f, neighbours %.2f %.2f" % (x[r["itone"]], r["P"][r["itone"]], r["P"][r["itone"] - 1], r["P"][r["itone"] + 1]))
    print("bin width %.4f Hz, grid %.3f..%.3f kHz, N at tone %.2f, N median %.2f fW/Hz" % (np.median(np.diff(x)) * 1e3, x[0], x[-1], C["N"][rows[0]["itone"]], np.median(C["N"])))
