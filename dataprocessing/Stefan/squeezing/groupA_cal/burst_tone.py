"""v2 per-burst spectra (partner run r-1 of a ladder row): is the drive tone broad inside each burst, or a narrow line that wanders?
usage: python burst_tone.py 795 2849 4922   (drive values in uV of #1's ladder, v2 runs 950-1026)"""
import sqlite3, sys, numpy as np
con = sqlite3.connect("file:D:/databases CD12_B5_F4/CD12_B5_F4v2.db?mode=ro", uri=True)
for drive in sys.argv[1:]:
    rid = [r for r, in con.execute("SELECT r.run_id FROM runs r JOIN experiments e ON r.exp_id=e.exp_id WHERE e.name LIKE ? "
                                   "AND r.run_id BETWEEN 950 AND 1026 AND r.parameters LIKE 'time_param%'", ("%%drive%su%%" % drive,))]
    if not rid:
        print(drive, "not found"); continue
    t = con.execute("SELECT result_table_name FROM runs WHERE run_id=?", (rid[0],)).fetchone()[0]
    d = np.array(con.execute('SELECT time_param, freq_param, avg_psd FROM "%s" WHERE avg_psd IS NOT NULL' % t).fetchall(), float)
    ts, fs = np.unique(d[:, 0]), np.unique(d[:, 1])
    S = np.full((len(ts), len(fs)), np.nan)
    S[np.searchsorted(ts, d[:, 0]), np.searchsorted(fs, d[:, 1])] = d[:, 2]
    i0 = int(np.argmax(np.nanmean(S, 0)))
    W = S[:, i0 - 3:i0 + 4]; fl = np.nanmedian(S[:, i0 + 40:i0 + 80], 1)[:, None]
    Wz = W - fl
    pk = np.argmax(Wz, 1) - 3
    prof = np.nanmean(Wz / Wz.max(1, keepdims=True), 0)
    print("drive %s uV, run %d: %d bursts x %d bins (%.2f Hz), tone at %.6f MHz" % (drive, rid[0], len(ts), len(fs), np.median(np.diff(fs)), fs[i0] / 1e6))
    print("   mean of per-burst profiles (each normalised to its own max), bins -3..+3: %s" % " ".join("%5.2f" % v for v in prof))
    print("   profile of the burst-averaged spectrum:                                %s" % " ".join("%5.2f" % v for v in np.nanmean(Wz, 0) / np.nanmean(Wz, 0).max()))
    print("   peak bin per burst (offset from the mean peak): %s" % dict(zip(*np.unique(pk, return_counts=True))))
    print("   per-burst peak value: median %.3g, 10-90%% %.3g-%.3g fW/Hz;  per-burst sum over 7 bins / peak: median %.2f"
          % (np.median(Wz.max(1)) * 1e15, *np.percentile(Wz.max(1), [10, 90]) * 1e15, np.median(Wz.sum(1) / Wz.max(1))))
