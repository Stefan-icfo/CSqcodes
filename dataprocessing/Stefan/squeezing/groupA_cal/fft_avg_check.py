"""per spectrum run (read-only sqlite): bin spacing, rbw implied at the tone/peak bin (V_fft_avg_avg^2 / (50 psd)), avg_num
usage: python fft_avg_check.py v2 951 1013 1185   (db suffix, then spectrum run ids; v4_compacted, v5 likewise)"""
import sqlite3, sys, numpy as np
R = r"D:\databases CD12_B5_F4\CD12_B5_F4%s.db"
con = sqlite3.connect("file:%s?mode=ro" % (R % sys.argv[1]).replace("\\", "/"), uri=True)


def col(t, c):
    d = np.array(con.execute('SELECT freq_param, %s FROM "%s" WHERE %s IS NOT NULL' % (c, t, c)).fetchall(), float)
    return d[np.argsort(d[:, 0])]


for rid in map(int, sys.argv[2:]):
    r = con.execute("SELECT result_table_name, exp_id FROM runs WHERE run_id=?", (rid,)).fetchone()
    if r is None:
        print(rid, "missing"); continue
    name = con.execute("SELECT name FROM experiments WHERE exp_id=?", (r[1],)).fetchone()[0]
    try:
        p, v = col(r[0], "avg_avg_psd_nodrive"), col(r[0], "V_fft_avg_avg")
        assert np.array_equal(p[:, 0], v[:, 0])
    except (IndexError, AssertionError, sqlite3.OperationalError) as e:
        print("%5d no paired psd/V data (%s)  %s" % (rid, type(e).__name__, name[:58])); continue
    f, p, v = p[:, 0], p[:, 1], v[:, 1]
    i = int(np.argmax(p)); df = np.median(np.diff(f))
    rbw = v[i] ** 2 / (50 * p[i])
    q = v ** 2 / (50 * p)
    print("%5d n=%6d bin %.4f Hz  rbw@peak %.4f -> avg_num %5.2f  (median %.4f, at 2nd-5th highest bins %s)  peak %+.3f kHz  %s"
          % (rid, len(f), df, rbw, df / rbw, np.median(q), np.round(q[np.argsort(p)[-5:-1]], 4), (f[i] - np.median(f)) / 1e3, name[:58]))
