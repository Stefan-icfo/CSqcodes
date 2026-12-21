"""Absolute levels (fW/Hz, far floor removed) beyond the strong sideband (windows outward from its peak) against the undriven line at the
same distances above its edge (half-rise point), and the weights 1-10 kHz beyond / above. 70 Hz bins, fixed lines left out.
Usage: python sb_tail_abs.py [N ...] (default 3 1)."""
import os, sys, numpy as np
import sb_dk_fit as SB
W = ((1.5, 3), (3, 6), (6, 10), (10, 20))
for N in (sys.argv[1:] or ["3", "1"]):
    LAB = [l for l in SB.LABELS if l.split()[0] == N][0]
    x, spec, drives, fF, gt, excl = SB.load70(LAB)
    _, db, bg, ids, tid, _, _ = [d for d in SB.KF.DATASETS if d[0] == LAB][0]
    xt, yt = SB.bin70(*[np.asarray(v) for v in SB.KF.cached(os.path.basename(db)[:-3], db, bg, ids, tid)[3:5]])
    hd, rd = SB.rows_csv(LAB); f0 = hd["f0"]; df = (x - fF) * 1e3; dF = (fF - f0) * 1e3; far = np.abs(df + dF) > 90
    ok = np.abs(np.abs(df) - 15.05) > 0.5
    for a_, b_ in excl:
        ok &= ~((df > a_ - 0.3) & (df < b_ + 0.3))
    du = (xt - f0) * 1e3; Su = yt * 1e15; Su -= np.nanmedian(Su[np.abs(du) > 90]); bw = np.median(np.diff(du)) * 1e3
    sm = np.convolve(Su, np.ones(7) / 7, "same"); i0 = np.argmax(np.where((du > -3) & (du < 6), sm, -np.inf))
    fe = du[np.where((du < du[i0]) & (sm < 0.5 * sm[i0]))[0][-1]]; Wu = np.sum(Su[np.abs(du) < ((SB.SUMW if N == "1" else None) or 80)]) * bw   # #1 in filter mode: +-40 kHz
    lu = lambda a, b: np.nanmean(Su[(du - fe > a) & (du - fe < b)])
    print("#%s undriven: peak %.1f fW/Hz at f-f0 %+.1f kHz, edge %+.2f, total %.0f fW | above edge %s kHz: %s fW/Hz | weight 1-10 kHz above edge %.0f fW" % (
        N, sm[i0], du[i0], fe, Wu, "/".join("%g-%g" % w for w in W), " / ".join("%.2f" % lu(*w) for w in W), np.sum(Su[(du - fe > 1) & (du - fe < 10)]) * bw))
    for q in rd:
        V = int(q["drive_uV"])
        if V not in (795, 1648, 2374, 4102):
            continue
        k = int(np.argmin(np.abs(drives - V))); y = spec[k] * 1e15; y = y - np.nanmedian(y[far]); w0 = float(q["wsat_kHz"])
        p = df[np.argmax(np.where((np.abs(df - w0) < 1.2) & ok, y, -np.inf))]; h = np.interp(p, df, y); xo = df - p
        ld = lambda a, b: np.nanmean(y[(xo > a) & (xo < b) & ok])
        print("   %5d uV w %5.2f peak %6.1f fW/Hz | beyond sb %s kHz: %s fW/Hz | weight 1-10 kHz beyond %.0f fW" % (
            V, w0, h, "/".join("%g-%g" % w for w in W), " / ".join("%.2f" % ld(*w) for w in W), np.nansum(np.where(ok & (xo > 1) & (xo < 10), y, 0)) * bw))
