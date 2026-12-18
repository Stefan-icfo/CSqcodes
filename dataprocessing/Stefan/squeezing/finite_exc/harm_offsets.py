"""Offset test for the curved line near 2 w_j (handoff Stage A): per resolved row, the position of the high-pass maximum in
u = x/w_j within 1.6 < u < 2.4 (3-bin smoothed) and its height; rows grouped in threes for #1, #4 (weak), single rows for #7.
Reuses the high-pass / masking of harmonics.py. usage: python harm_offsets.py 1 4 7 -> out_v1/harm_offsets.json"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [os.path.join(HERE, "..", "sideband_dk"), os.path.join(HERE, "..")]
import sb_dk_fit as SB

rm = lambda y, k: np.array([np.median(y[max(0, i - k):i + k + 1]) for i in range(len(y))])
U = np.arange(0.6, 3.0001, 0.005); res = {}
for n in sys.argv[1:] or ["1", "4", "7"]:
    LAB = [l for l in SB.LABELS if l.split()[0] == n][0]; x, sp, drives, fF, gt, excl = SB.load70(LAB); x = (x - fF) * 1e3; sp = np.asarray(sp) * 1e15
    rd = SB.rows_csv(LAB)[1]; W = {int(float(q["drive_uV"])): float(q["wsat_kHz"]) for q in rd if float(q["wsat_kHz"]) >= 2.0 and q.get("valid", "0") in ("1", "1.0", "True")}
    if n in ("1", "3", "4", "6"):                                        # group A: 3.42 mV excluded (user rule)
        W.pop(3418, None)
    Rw = []
    for k in range(len(drives)):
        y = sp[k]; sg = rm(np.abs(np.diff(y, append=y[-1])), 10) / 0.6745 / np.sqrt(2); Rw.append((y - rm(y, 20)) / np.maximum(sg, 1e-6))
    Rw = np.array(Rw); rows = [k for k, d in enumerate(drives) if int(d) in W]
    fm = np.convolve(rm(np.median(Rw[rows], 0), 0) > 2.5, np.ones(5), "same") > 0; Rm = np.where(fm[None, :], np.nan, Rw)
    g = 1 if n == "7" else 3; out = []
    for i in range(0, len(rows) - g + 1, g):
        ks = rows[i:i + g]; prof = np.nanmean([np.interp(U * W[int(drives[k])], x, Rm[k], left=np.nan, right=np.nan) for k in ks], 0)
        sm = np.convolve(np.nan_to_num(prof), np.ones(3) / 3, "same"); j = (U > 1.6) & (U < 2.4); jj = np.argmax(np.where(j, sm, -9))
        j1 = np.argmax(np.where((U > 0.8) & (U < 1.2), sm, -9))                    # main peak located the same way
        p1 = np.nanmean([np.interp(U * W[int(drives[k])], x, Rm[k]) for k in ks], 0)
        out.append(dict(drives_mV=[float(drives[k]) / 1e3 for k in ks], w=[W[int(drives[k])] for k in ks], u2=float(U[jj]), h2=float(sm[jj]), u1=float(U[j1]), ratio=float(U[jj] / U[j1]),
                        x2_kHz=float(U[jj] * np.mean([W[int(drives[k])] for k in ks]))))
        print("#%s %-22s w_j %-18s main at u = %.3f; line near 2w_j at u = %.3f, ratio %.3f (x = %.2f kHz), height %.1f sigma" % (
            n, ",".join("%.2f" % (drives[k] / 1e3) for k in ks), ",".join("%.2f" % W[int(drives[k])] for k in ks), U[j1], U[jj], U[jj] / U[j1], out[-1]["x2_kHz"], sm[jj]), flush=True)
    res[n] = out
json.dump(res, open(os.path.join(HERE, "out_v1", "harm_offsets.json"), "w"), indent=1)
