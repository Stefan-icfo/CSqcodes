"""#1 repeat ladder (v2 runs 1120-1175, 'drive..u_rep1/rep2': 700 bursts = 540 s each, ~8 h after the #1 ladder, same gates, rep1 and
rep2 back to back): shape numbers of burst_slices per run and per 140-burst segment (= one #1 run length), errors from 10-burst blocks.
Within a run: 5 segments; rep1 vs rep2 (same drive, no drive change in between); #1 ladder vs repeats at the same drive; second
differences between drives. 3.42 mV excluded. usage: python burst_rep.py -> burst_rep.json"""
import os, re, json, numpy as np
import burst_view as BV
from burst_slices import metrics, center, second_diff, NAMES
blkerr = lambda m, k, n: float(np.std(m[k], ddof=1) / np.sqrt(n))
out = []
for rid, nm in BV.q("SELECT r.run_id, e.name FROM runs r JOIN experiments e ON r.exp_id=e.exp_id WHERE r.run_id BETWEEN 1120 AND 1175 "
                    "AND r.parameters LIKE 'time_param%' ORDER BY r.run_id"):
    drv, rep = map(int, re.search(r"drive(\d+)u_rep(\d)", nm).groups())
    if drv == 3418:
        continue
    fs, S = BV.load(rid); df = (fs - fs[np.argmax(S.mean(0))]) / 1e3
    Sg = S - BV.B; Sg -= np.median(Sg[:, (np.abs(df) > 90) & (np.abs(df) < 110)], 1)[:, None]; M = Sg.mean(0)
    ys = np.convolve(M, np.ones(5) / 5, "same"); w = center(M, df, float(df[df > 0.7][np.argmax(ys[df > 0.7])]))
    nb = len(Sg) // 10 * 10; blk = metrics(Sg[:nb].reshape(-1, 10, len(df)).mean(1), df, w)[0]; run = metrics(M, df, w)[0]
    seg = [metrics(Sg[i:i + 140].mean(0), df, w)[0] for i in range(0, 700, 140)]
    sb = [metrics(Sg[i:i + 140].reshape(14, 10, -1).mean(1), df, w)[0] for i in range(0, 700, 140)]
    o = dict(V=drv / 1e3, rep=rep, rid=rid, w=w, **{k: dict(run=float(run[k][0]), err=blkerr(blk, k, nb // 10), seg=[float(s[k][0]) for s in seg],
                                                         seg_err=[blkerr(b, k, 14) for b in sb]) for k in NAMES})
    out.append(o); print("%.2f mV rep%d (run %d): " % (o["V"], rep, rid) + "  ".join("%s %.4g+-%.2g" % (k, o[k]["run"], o[k]["err"]) for k in NAMES), flush=True)
L1 = json.load(open(os.path.join(BV.HERE, "burst_slices.json")))["rows"]; ref = {round(o["V"], 2): o for o in L1}
R1, R2 = ([o for o in out if o["rep"] == r] for r in (1, 2)); S1, S2 = second_diff(R1), second_diff(R2); S0 = second_diff(L1)
summ = {}
for k in NAMES:
    wi = [np.mean(((np.array(o[k]["seg"]) - np.mean(o[k]["seg"])) / np.array(o[k]["seg_err"])) ** 2) * 5 / 4 for o in out]
    zr = [(a[k]["run"] - b[k]["run"]) / np.hypot(a[k]["err"], b[k]["err"]) for a, b in zip(R1, R2)]
    z1 = [(ref[round(a["V"], 2)][k]["run"] - (a[k]["run"] + b[k]["run"]) / 2) / np.hypot(ref[round(a["V"], 2)][k]["err"], np.hypot(a[k]["err"], b[k]["err"]) / 2)
          for a, b in zip(R1, R2)]
    q = lambda S: np.array(S[k]["d2"]) / np.array(S[k]["s2"])
    summ[k] = dict(within=float(np.mean(wi)), rep_z=float(np.sqrt(np.mean(np.square(zr)))), l1_z=float(np.sqrt(np.mean(np.square(z1)))),
                   chi_1=S0[k]["chi2"], chi_r1=S1[k]["chi2"], chi_r2=S2[k]["chi2"], c_r12=float(np.corrcoef(q(S1), q(S2))[0, 1]),
                   c_1r=float(np.corrcoef(q(S0), (q(S1) + q(S2)) / 2)[0, 1]), zr=[float(v) for v in zr], z1=[float(v) for v in z1])
    print("%-30s within 540-s runs: 5 segments chi2/dof %.1f | rep1 vs rep2 z rms %.1f | #1 (8 h earlier) vs reps z rms %.1f | "
          "between drives chi2/dof: #1 %.1f, rep1 %.1f, rep2 %.1f | wiggle corr rep1-rep2 %+.2f, #1-reps %+.2f" % (
              NAMES[k], summ[k]["within"], summ[k]["rep_z"], summ[k]["l1_z"], summ[k]["chi_1"], summ[k]["chi_r1"], summ[k]["chi_r2"], summ[k]["c_r12"], summ[k]["c_1r"]))
json.dump(dict(rows=out, summary=summ, between=dict(rep1=S1, rep2=S2, l1=S0)), open(os.path.join(BV.HERE, "burst_rep.json"), "w"), indent=1)
