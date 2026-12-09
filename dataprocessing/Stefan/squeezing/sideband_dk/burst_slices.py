"""#1: are subsequent slices more different than the bursts within a slice? Per slice (= mean of its 140 bursts, ~97 s) shape numbers on a
common outward axis x (strong: f - f_F - w_j, weak: -(f - f_F) - w_j; spectra interpolated, so no bin-edge jitter); within-run error from
14 blocks of 10 bursts; split-half z (bursts 0-69 vs 70-139); first block after the drive change vs the rest; between slices: second
difference of ln(number) in ln V against the within-run errors. 3.42 mV excluded (contaminated).
usage: python burst_slices.py -> burst_slices.json"""
import os, json, numpy as np
import burst_view as BV
XS = np.round(np.arange(-2.5, 2.5001, 0.0704), 4)
BAND = dict(core=(-0.4, 0.4), inner=(-1.5, -0.4), outer=(0.4, 2.0))
NAMES = dict(R="R (cores)", up_in="strong inner flank / core", up_out="strong outer shoulder / core", lo_in="weak inner flank / core",
             lo_out="weak outer flank / core", tone="tone / strong core", core="core power", cen="strong centroid")


def center(S, df, w):
    """continuous centre of the strong sideband (centroid of the interpolated core, iterated from the bin-quantised peak w)"""
    for _ in range(4):
        up = np.interp(XS + w, df, S); c = np.abs(XS) <= 0.4; w = float(w + (up[c] * XS[c]).sum() / up[c].sum())
    return w


def metrics(Sg, df, w):
    """shape numbers of one spectrum (or of each row of a block of spectra), bands centred on w (use center());
    cen = absolute centroid of the strong core (kHz)"""
    Sg = np.atleast_2d(Sg); up = np.array([np.interp(XS + w, df, s) for s in Sg]); lo = np.array([np.interp(-(XS + w), df, s) for s in Sg])
    sm = lambda y, b: y[:, (XS > BAND[b][0] - 1e-9) & (XS <= BAND[b][1] + 1e-9)].sum(1); c = np.abs(XS) <= 0.4
    return dict(R=sm(up, "core") / sm(lo, "core"), up_in=sm(up, "inner") / sm(up, "core"), up_out=sm(up, "outer") / sm(up, "core"),
                lo_in=sm(lo, "inner") / sm(lo, "core"), lo_out=sm(lo, "outer") / sm(lo, "core"),
                tone=Sg[:, np.abs(df) < 0.3].sum(1) / sm(up, "core"), core=sm(up, "core") + sm(lo, "core"),
                cen=w + (up[:, c] * XS[c]).sum(1) / up[:, c].sum(1)), up, lo


def second_diff(rows):
    """d2 of ln(number) against linear interpolation of the neighbours in ln V, and its error from the within-run errors"""
    lv = np.log([o["V"] for o in rows]); a = (lv[2:] - lv[1:-1]) / (lv[2:] - lv[:-2]); res = {}
    for k in NAMES:
        m, e = np.log([o[k]["run"] for o in rows]), np.array([o[k]["err"] / o[k]["run"] for o in rows])
        d2 = m[1:-1] - a * m[:-2] - (1 - a) * m[2:]; s2 = np.sqrt(e[1:-1] ** 2 + (a * e[:-2]) ** 2 + ((1 - a) * e[2:]) ** 2)
        res[k] = dict(chi2=float(np.mean((d2 / s2) ** 2)), d2=d2.tolist(), s2=s2.tolist(), V=[o["V"] for o in rows[1:-1]])
    return res


if __name__ == "__main__":
    out = []
    for r in BV.W:
        drv = int(round(r["V"] * 1e3))
        if drv == 3418:
            continue
        D = BV.bursts(drv); Sg, df = D["Sg"], D["df"]; w = center(Sg.mean(0), df, D["w"])
        run, up, lo = metrics(Sg.mean(0), df, w); blk = metrics(Sg[:140].reshape(14, 10, -1).mean(1), df, w)[0]
        hv = [metrics(Sg[a:b].mean(0), df, w)[0] for a, b in ((0, 70), (70, 140))]
        o = dict(V=r["V"], w=w, rid=D["rid"], up=up[0].tolist(), lo=lo[0].tolist(),
                 h1=[metrics(Sg[:70].mean(0), df, w)[1][0].tolist(), metrics(Sg[:70].mean(0), df, w)[2][0].tolist()],
                 h2=[metrics(Sg[70:].mean(0), df, w)[1][0].tolist(), metrics(Sg[70:].mean(0), df, w)[2][0].tolist()],
                 **{k: dict(run=float(run[k][0]), err=float(blk[k].std(ddof=1) / np.sqrt(14)), blk=blk[k].tolist(),
                           z=float((hv[0][k][0] - hv[1][k][0]) / (blk[k].std(ddof=1) * np.sqrt(2 / 7))),
                           first=float((blk[k][0] - blk[k][1:].mean()) / blk[k][1:].std(ddof=1))) for k in NAMES})
        out.append(o); print("%.2f mV run %d: " % (o["V"], o["rid"]) + "  ".join("%s %.4g+-%.2g" % (k, o[k]["run"], o[k]["err"]) for k in NAMES), flush=True)
    res = second_diff(out); print()
    for k in NAMES:
        z, f, q = np.array([o[k]["z"] for o in out]), np.array([o[k]["first"] for o in out]), np.array(res[k]["d2"]) / np.array(res[k]["s2"])
        res[k].update(zrms=float(np.sqrt(np.mean(z ** 2))), first=float(f.mean()), first_err=float(f.std(ddof=1) / np.sqrt(len(f))))
        print("%-30s between slices chi2/dof %5.1f (worst %+5.1f sigma at %.2f mV) | within: split-half z rms %.1f, first block %+.2f +- %.2f sigma" % (
            NAMES[k], res[k]["chi2"], q[np.argmax(abs(q))], res[k]["V"][np.argmax(abs(q))], res[k]["zrms"], res[k]["first"], res[k]["first_err"]))
    json.dump(dict(XS=XS.tolist(), BAND=BAND, rows=out, between=res), open(os.path.join(BV.HERE, "burst_slices.json"), "w"), indent=1)
