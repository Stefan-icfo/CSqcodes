"""#1: intermittent heating as a mixture of a cold and a hot Duffing state? Fit each row's spectrum around the strong sideband
(f - fF from w_j - 4 to w_j + 2.5 kHz, tone side included) with a non-negative combination of a cold Langevin spectrum (fluctuation level
0.03 or 0.1) and a hot one (0.3, 1 or 3) from sb1_lang_<i>.json, plus a constant. Reports the best pair and its inside/outside levels."""
import os, json, itertools, numpy as np
from scipy.optimize import nnls
import sb_dk_fit as SB
x, spec, drives, fF, gt, excl = SB.load("1 v2 951"); df = (x - fF) * 1e3
for i in range(3):
    L = json.load(open(os.path.join(SB.HERE, "sb1_lang_%d.json" % i))); k = int(np.argmin(np.abs(drives / 1e3 - L["V"]))); y = spec[k] * 1e15
    sims = {s["ratio"]: (np.array(s["nu"]), np.array(s["P"])) for s in L["sims"]}
    pk = df[np.argmax(np.where(np.abs(df - L["w0"]) < 1.2, y, -np.inf))]
    m = (df > pk - 4) & (df < pk + 2.5) & (np.abs(df) > 0.4); xx, yy = df[m], y[m]
    lev = lambda f, a, b: float(np.mean(f[(xx - pk > a) & (xx - pk < b)]))
    best = None
    for rc, rh in itertools.product((0.03, 0.1), (0.3, 1.0, 3.0)):
        A = np.array([np.interp(xx, *sims[rc]), np.interp(xx, *sims[rh]), np.ones_like(xx)]).T
        sg = np.maximum(yy, np.percentile(yy, 10)); c, res = nnls(A / sg[:, None], yy / sg)
        fit = A @ c; ch = float(np.sum(((yy - fit) / sg) ** 2)) / (len(yy) - 3)
        if best is None or ch < best[0]:
            best = (ch, rc, rh, c, fit)
    A0 = np.array([np.interp(xx, *sims[0.03]), np.ones_like(xx)]).T; sg = np.maximum(yy, np.percentile(yy, 10))
    c0, _ = nnls(A0 / sg[:, None], yy / sg); ch0 = float(np.sum(((yy - A0 @ c0) / sg) ** 2)) / (len(yy) - 2)
    ch, rc, rh, c, fit = best; h = yy.max()
    print("%.2f mV: cold only chi2/dof %.2f | best cold %.2g + hot %.2g: chi2/dof %.2f | levels / peak, data vs mixture: "
          "outside %.2f vs %.2f, inside %.2f vs %.2f, between tone and sideband %.2f vs %.2f" % (
              L["V"], ch0, rc, rh, ch, lev(yy, 1.0, 1.6) / h, lev(fit, 1.0, 1.6) / h, lev(yy, -1.6, -1.0) / h, lev(fit, -1.6, -1.0) / h,
              lev(yy, -3.5, -2.0) / h, lev(fit, -3.5, -2.0) / h))
