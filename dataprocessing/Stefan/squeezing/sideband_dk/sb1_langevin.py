"""Driven Duffing + thermal noise (sat_langevin.simulate, rotating frame, no free shape parameters) for three rows, scanning the
fluctuation level ratio = (nbar + 1/2)/n_d. u (Kerr shift) from the row's w_j and the bare detuning dw = f_F - f0 of the undriven DK
fit; Gamma = core width of the measured sidebands (#1: 0.35 kHz; else median Lorentzian+step width of sbN_local.json).
Usage: python sb1_langevin.py <N> <row index> (simulate) | python sb1_langevin.py <N> plot. Writes sbN_lang_<i>.json, sbN_langevin.png."""
import os, sys, json, numpy as np
import sb_dk_fit as SB
sys.path.insert(0, SB.SQ)
import sat_langevin as SL
N = sys.argv[1]; LAB, RATIOS = [l for l in SB.LABELS if l.split()[0] == N][0], (0.03, 0.1, 0.3, 1.0, 3.0)
ROWS = {"3": (0.80, 1.98, 4.10)}.get(N, (0.80, 1.98, 4.92))                         # #3: no weak sideband found at 4.92 mV
G = 0.35 if N == "1" else float(np.median([r["up"]["fits"]["LS"]["p"]["G"] for r in json.load(open(os.path.join(SB.HERE, "sb%s_local.json" % N)))["rows"]
                                           if r["W"] >= 1.8 and not SB.hits_excl(r["w0"], r["W"], SB.excl_of(LAB))]))
hd, rd = SB.rows_csv(LAB)
OUT = lambda i: os.path.join(SB.HERE, "sb%s_lang_%d.json" % (N, i))

if __name__ == "__main__" and sys.argv[2] != "plot":
    i = int(sys.argv[2]); q = [r for r in rd if abs(int(r["drive_uV"]) / 1e3 - ROWS[i]) < 0.01][0]
    u, w0 = float(q["u_kHz"]), float(q["wsat_kHz"]); res = dict(V=ROWS[i], u=u, w0=w0, dw=hd["dw"], G=G, sims=[])
    for rt in RATIOS:
        nu, P, wj = SL.simulate(u, hd["dw"], G, rt, ntraj=128, nseg=4)
        m = np.abs(nu) < 2.5 * w0 + 4; res["sims"].append(dict(ratio=rt, wj=wj, nu=nu[m].tolist(), P=P[m].tolist()))
        print("row %.2f mV u %.2f ratio %.2f done (w_j lin %.2f)" % (ROWS[i], u, rt, wj), flush=True)
    json.dump(res, open(OUT(i), "w"))


def metrics(f, y, w0):
    """strong peak position and height, weak/strong peak ratio, levels outside / inside the strong sideband, core HWHM"""
    ms = np.abs(f - w0) < 1.2; k = np.argmax(np.where(ms, y, -np.inf)); ws, h = f[k], y[k]
    mw = np.abs(f + ws) < 1.2; hw = np.nanmax(np.where(mw, y, np.nan))
    x = f - ws; lev = lambda a, b: np.nanmean(y[(x > a) & (x < b)]) / h
    above = x[(y > h / 2) & (np.abs(x) < 1.5)]
    return dict(ws=ws, h=h, weak=hw / h, out=lev(1.0, 1.6), inn=lev(-1.6, -1.0), hw=(above.max() - above.min()) / 2)


if __name__ == "__main__" and sys.argv[2] == "plot":
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    x, spec, drives, fF, gt, excl = SB.load70(LAB); df = (x - fF) * 1e3
    for a_, b_ in excl:
        spec[:, (df > a_ - 0.3) & (df < b_ + 0.3)] = np.nan
    fig, ax = plt.subplots(2, 3, figsize=(15, 8)); cols = plt.cm.viridis(np.linspace(0, 0.9, len(RATIOS))); tab = []
    for i in range(3):
        R = json.load(open(OUT(i))); w0 = R["w0"]; k = int(np.argmin(np.abs(drives / 1e3 - R["V"])))
        y = spec[k] * 1e15; y = np.where(np.abs(df) < 0.3 * w0, np.nan, y); m = (df > -2.2 * w0 - 2) & (df < 2.2 * w0 + 3)
        cur = [("data", df[m], y[m], "0.35", 1.6)] + [("ratio %.2g" % s["ratio"], np.array(s["nu"]), np.array(s["P"]), c, 1.0)
                                                    for s, c in zip(R["sims"], cols)]
        for nm, f, p, c, lw in cur:
            p = np.where(np.abs(f) < 0.3 * w0, np.nan, p); M = metrics(f, p, w0); tab.append((R["V"], nm, M))
            ax[0, i].plot(f, p / M["h"], color=c, lw=lw, label=nm)
            xx = f - M["ws"]; s = np.abs(xx) < 1.8
            ax[1, i].plot(xx[s], p[s] / M["h"], color=c, lw=lw, label=nm)
        ax[0, i].set(yscale="log", ylim=(3e-3, 2), xlabel=r"$f-f_F$ (kHz)")
        ax[0, i].set_title("#%s %.2f mV, %s, $u$=%.1f kHz, $\\delta\\omega$=%+.2f kHz, $\\Gamma$=%.2f kHz" % (N, R["V"], SB.TMK[N], R["u"], R["dw"], R["G"]), fontsize=9)
        ax[1, i].set(xlabel="outward from the strong sideband's peak (kHz)", ylim=(0, 1.08))
    ax[0, 0].set_ylabel("PSD / strong-sideband peak"); ax[1, 0].set_ylabel("PSD / strong-sideband peak")
    ax[0, 0].legend(fontsize=7, title="Langevin: (n+1/2)/n_d", title_fontsize=7); fig.tight_layout()
    fig.savefig(os.path.join(SB.HERE, "sb%s_langevin.png" % N), dpi=130); plt.close(fig)
    for V, nm, M in tab:
        print("%.2f mV %-11s peak %5.2f kHz  weak/strong %.3f  outside %.3f  inside %.3f  HWHM %.2f kHz" % (V, nm, M["ws"], M["weak"], M["out"], M["inn"], M["hw"]))
