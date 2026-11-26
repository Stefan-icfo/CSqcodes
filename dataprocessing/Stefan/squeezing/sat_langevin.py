"""Forward model, no free parameters: the driven Duffing in the rotating frame with thermal noise, at each row's own
measured u = K n_d, dw, Gamma, n_d and nbar.  Scaled amplitudes (driven amplitude = 1), angular frequencies in rad/ms:
  dx1 = [-G x1 + (u r^2 - dw) x2] dt + sqrt(2D) dW1,   dx2 = [-G x2 - (u r^2 - dw) x1 + f] dt + sqrt(2D) dW2,
  f = sqrt((u - dw)^2 + G^2) (damped fixed point at r = 1),  2D/G = (nbar + 1/2)/n_d  (undriven <r^2> = thermal/driven).
Spectrum of z = x1 - i x2 (mean removed): +nu sits at f_F + nu in the lab ([H] convention; the free Kerr precession of a
hardening mode lands at +nu).  Stochastic Heun, many trajectories in parallel, Welch-averaged."""
import os, csv, json, numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
TWO_PI = 2 * np.pi


def simulate(u_kHz, dw_kHz, G_kHz, ratio, seg_ms=None, nseg=3, ntraj=128, seed=1):
    u, dw, G = TWO_PI * u_kHz, TWO_PI * dw_kHz, TWO_PI * G_kHz
    D = 0.5 * G * ratio
    f = np.sqrt((u - dw) ** 2 + G ** 2)
    wj = np.sqrt(max((u - dw) * (3 * u - dw), 1e-9))
    wmax = wj + abs(dw) + u * (1 + 4 * ratio)                      # fastest precession reached by thermal orbits
    dt = 0.02 / wmax
    seg_ms = seg_ms or 8.0 / G_kHz                                 # resolution Gamma/8
    nrec = int(np.ceil(seg_ms / dt))
    dec = max(1, int(np.floor((1 / (2.4 * (wmax / TWO_PI))) / dt)))  # record interval: Nyquist above wmax
    rng = np.random.default_rng(seed)
    x1 = np.full(ntraj, (u - dw) / np.sqrt((u - dw) ** 2 + G ** 2)); x2 = G / (u - dw) * x1
    sq = np.sqrt(2 * D * dt)

    def drift(a, b):
        w = u * (a * a + b * b) - dw
        return -G * a + w * b, -G * b - w * a + f

    for _ in range(int(5 / G / dt)):                               # settle: 5 decay times
        n1, n2 = rng.standard_normal(ntraj) * sq, rng.standard_normal(ntraj) * sq
        d1, d2 = drift(x1, x2); p1, p2 = x1 + d1 * dt + n1, x2 + d2 * dt + n2
        e1, e2 = drift(p1, p2); x1, x2 = x1 + 0.5 * (d1 + e1) * dt + n1, x2 + 0.5 * (d2 + e2) * dt + n2
    nsamp = nrec // dec
    psd = None
    for _ in range(nseg):
        Z = np.empty((nsamp, ntraj), complex); acc1 = np.zeros(ntraj); acc2 = np.zeros(ntraj); j = 0; c = 0
        for i in range(nsamp * dec):
            n1, n2 = rng.standard_normal(ntraj) * sq, rng.standard_normal(ntraj) * sq
            d1, d2 = drift(x1, x2); p1, p2 = x1 + d1 * dt + n1, x2 + d2 * dt + n2
            e1, e2 = drift(p1, p2); x1, x2 = x1 + 0.5 * (d1 + e1) * dt + n1, x2 + 0.5 * (d2 + e2) * dt + n2
            acc1 += x1; acc2 += x2; c += 1
            if c == dec:                                            # boxcar-averaged sample (anti-alias)
                Z[j] = (acc1 - 1j * acc2) / dec; acc1[:] = 0; acc2[:] = 0; c = 0; j += 1
        Z -= Z.mean(0)
        win = np.hanning(nsamp)[:, None]
        F = np.fft.fftshift(np.fft.fft(Z * win, axis=0), axes=0)
        P = (np.abs(F) ** 2).mean(1)
        psd = P if psd is None else psd + P
    nu = np.fft.fftshift(np.fft.fftfreq(nsamp, d=dec * dt))        # 1/ms = kHz, ordinary frequency
    return nu, psd / nseg, wj / TWO_PI


def linear(nu_kHz, u_kHz, dw_kHz, G_kHz):
    """exact linearised spectrum of z about the driven state, i.e. [H] without the two-Lorentzian approximation (arb. units)"""
    u, dw, G = TWO_PI * u_kHz, TWO_PI * dw_kHz, TWO_PI * G_kHz
    x1 = (u - dw) / np.sqrt((u - dw) ** 2 + G ** 2); x2 = G / (u - dw) * x1
    J = np.array([[-G + 2 * u * x1 * x2, u - dw + 2 * u * x2 ** 2], [-(u - dw) - 2 * u * x1 ** 2, -G - 2 * u * x1 * x2]])
    R = np.linalg.inv(1j * TWO_PI * np.asarray(nu_kHz)[:, None, None] * np.eye(2) - J)
    return (np.abs(np.einsum("i,nij->nj", np.array([1, -1j]), R)) ** 2).sum(1)


def rows_for(lab, nmax=3):
    L = open(os.path.join(HERE, "rowdata", "rows_%s.csv" % lab.replace(" ", "_"))).read().splitlines()
    hdr = L[0]
    G = float(hdr.split("Gamma=")[1].split()[0]); dw = float(hdr.split("dw=")[1].split()[0])
    nb = float(hdr.split("nbar=")[1]) + 0.5
    R = [r for r in csv.DictReader(L[1:]) if r["valid"] in ("1", "1.0", "True") and float(r["wsat_kHz"]) > 4 * float(r["Gsat_kHz"])]
    R = sorted(R, key=lambda r: float(r["drive_uV"]))
    idx = np.unique(np.linspace(0, len(R) - 1, min(nmax, len(R))).astype(int))
    return G, dw, nb, [R[i] for i in idx]


if __name__ == "__main__":
    import sys, time
    labs = sys.argv[1:] or ["4 v4 152"]
    out = {}
    for lab in labs:
        G, dw, nb, R = rows_for(lab)
        out[lab] = []
        for r in R:
            t0 = time.time()
            u, nd = float(r["u_kHz"]), float(r["n_d"])
            nu, P, fj = simulate(u, dw, G, nb / nd)
            out[lab].append(dict(drive=float(r["drive_uV"]), u=u, nd=nd, ratio=nb / nd, w_meas=float(r["wsat_kHz"]), w_sim=fj,
                                 nu=nu.tolist(), P=P.tolist()))
            print("%-12s %6.0f uV  u %.2f  n_d %.1f  ratio %.2f  w meas %.2f sim %.2f kHz  (%.0f s)" % (
                lab, float(r["drive_uV"]), u, nd, nb / nd, float(r["wsat_kHz"]), fj, time.time() - t0), flush=True)
        json.dump(out[lab], open(os.path.join(HERE, "rowdata", "langevin_%s.json" % lab.replace(" ", "_")), "w"))


def sim_steps(sim, G, skirt_kHz=3.0, a=3.0, b=8.0):
    """the data's step metric applied to a simulated spectrum: strong side = the larger satellite"""
    nu, P, w = np.array(sim["nu"]), np.array(sim["P"]), sim["w_sim"]
    hts = {s: np.interp(s * w, nu, P) for s in (+1, -1)}
    ss = +1 if hts[+1] >= hts[-1] else -1
    cut = max(skirt_kHz, 4 * G)
    r = {"strong_side": ss, "ratio_hw": hts[ss] / max(hts[-ss], 1e-30)}
    for nm, s in (("strong", ss), ("weak", -ss)):
        u = s * nu - w
        o = (u > a * G) & (u < b * G); i = (u < -a * G) & (u > -b * G) & (np.abs(nu) > cut); c = np.abs(u) < 0.3 * G
        if o.sum() < 3 or i.sum() < 3 or c.sum() < 1:
            r[nm] = np.nan; continue
        lo, li = np.median(P[o]), np.median(P[i]); A = np.mean(P[c]) - 0.5 * (lo + li)
        r[nm] = (lo - li) / A if A > 0 else np.nan
    return r
