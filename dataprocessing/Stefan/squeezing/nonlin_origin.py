"""Order-of-magnitude estimates of K for each candidate origin (memo section 'Possible origins of K').
Resonating segment L = 0.8 um, single-wall tube d = 1-2 nm (1.5 nominal); graphene constants [Lee 2008]."""
import numpy as np
from scipy.optimize import brentq

hb, h, kB, e0 = 1.054571817e-34, 6.62607015e-34, 1.380649e-23, 8.8541878128e-12
E2, S2, D2 = 340.0, 7.6e-7, -690.0
L = 0.8e-6


def dev(d, f0):
    rho, EA, EI = np.pi * d * S2, np.pi * d * E2, E2 * np.pi * d ** 3 / 8
    m, w = rho * L / 2, 2 * np.pi * f0
    k1, k3 = m * w ** 2, EA * np.pi ** 4 / (8 * L ** 3)
    T = rho * (2 * L * f0) ** 2 - EI * (np.pi / L) ** 2
    return dict(d=d, f0=f0, rho=rho, EA=EA, EI=EI, m=m, w=w, k1=k1, k3=k3, T=T, eps=T / EA,
                K=3 * hb * k3 / (4 * m ** 2 * w ** 2) / (2 * np.pi), xz=np.sqrt(hb / (2 * m * w)),
                fb=22.37 / (2 * np.pi) * np.sqrt(EI / (rho * L ** 4)))


def clamped(p):
    """K for the clamped-clamped beam-string mode (bending kept) instead of sin(pi z/L): solve for T at the measured f0"""
    rho, EI, w = p["rho"], p["EI"], p["w"]
    def ab(th):
        b = 2 * th / L; T = (rho * w ** 2 - EI * b ** 4) / b ** 2
        return np.sqrt(b ** 2 + T / EI), b, T
    g = lambda th: (lambda a, b, T: a * np.tanh(a * L / 2) + b * np.tan(th))(*ab(th))
    th = brentq(g, np.pi / 2 + 1e-9, 2.3650)
    a, b, T = ab(th)
    z = np.linspace(-L / 2, L / 2, 20001)
    phi = np.cosh(a * z) / np.cosh(a * L / 2) - np.cos(b * z) / np.cos(b * L / 2); phi /= phi[10000]
    dphi = np.gradient(phi, z)
    m, I1 = rho * np.trapz(phi ** 2, z), np.trapz(dphi ** 2, z)
    k3 = p["EA"] * I1 ** 2 / (2 * L)
    return 3 * hb * k3 / (4 * m ** 2 * w ** 2) / (2 * np.pi), T


def cder(hg, d, n):
    """n-th derivative of the cylinder-over-plane capacitance per length, c = 2 pi e0 / arccosh(2(h-x)/d), towards the gate"""
    c = lambda s: 2 * np.pi * e0 / np.arccosh(2 * s / d)
    s, dl = hg, hg / 100
    st = {1: [(1, .5), (-1, -.5)], 2: [(1, 1), (0, -2), (-1, 1)], 3: [(2, .5), (1, -1), (-1, 1), (-2, -.5)],
          4: [(2, 1), (1, -4), (0, 6), (-1, -4), (-2, 1)]}[n]
    return (-1) ** n * sum(cf * c(s + k * dl) for k, cf in st) / dl ** n


if __name__ == "__main__":
    print("== intrinsic: geometric (sin mode) and clamped-mode correction")
    for f0 in (140e6, 152e6):
        for d in (1e-9, 1.5e-9, 2e-9):
            p = dev(d, f0); Kc, Tc = clamped(p)
            print("f0 %.0f MHz d %.1f nm: m %.3g kg  T %.0f pN (clamped %.0f)  eps0 %.2e  k1 %.3g  k3 %.3g  xzpf %.2f pm  f_beam %.1f MHz"
                  "  K_geom %.0f Hz (clamped mode %.0f Hz, x%.2f)" % (f0 / 1e6, d * 1e9, p["m"], p["T"] * 1e12, Tc * 1e12, p["eps"], p["k1"],
                                                                    p["k3"], p["xz"] * 1e12, p["fb"] / 1e6, p["K"], Kc, Kc / p["K"]))
    p = dev(1.5e-9, 140e6)
    for Lx in (1.0e-6, 1.5e-6):
        print("  L = %.1f um -> K_geom x%.3f = %.1f Hz" % (Lx * 1e6, (L / Lx) ** 5, p["K"] * (L / Lx) ** 5))
    print("  L for K = 14 / 8 Hz: %.2f / %.2f um" % (L * (p["K"] / 14) ** .2 * 1e6, L * (p["K"] / 8) ** .2 * 1e6))
    print("== material: 2(D/E)eps0 = %.2e ; sextic at n=830: eps_dyn %.2e" % (
        2 * D2 / E2 * p["eps"], np.pi ** 2 * 4 * 830 * p["xz"] ** 2 / (4 * L ** 2)))
    print("== capacitive (d 1.5 nm, f0 140 MHz), per V^2")
    sn = {2: .5, 3: 4 / (3 * np.pi), 4: 3 / 8}
    for hg in (100e-9, 200e-9, 300e-9):
        c1, c2, c3, c4 = (cder(hg, p["d"], n) for n in (1, 2, 3, 4))
        C2, C3, C4 = (c * L * sn[n] for c, n in ((c2, 2), (c3, 3), (c4, 4)))
        dk1, k2c, k3c = -C2 / 2, -C3 / 4, -C4 / 12
        F = 0.5 * c1 * 2 * L / np.pi                                   # static mode force per V^2
        sag = lambda V: brentq(lambda X: p["k1"] * X + p["k3"] * X ** 3 - F * V ** 2, 0, 1e-6)
        r = lambda V: 10 * p["k3"] * sag(V) ** 2 / (p["k1"] + 3 * p["k3"] * sag(V) ** 2)
        Vf = brentq(lambda V: r(V) - 1, 1e-3, 50)
        print("h %3.0f nm: c1 %.3g c2 %.3g c3 %.3g c4 %.3g | dk1/k1 %.2e  k2cap %.3g  k3cap/k3 %.2e | sag at 1 V %.2f nm (linear %.2f),"
              " r(1V) %.2f, df0/f0(1V) %.2e | flip at %.2f V: sag %.2f nm, df0/f0 %.1f%%" % (
                  hg * 1e9, c1, c2, c3, c4, dk1 / p["k1"], k2c, k3c / p["k3"], sag(1) * 1e9, F / p["k1"] * 1e9, r(1),
                  np.sqrt(1 + 3 * p["k3"] * sag(1) ** 2 / p["k1"]) - 1, Vf, sag(Vf) * 1e9,
                  100 * (np.sqrt(1 + 3 * p["k3"] * sag(Vf) ** 2 / p["k1"]) - 1)))
        print("        tension/softening ratio at 1 V: %.1f ;  Sapmaz gate-only tension at 1 V: %.0f pN" % (
            3 * p["k3"] * sag(1) ** 2 / abs(dk1), (p["EA"] * (0.5 * c1) ** 2 * L ** 2 / 24) ** (1 / 3) * 1e12))
    print("  x_flip = sqrt(k1/10k3) = %.2f nm = %.3f L sqrt(eps0)" % (np.sqrt(p["k1"] / (10 * p["k3"])) * 1e9,
                                                                    np.sqrt(p["k1"] / (10 * p["k3"])) / (L * np.sqrt(p["eps"]))))
    for dfrac in (0.015, 0.036):
        s = (1 + dfrac) ** 2 - 1
        print("  f0 stable to %.1f%% -> 3k3xs^2/k1 <= %.3f -> sag term r <= %.2f" % (100 * dfrac, s, 10 * s / (3 * (1 + s))))
    print("== charge transitions: own-pull bounds  K <= h df^2/kT (x pi lifetime),  K <= pi (df/f0) Gamma")
    G = dict(A=(49e3, .034, 138e6, 420), C=(134e3, .137, 141.8e6, 2600), B=(10e3, .139, 151.2e6, 134),
             v39n=(10e3, .200, 151.5e6, 300), v39b=(58e3, .200, 153.1e6, 1000))
    for k, (df, T, f0, Gm) in G.items():
        print("  sensor %-5s pull %3.0f kHz: K <= %.3g Hz (x pi %.3g) ; damping bound %.3g Hz" % (
            k, df / 1e3, h * df ** 2 / (kB * T), np.pi * h * df ** 2 / (kB * T), np.pi * df / f0 * Gm))
    meas = [("#1", 2796, 470, 138e6), ("#3", 239, 377, 138e6), ("#4", 469, 400, 138e6), ("#5", 585, 450, 138e6),
            ("#6", 1552, 450, 138e6), ("#7 B", 14.2, 134, 151.2e6), ("#8 C", 73.4, 2499, 141.8e6), ("#9 C", 79.1, 2702, 141.8e6),
            ("#10 D", 98, 775, 136.8e6), ("v39n", 8, 300, 151.5e6)]
    for lab, K, Gm, f0 in meas:
        print("  %-6s K/Gamma %.3f -> own pull >= K f0/(pi Gamma) = %.3g MHz (%.2f%% of f0); K_geom(f0)/K = %.2f" % (
            lab, K / Gm, K * f0 / (np.pi * Gm) / 1e6, 100 * K / (np.pi * Gm), dev(1.5e-9, f0)["K"] / K))
    print("== cross-Kerr, other polarisation: (2/3) K_geom = %.0f Hz" % (2 / 3 * p["K"]))
    # sag reading K = Kg0 q (10q-7)/3, q = (f00/f0)^2 ; B against C (same cooldown) fixes f00 and Kg0
    KB, KC, fB, fC = 14.2, (73.4 + 79.1) / 2, 151.197, 141.82
    qq = lambda f00, f0: (f00 / f0) ** 2
    f00 = brentq(lambda f: qq(f, fC) * (10 * qq(f, fC) - 7) / (qq(f, fB) * (10 * qq(f, fB) - 7)) - KC / KB, fB * np.sqrt(.7) + 1e-6, fC * .999)
    Kg0 = KC / (qq(f00, fC) * (10 * qq(f00, fC) - 7) / 3)
    print("== sag, B vs C: f00 %.1f MHz, Kg0 %.0f Hz; L implied %.2f-%.2f um" % (f00, Kg0, *[L * (K / Kg0) ** .2 * 1e6 for K in (
        dev(2e-9, f00 * 1e6)["K"], clamped(dev(1.5e-9, f00 * 1e6))[0])]))
    print("== LaTeX rows: device table")
    for d in (1e-9, 1.5e-9, 2e-9):
        q = dev(d, 140e6); Kc, Tc = clamped(q)
        print(r"$%.1f$ & $%.2f$ & $%.0f$ & $%.2f$ & $%.2f$ & $%.2f$ & $%.1f$ & $%.0f$ & $%.0f$ & $%.0f$\\" % (
            d * 1e9, q["m"] * 1e21, Tc * 1e12, Tc / q["EA"] * 1e4, q["k1"] * 1e3, q["k3"] * 1e-13, q["xz"] * 1e12, q["fb"] / 1e6, q["K"], Kc))
    print("== LaTeX rows: per dataset")
    for lab, g, f0, K, Gm in [("1", "A", 137.976, 2796, 470), ("3", "A", 137.985, 239, 377), ("4", "A", 137.985, 469, 400),
                              ("5", "A", 137.982, 585, 450), ("6", "A", 137.982, 1552, 450), ("7", "B", 151.197, 14.2, 134),
                              ("8", "C", 141.801, 73.4, 2499), ("9", "C", 141.837, 79.1, 2702), ("10", "D", 136.782, 98, 775),
                              ("v39", "--", 151.5, 8, 300)]:
        Kg = clamped(dev(1.5e-9, f0 * 1e6))[0]; r = 1 - K / Kg
        sg = "$%.3f$ & $%.0f$" % (1 / np.sqrt(1 - .3 * r), f0 * np.sqrt(1 - .3 * r)) if 0 <= r < 1 else r"\multicolumn{2}{c}{$K^+>K_{\rm geom}$}"
        print(r"%s & %s & $%.1f$ & $%s$ & $%.0f$ & $%.2f$ & $%.0f$ & $%.2f$ & %s & $%s$\\" % (
            ("\\#" + lab) if lab[0].isdigit() else lab, g, f0, ("%.1f" if K < 20 else "%.0f") % K, Gm, K / Gm, Kg, K / Kg, sg, ("%.0f" if K / Gm > .3 else "%.1f") % (100 * K / (np.pi * Gm))))
