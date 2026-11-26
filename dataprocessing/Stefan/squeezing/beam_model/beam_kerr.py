"""Stretching (geometric) Kerr coefficient of a tensioned Euler-Bernoulli beam, clamped or hinged, with a static deflection
under local gates and both polarisations (finite differences, all modes kept in the normal form).  K in Hz per phonon."""
import numpy as np
from scipy.optimize import brentq

hb, e0 = 1.054571817e-34, 8.8541878128e-12
E2, S2 = 340.0, 7.6e-7                                    # graphene 2D modulus (N/m), areal mass (kg/m^2)


class Beam:
    def __init__(s, d=1.5e-9, L=0.8e-6, n=400, bc="clamped"):
        s.d, s.L, s.n = d, L, n
        s.rho, s.EA, s.EI = np.pi * d * S2, np.pi * d * E2, E2 * np.pi * d ** 3 / 8
        s.h = h = L / (n + 1); s.x = h * np.arange(1, n + 1)
        s.B = (2 * np.eye(n) - np.eye(n, k=1) - np.eye(n, k=-1)) / h          # int w'v' dx = w.B.v
        D4 = (6 * np.eye(n) - 4 * np.eye(n, k=1) - 4 * np.eye(n, k=-1) + np.eye(n, k=2) + np.eye(n, k=-2)) / h ** 3
        D4[0, 0] = D4[-1, -1] = (7 if bc == "clamped" else 5) / h ** 3
        s.A4 = D4                                         # int w''v'' dx = w.A4.v

    def modes(s, T, G=None):
        """mass-normalised modes of EI w'''' - T w'' (+ sag term (EA/L) G G^T): omega (rad/s), columns phi"""
        Km = s.EI * s.A4 + T * s.B + (0 if G is None else s.EA / s.L * np.outer(G, G))
        w2, v = np.linalg.eigh(Km / (s.rho * s.h))
        return np.sqrt(w2), v / np.sqrt(s.rho * s.h)

    def tension(s, f0):
        return brentq(lambda T: s.modes(T)[0][0] - 2 * np.pi * f0, -0.9 * s.EI * (np.pi / s.L) ** 2, 1e-6)

    def K0(s, T):
        """stretching Kerr of the straight beam, fundamental: K = 3 hbar EA I^2/(16 pi L w^2), I = int phi'^2"""
        w, v = s.modes(T); I = v[:, 0] @ s.B @ v[:, 0]
        return 3 * hb * s.EA * I ** 2 / (16 * np.pi * s.L * w[0] ** 2), w[0] / 2 / np.pi

    def static(s, T0, p):
        """deflection under the load p(x) (N/m) with the stretching tension added self-consistently"""
        sol = lambda T: np.linalg.solve(s.EI * s.A4 + T * s.B, p * s.h)
        g = lambda T: T - T0 - s.EA / (2 * s.L) * (lambda w: w @ s.B @ w)(sol(T))
        T = brentq(g, T0, T0 + 1e-6) if np.any(p) else T0
        return sol(T), T

    def kerr(s, T0, p):
        """in-plane (par) and out-of-plane (perp) fundamental: f (Hz), K (Hz), K of the straight beam at that f, sag share"""
        ws, T = s.static(T0, p); G = s.B @ ws; c = s.EA / s.L
        out = {}
        wi, vi = s.modes(T, G); wo, vo = s.modes(T)
        Sw = vi.T @ G
        for nm, w, v in (("par", wi, vi), ("perp", wo, vo)):
            ph = v[:, 0]; I = ph @ s.B @ ph; om = w[0]
            kap = 3 * c * I ** 2 / (16 * om)
            if nm == "par":
                Iw = vi.T @ (s.B @ ph)
                Gw = c * (0.5 * Sw * I + Sw[0] * Iw); Gw[0] = 0.5 * c * Sw[0] * I
                kap -= 15 * Gw[0] ** 2 / (4 * om ** 3) + np.sum(Gw[1:] ** 2 / (2 * om) * (1 / wi[1:] ** 2 + 0.5 / (wi[1:] ** 2 - 4 * om ** 2)))
            else:
                Gw = 0.5 * c * Sw * I
                kap -= np.sum(Gw ** 2 / (2 * om) * (1 / wi ** 2 + 0.5 / (wi ** 2 - 4 * om ** 2)))
            out[nm] = dict(f=om / 2 / np.pi, K=hb * kap / (np.pi * om), Kg=3 * hb * c * I ** 2 / (16 * np.pi * om ** 2))
        out["s"] = 1 - (out["perp"]["f"] / out["par"]["f"]) ** 2
        out["ws"], out["T"] = ws, T
        return out


def c1(hg, d):
    """dc/dx of the wire-over-plane capacitance per length, towards the gate"""
    c = lambda q: 2 * np.pi * e0 / np.arccosh(2 * q / d)
    return (c(hg * 0.99) - c(hg * 1.01)) / (0.02 * hg)


# nominal gate layout: five gates under the segment, centres at (i-1/2)L/5; g2, g4 wider than g1, g3, g5
GC, GW = np.array([0.1, 0.3, 0.5, 0.7, 0.9]), np.array([0.14, 0.18, 0.14, 0.18, 0.14])


def load(b, V, hg=150e-9, scale=1.0):
    return scale * 0.5 * c1(hg, b.d) * sum(v ** 2 * (np.abs(b.x / b.L - c) < w / 2) for v, c, w in zip(V, GC, GW))


if __name__ == "__main__":
    print("== straight beam: K at f0 = 138 MHz, L = 0.8 um (tension set by f0)")
    for d in (1e-9, 1.5e-9, 2e-9):
        r = []
        for bc in ("hinged", "clamped"):
            b = Beam(d, bc=bc); T = b.tension(138e6); K, f = b.K0(T); w, _ = b.modes(T)
            r.append((K, T, w[1] / w[0], b.modes(0)[0][0] / 2 / np.pi))
        sin = 3 * np.pi ** 3 * hb * b.EA / (16 * b.rho ** 2 * b.L ** 5 * (2 * np.pi * 138e6) ** 2)
        print("d %.1f nm: sine formula %.0f Hz | hinged beam %.0f Hz (T %.0f pN, f2/f1 %.3f, T=0: %.1f MHz) | clamped beam %.0f Hz (x%.2f; T %.0f pN, "
              "f2/f1 %.3f, T=0: %.1f MHz)" % (d * 1e9, sin, r[0][0], r[0][1] * 1e12, r[0][2], r[0][3] / 1e6, r[1][0], r[1][0] / sin, r[1][1] * 1e12, r[1][2], r[1][3] / 1e6))
    print("== tension-free beam (pure bending): length that gives 138 MHz and its K")
    for d in (1e-9, 1.5e-9, 2e-9, 3e-9):
        for bc, lam in (("clamped", 22.373), ("hinged", np.pi ** 2)):
            E = Beam(d).EI; rho = Beam(d).rho
            Lb = np.sqrt(lam / (2 * np.pi * 138e6) * np.sqrt(E / rho)); b = Beam(d, Lb, bc=bc); K, f = b.K0(0.0)
            print("  d %.1f nm %-7s: L %.3f um, f %.1f MHz, K %.0f Hz  (K L d^3 = %.3g Hz um nm^3)" % (d * 1e9, bc, Lb * 1e6, f / 1e6, K, K * Lb * 1e6 * (d * 1e9) ** 3))
