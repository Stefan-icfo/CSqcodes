# -*- coding: utf-8 -*-
"""Evaluate the satellite-lineshape parameter of [H] SM Sec. I.E.

The satellites are Lorentzian only while the rotating-frame motion is harmonic.  Expanding h_y to
quartic order about the stable state (and folding in the cubic terms at second order of perturbation
theory) leaves an effective anharmonicity dh^(4)_j = (1/2) Gamma B_j |u_j|^4, SM Eq. (S27):

    B_j = (1/2)(3 cosh^2(2 phi_j) - 1)
          - [ ybar_j^2 exp(-2 phi_j) / (S_j nu_j) ] * ( (9/2) cosh(4 phi_j) - 3 sinh(4 phi_j) + 3/2 )

and the shape is set by the product |B_j|*alpha: Lorentzian for <<1, strongly non-Lorentzian for >~1.
Here alpha = 3 gamma kB T / (8 wF^3 Gamma) [SM Eq. (S4)], which is our R = K(nbar+1/2)/(2 Gamma).

Everything reduces to quantities we already fit, per row:
    ybar_j^2 = u/Gamma      (from A_j^2 = (8 wF Gamma/3 gamma)|y_j|^2, and u = 3 gamma A^2/8 wF)
    Omega    = dw/Gamma
    nu_j     = sqrt((wj/Gamma)^2 + 1)          [SM Eq. (S9)]
    S_j      = sgn(2 ybar_j^2 - Omega)         [SM Eq. (S20)]
    exp(4 phi_j) = w2/w1 = (3u - dw)/(u - dw)  [main text Eq. (10)]
"""
import os, csv, json, numpy as np
import kerr_fit as K

SUM = {r["label"]: r for r in csv.DictReader(open(os.path.join(K.HERE, "kerr_summary.csv")))}
WING = {"1 v2 951": 1.26, "3 v4 29": 0.84, "4 v4 152": 2.12, "5 v5 4": 2.67,
        "6 v5 66": 1.01, "7 v8 1074": 0.73, "10 v11 2948": 0.40}
ORDER = ["1 v2 951", "3 v4 29", "4 v4 152", "5 v5 4", "6 v5 66", "7 v8 1074", "10 v11 2948"]

print("%-13s %7s %8s %7s %8s %9s %9s %8s %7s" %
      ("dataset", "u/G", "wj/G", "phi", "S_j", "B_j", "alpha", "|B|alpha", "wing"))
out = {}
for lab in ORDER:
    s = SUM[lab]
    G = float(s["Gamma_kHz"])
    dw = float(s["delta_omega_kHz"])
    rows = [r for r in csv.DictReader(
        open(os.path.join(K.HERE, "rowdata", "rows_%s.csv" % lab.replace(" ", "_"))).readlines()[1:])
        if r["in_K_mean"] == "1"]
    u = np.median([float(r["u_kHz"]) for r in rows])
    wj = np.median([float(r["wsat_kHz"]) for r in rows])
    w1, w2 = u - dw, 3 * u - dw
    if w1 <= 0 or w2 <= 0:
        print("%-13s  omega^(1,2) not both positive (%.3f, %.3f) -- phi undefined" % (lab, w1, w2))
        continue
    phi = 0.25 * np.log(w2 / w1)
    yb2 = u / G
    Om = dw / G
    nu = np.sqrt((wj / G) ** 2 + 1.0)
    Sj = np.sign(2 * yb2 - Om)
    B = (0.5 * (3 * np.cosh(2 * phi) ** 2 - 1)
         - (yb2 * np.exp(-2 * phi) / (Sj * nu))
         * (4.5 * np.cosh(4 * phi) - 3 * np.sinh(4 * phi) + 1.5))
    al = float(s["K_hz"]) * (1.0 / np.expm1(K.h * float(s["f0_MHz"]) * 1e6
                                            / (K.kB * float(s["T_mid_mK"]) * 1e-3)) + 0.5) / (2 * G * 1e3)
    out[lab] = (B, al, abs(B) * al)
    print("%-13s %7.2f %8.2f %7.3f %8.0f %9.3f %9.2f %8.2f %7.2f"
          % (lab, yb2, wj / G, phi, Sj, B, al, abs(B) * al, WING[lab]))

print("\n[H] SM I.E: Lorentzian for |B_j|*alpha << 1, strongly non-Lorentzian for |B_j|*alpha >~ 1.")
p = os.path.join(K.HERE, "satellite_Bj.json")
json.dump({k: dict(B=v[0], alpha=v[1], Balpha=v[2]) for k, v in out.items()}, open(p, "w"), indent=1)
print("wrote", p)
