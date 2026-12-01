"""v36 (Dykman-Krivoglaz thermal line shape) against v34 (quasistatic [G Eq. 4]); both at 200 mK, one calibration per gate
group, same satellite rows.  Writes compare_v34.csv."""
import os, numpy as np, pandas as pd
W = os.path.dirname(os.path.abspath(__file__))
c = ["f0_MHz", "delta_omega_kHz", "Gamma_kHz", "K_hz", "K_unc_hz", "K_th_hz"]
a, b = (pd.read_csv(os.path.join(W, p, "kerr_summary.csv")).set_index("label")[c + ["group"]] for p in ("../kerr_v34", "."))
nb = 1 / np.expm1(6.62607015e-34 * b.f0_MHz * 1e6 / (1.380649e-23 * 0.2)) + 0.5
t = pd.DataFrame({"grp": b.group, "df0_kHz": (b.f0_MHz - a.f0_MHz) * 1e3, "dw_v34": a.delta_omega_kHz, "dw_v36": b.delta_omega_kHz,
                  "G_v34": a.Gamma_kHz, "G_v36": b.Gamma_kHz, "K_v34": a.K_hz, "K_v36": b.K_hz, "dK_v36": b.K_unc_hz,
                  "K_ratio": b.K_hz / a.K_hz, "Kth_v34": a.K_th_hz, "Kth_v36": b.K_th_hz,
                  "R_v36": b.K_hz * nb / (2 * b.Gamma_kHz * 1e3)})
pd.set_option("display.width", 200)
print(t.round(3).to_string()); t.to_csv(os.path.join(W, "compare_v34.csv"))
