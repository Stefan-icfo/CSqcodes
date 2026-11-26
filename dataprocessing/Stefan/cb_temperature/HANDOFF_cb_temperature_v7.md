# Handoff: electron temperature from the sensor Coulomb peak (CD12_B5_F4 v7)

Written 2026-11-17. Read `../HANDOFF_analysis_lessons.md` §1–2 (rules, how to run Python) and `../HANDOFF_device_data_access.md` first.
About the fridge temperature: the runs table has a column `tempMC` (K) in nearly all CD12 DBs (not in the snapshot), but **the user says tempMC is not reliable**. Use the nominal temperature in the experiment name, checked against the daily min/max file, and treat tempMC only as a cross-check.

## Data
- DB `D:\databases CD12_B5_F4\CD12_B5_F4v7.db`, 2025-08-27.
- Runs 681–708: `Conductance_sens_…_<T>mk…` sweeps of G vs `QDAC_ch06_dc_constant_V` (the sensor gate). Peak at about 0.9788 V; gates g1 = −1.92, g2 = −3, g3–g5 = 0.5.
- **User's selection:** `RUN_IDS = [rid for rid in range(683, 708, 2) if rid != 693]`, nominal 150–1450 mK.
- **Also used:**
  - Repeats: even runs 684–708 and 693.
  - 80 mK point: runs 681/682, same peak and settings, ±3 mV sweep. Their Gmax is lower than at 150 mK, so the coupling shifted a little.
- **Fridge T:** the fits used `runs.tempMC` (0.081–1.45 K), which is not reliable in general (user). In this series it agrees with the nominal names (80, 150, …, 1450 mK) to within about 2 %, except the 650 mK step (634–646 mK), so the results don't change. The 2025-08-27 entry in the daily file (60 mK–1.78 K) cannot resolve the steps. To redo the analysis cleanly, switch to `d["T_nom"]` in `cb_temp_v7.py`; `load` already returns it.
- **Settings:**
  - Zurich: tc 6.2 ms, order 3.
  - AC bias: `source_amplitude_CNT` = 10.85 µV rms at 1.25 MHz (20 mV, 62.3 dB).
  - Gate dither: QDAC sine on ch06, 1 kHz, 0.1 mV peak-to-peak. The amplitude reaching the dot, from `2·I_sens/|dI/dV|`, is 50 µV in every run, so nothing filters it.
- Each run holds about 1000 points, stored one dependent per row. Load each channel with its own SQL query.

## Code (this folder)
| File | Purpose |
|---|---|
| `cb_core.py` | `load(rid)`; model `G = off + A·[Lorentz(γ) ⊗ −∂f/∂E(w)]`, smeared by a bias semicircle (radius r) and the dither arcsine (amplitude a), all in gate volts; `fit(d, r, a, g_fix, w_fix)`; `alpha_fit` |
| `cb_temp_v7.py` | Per-run fits for three bias cases (none / symmetric r = V_b,pk/2 / asymmetric r = V_b,pk). Iterates α, because r = V_b/α in gate units. About 6 min. Writes `cb_temp_v7_results.json`, `_fits.png`, `_Te.png`, `.log` |
| `cb_temp_v7_checks.py` | γ fixed at the low-T value (248 µV) for all runs; refits of 681 and 683 with T_e forced to T_MC. About 2 min. Writes `_forcedT.png` |
| `make_pdf.py` | Combines the three PNGs into `cb_temp_v7_plots.pdf` |

The model is Kouwenhoven et al. 1997, Eq. 2.6 at finite T (G = ∫dE G_BW (−∂f/∂E)). Fit window ±3 mV around the peak. Thermal width w = k_BT_e/(eα) in volts. α comes from `w = k_B√(T_MC² + T0²)/(eα)` fitted over the selected runs plus 681/682.

## Results (symmetric-bias case)
- **Lever arm α (ch06):** 0.270 ± 0.005.
  - Other methods: 0.256 (line through the origin for T ≥ 0.6 K), 0.285 (γ fixed).
  - The repo elsewhere uses 0.25; Marta's script uses 0.30.
- **Tunnel broadening hΓ = αeγ** (half-width, as in Eq. 2.6): about 67 µeV, so tunnel broadening dominates at low T.
- **T_e at T_MC = 81 / 150 / 250 / 345 mK:** 280 / 320 / 395 / 425 mK.
- **Saturation temperature T0:** 268–285 mK across the bias cases; 292 mK with γ fixed.
- **Above about 0.6 K,** T_e ≈ T_MC to within a few percent.
- **Bias and dither** together change T_e by only about 10 mK.
- **Forcing T_e = T_MC** at 81 mK and 150 mK doubles the fit rms (about 250 vs 135 nS), with a W-shaped residual.
- **Raw FWHM** at 81 / 150 / 250 / 344 mK is 690 / 744 / 805 / 837 µV. The hot-electron model with α = 0.27 predicts 701 / 727 / 787 / 864 µV; T_e = T_MC predicts 520–760 µV.
- **α = 0.36** (user asked) would scale every T_e by 1.33. That makes T_e about 1.33·T_MC at 1–1.45 K, which is unphysical, so it is not supported by the w(T) slope.

## Open issues / caveats
- **Single level is approximate at high T:** the peak area grows by about 50 % from 80 mK to 1.45 K, and the line becomes asymmetric, with more conductance on the low-V side; residuals reach 1–3 % of the peak. An excited level or an energy-dependent Γ could explain both. This gives about ±5 % systematic on α. γ is poorly constrained above 1.2 K and comes out lower there.
- **T0 is an effective broadening temperature:** charge-noise jitter faster than one sweep would look the same. Peak shifts between back-to-back repeats are only 10–60 µV, against about 160 µV rms of excess broadening, so jitter is unlikely to explain all of it.
- **Not done:**
  - A fit model with asymmetry: an extra level or an energy-dependent Γ.
  - An independent α from Coulomb diamonds on this peak.
  - A LaTeX memo (optional, in `memos/`).
