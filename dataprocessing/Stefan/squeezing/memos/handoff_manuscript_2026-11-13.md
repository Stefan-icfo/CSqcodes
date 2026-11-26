# Handoff for the manuscript: Kerr coefficient of the CD12_B5_F4 nanotube resonator

Status 2026-11-13. Written for whoever drafts the manuscript (you or another agent).

All paths are relative to `C:\Users\sforstner\csqcodes\dataprocessing\Stefan\squeezing\` unless written in full.

## 0. Source of truth
- **Main reference:** `C:\Users\sforstner\csqcodes\dataprocessing\Stefan\squeezing\memos\kerr_memo_short_v32.pdf`
  - 90 pages; the `.tex` source is in the same folder.
  - v32 is the current version, with group A at 50 mK.
  - v31 is the same memo with group A at the cryostat 34 mK. It is kept unchanged for comparison.
- **Databases:** `D:\databases CD12_B5_F4\` (files `...F4v2.db`, `v4`, `v5`, `v8`, `v11`, `v39`). Read-only use.
- **Temperature log:** `C:\Users\sforstner\csqcodes\minmaxtemp_triton2_CD12_B5_F4.txt`, read through `kerr_fit.temp_range_K`.
- **Main analysis script:** `kerr_fit.py`. It defines the `DATASETS` list (labels, databases, runs, groups).

## 1. What is measured and how (manuscript-level summary)
The quantity is the Kerr coefficient K = ∂f/∂n, the frequency shift per phonon, in Hz. The mode is the fundamental flexural mode of a suspended SWCNT, f0 ≈ 137–155 MHz, read out by charge sensing through a sensor quantum dot on the same tube. K is extracted in two ways.

**Route A (driven satellites):** after Huber et al., PRX 10, 021066 (2020) and Ochs et al., PRB 104, 155434 (2021).
- A resonant drive produces sidebands at f_F ± ω_j.
- Inverting the relation for ω_j gives u± = ⅓[2δω ± √(δω² + 3ω_j²)], with δω = f_F − f0.
- K± = u±/n_d, where n_d = (P_tone/Area_th)·(n̄+½) and n̄ = 1/(e^{hf0/k_BT} − 1).
- No transduction calibration is needed: the drive tone and the thermal peak pass through the same detection chain, so the gain cancels in their ratio.
- **The temperature enters only through n̄+½.**

**K_th (undriven lineshape):** after Gieseler, Novotny & Quidant, Nat. Phys. 9, 806 (2013), Eq. 4, and Dykman–Krivoglaz theory.
- The thermal spectrum is modelled as a Gibbs-weighted sum of Lorentzians, one per energy shell, with shell centres at f0 + βε, where ε = E/k_BT.
- K_th = β·hf0/k_BT, so **K_th ∝ 1/T**.
- The model is the static (slow-modulation) limit. It needs ℛ = K(n̄+½)/2Γ ≫ 1; at ℛ ≲ 1 the line is motionally narrowed.
- Frequency drift can bias K_th in either direction (Zhang et al., PRL 113, 255502 (2014)).

**Higher-order thermal fit:** shell centres at f0 + Γ(η1ε + η2ε²), giving K1 ∝ 1/T and K2 ∝ 1/T² (Hz per phonon²).

## 2. Mode-temperature convention: 50 mK for group A
- Group A (#1, #3–#6) has cryostat T = 33.9–34.2 mK. We use an **estimated mode temperature of 50 mK**, at the user's choice.
  - **The basis for 50 mK is not written up anywhere yet. This must be justified in the manuscript.**
  - All other datasets (B, C, D at 133–157 mK; v39 at 196–204 mK) use the cryostat temperature.
- At f0 ≈ 138 MHz: n̄+½ = 5.13 (34 mK) → **7.56 (50 mK)**.
- How the group-A numbers change from 34 to 50 mK:

| quantity | scales as | factor #1 | factor #3–#6 |
|---|---|---|---|
| K⁺, K⁻, worst case (satellites), n_d | K ∝ 1/(n̄+½), n_d ∝ n̄+½ | 0.678 | 0.685 |
| K_th, K1 | 1/T | 0.677 | 0.684 |
| K2 | 1/T² | 0.46 | 0.47 |
| ℛ, predicted line shapes (\|B_j\|α), K⁺/K⁻ ratios | invariant | 1 | 1 |

- **Check:** a full refit with `python kerr_fit.py t50 1 3 4 5 6` reproduces the rescaled values to within 1 Hz.
  - The `t50` option writes only to `kerr_50mK\`; `figs\` and `kerr_summary.csv` are not touched.

## 3. Datasets and results (memo v32 values)

| # | db / first run | group | T used (mK) | f0 (MHz) | Γ_sat (Hz) | δω (kHz) | n̄+½ | ℛ | K⁺ sat. (Hz) | worst case | K⁻ sat. (Hz) | K_th (Hz) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | v2 951 | A | 50* | 137.976 | 470 | +0.78 | 7.56 | 15.3 | **1897 ± 225** | 1181 | −1488 ± 188 | 801 ± 211 |
| 3 | v4 29 | A | 50* | 137.985 | 377 | −0.49 | 7.56 | – | 164 (+64/−58) | – | −188 | −240 |
| 4 | v4 152 | A | 50* | 137.985 | 400 | −0.47 | 7.56 | 3.04 | **321 ± 105** | 184 | −373 ± 120 | −237 ± 12 |
| 5 | v5 4 | A | 50* | 137.982 | 450 | +2.60 | 7.56 | – | 401 (+264/−224) | – | −80 | 895 |
| 6 | v5 66 | A | 50* | 137.982 | 450 | +3.21 | 7.56 | 8.94 | **1063 ± 134** | 668 | −338 ± 158 | 841 ± 44 † |
| 7 | v8 1074 | B | 133.4 | 151.197 | 134 | +3.30 | 18.39 | 0.98 | 14.2 ± 1.9 | – | −5.7 ± 3.2 | 20.0 |
| 8 | v8 1381 | C | 136.5 | 141.801 | 2499 | +49.13 | 20.07 | 0.29 | 73.4 ± 0.6 ‡ | – | +8.7 ± 2.4 | 48.2 |
| 9 | v8 1708 | C | 136.5 | 141.837 | 2699 | −6.53 | 20.06 | 0.29 | 79 ± 33 | – | −140 ± 70 | −82.4 |
| 10 | v11 2948 | D | 156.6 | 136.782 | 775 | −4.02 | 23.86 | 1.51 | **98.0 ± 8.5** | 92.1 | −127 ± 5.2 | −74.0 ± 1.5 |

How to read the table:
- **\*** Cryostat temperature 33.9 (#1) or 34.2 (#3–#6) mK.
- **Error bars:** the ± on K are the full row-to-row range of the drive ladder, symmetrised to the larger side. For #3 and #5 only the δω-propagated errors exist (memo, table "dwerr"). The δω-propagated errors for #1 are +1218/−1038 on K⁺ and +972/−1153 on K⁻.
- **Worst case:** f0 set as high as the satellites' own drive dependence allows (2σ).
- **K⁻** is the softening root of the inversion. Only drive-independence tells it apart from K⁺; the hardening root is taken throughout.
- **†** #6 takes f0, Γ and K_th from the drift-aligned average of its own low-drive rows.
- **‡** #8 is flagged as possibly bistable.
- **Higher-order thermal fit at 50 mK:**

| | K1 (Hz) | K2 (Hz/n²) |
|---|---|---|
| #1 | 137 | 90 |
| #4 | −306 | 3.1 |
| #6 | 304 | 59 |
| #10 | −79.1 | 0.19 |

- **n_d ranges at 50 mK:**

| | n_d |
|---|---|
| #1 | 1.0–3.9 |
| #3 | 5.4–35 |
| #4 | 4.6–17.6 |
| #5 | 8.5–12.5 |
| #6 | 2.2–8.8 |

- **Group A at 50 mK:** K⁺ = 164–1897 Hz, a spread of 6× between datasets with the same gate voltages.
- **Linewidth:**
  - Satellite Γ is 0.38–0.47 kHz in group A.
  - The quadrature autocorrelation of time traces at group-A gates (v3 runs 380 and 383) gives **Γ ≈ 0.42–0.43 kHz**, which agrees.
  - The thermal-lineshape fit returns 3.75–6.2× wider lines in group A. Group D agrees: 0.775 vs 0.794 kHz.

## 4. Origin of K: geometric (stretching) nonlinearity

**Notation used on the slides and here:** x is the position along the tube (0…L) and z is the midpoint displacement.

> **Warning:** memo v32 §"Origin" (a) uses the opposite letters (x = antinode displacement, z = position). Pick one convention for the manuscript.

1. **Mode shape:** w(x) = z sin(πx/L).
2. **Tube lengthens by:** ΔL = ½∫₀ᴸ(∂w/∂x)² dx = π²z²/4L.
3. **Elastic energy:** U = (EA/2L)ΔL² = π⁴EA z⁴/32L³.
   - E is Young's modulus (≈1 TPa with a 0.34 nm wall) and A is the cross-sectional area.
   - For a single-walled tube use EA = E₂D·πd, with E₂D = 340 N/m [Lee et al., Science 321, 385 (2008)]. That gives EA ≈ 1.07 µN at d = 1 nm.
4. **Kerr coefficient:** compare U with the Duffing potential ¼k₃z⁴ in m z̈ + k₁z + k₃z³ = F to get **k₃ = π⁴EA/8L³**.
   - m = ρL/2 is the modal mass, with ρ = πdσ the mass per length and σ = 7.6×10⁻⁷ kg/m².
   - Residual tension only adds T₀ΔL ∝ z², which changes k₁ (and so f0) but not k₃.
5. **Kerr shift per phonon:** start from ω(A) = ω0 + 3k₃A²/(8mω0). Use A² = 4n·z_zpf², from ½mω0²A² = nħω0, with z_zpf = √(ħ/2mω0):
   **K = 3k₃z_zpf⁴/h = 3ħk₃/(8πm²ω0²) = 3π³ħEA/(64 m²L³ω0²)**
   - Equivalent form: 3π²ħE₂D/(16 d σ² L⁵ ω0²).
   - Scaling: K ∝ 1/d · L⁻⁵ · f0⁻², i.e. 0.30 kHz × (1.5 nm/d)(0.8 µm/L)⁵(140 MHz/f0)².
6. **Numbers** (L = 0.8 µm, f0 = 140 MHz, sine mode):

| d (nm) | m (10⁻²¹ kg) | z_zpf (pm) | k₃ (10¹³ N/m³) | K_geom sine mode (Hz) | exact clamped mode (Hz) |
|---|---|---|---|---|---|
| 1.0 | 0.96 | 7.9 | 2.5 | 453 | 537 |
| 1.5 | 1.43 | 6.5 | 3.8 | 302 | 388 |
| 2.0 | 1.91 | 5.6 | 5.1 | 227 | 312 |

   - Changing L by ±10 % changes K by −40/+70 %.
   - Ref. for the projection: Postma et al., APL 86, 223105 (2005).
   - The tension needed to reach 140 MHz is 96–129 pN, a strain of about 10⁻⁴. That is far above the untensioned beam's 42–83 MHz, so the mode is tension-dominated.

**Comparison with the data** (memo table "orig", rigid clamps, d = 1.5 nm, K_geom ≈ 401 Hz at 138 MHz):
- #4 (0.80×) and #5 (1.00×) match K_geom; #3 is 0.41×.
- **#1 and #6 are 2.7–4.7× above K_geom.** Nothing considered reaches them; geometry alone would need L ≈ 0.6–0.65 µm.
- #3, #4, B, C, D and v39 lie 1.25–40× below. Static gate deflection (mechanism (d)) can lower K, with K/K_geom = (10q − 7)/3 and q = (f00/f0)². That needs f0/f00 = 1.03–1.19, i.e. undeflected f00 = 120–134 MHz.
  - The gate-step ladders (memo App. Q) do **not** support (d).
- **Soft clamps**, as measured by Eichler et al., Nat. Nanotechnol. 6, 339 (2011), give K_mech ≈ 10–25 Hz. That matches B (14 Hz), the v39 K_th (7–9 Hz) and the foldover backbones (2–20 Hz). C and D are then 3–10× above, and group A 7–180× above.
- **Other mechanisms, all excluded or negligible:**
  - material anharmonicity: −3×10⁻⁴ K_geom;
  - direct capacitive term: ≤10⁻⁴ K_geom per V²;
  - sensor-dot back-action: ≤ hδf²/k_BT, i.e. ≤5–30 % of K⁺, so it is not the source;
  - any other charge transition: K ≤ π(δf/f0)Γ, which excludes group A.
  - A coherent two-level system is not excluded, but nothing points to one.
- **Bottom line in the memo:** only stretching matters mechanically, and its size depends on the clamping. With soft clamps (favoured), group A's 0.16–1.9 kHz is not mechanical. Either Route A overestimates K in group A, or the origin is electronic.
  - Measuring K⁺ at two bath temperatures in one gate configuration would separate the temperature-independent mechanisms (stretching, deflection) from the charge mechanisms.
- **K vs f0, v8/v9 cooldown** (memo §"K against f0", Fig. 3):
  - The deflection model fits with f00 = 130.9 ± 0.3 MHz, as well as a free power law (p = −28 ± 2).
  - A clamp shift (p = +3) fits worst.
  - #10 falls on the prediction (98 vs 101 Hz). Group A at 50 mK lies 2–20× above the curve.

## 5. Thermal spectra (presentation / possible SI figure)
- **File:** `C:\Users\sforstner\csqcodes\dataprocessing\Stefan\squeezing\thermal_spectra\thermal_spectra.pdf`, from `thermal_spectra_pdf.py`.
- One page per thermal run: #1, #3&#4, #5&#6, #7, #8, #9, #10. Each shows the undriven spectrum without fits, over the full span, as a running mean.
- The noise is matched across pages:
  - The running-mean window is k = ⌈(noise/target)²⌉, where the noise is the point-to-point scatter on the line.
  - The window is capped at Γ.

| run | window |
|---|---|
| #1 | none |
| #3&#4 | 23 Hz |
| #5&#6 | 305 Hz |
| #7 | 101 Hz (cap) |
| #8 | 335 Hz |
| #9 | 469 Hz |
| #10 | 774 Hz (cap) |

- **Why #1 and #10 look different:** the averaging time. Thermal run 1185 (#1) averaged about 32 h; run 3030 (#10) averaged 69 s. That accounts for roughly 60× in relative scatter.
- **Titles still show the cryostat temperature (34 mK) for group A.** Update them if this goes into the manuscript.

## 6. Figures and files

| what | path |
|---|---|
| Memo v32 (50 mK) | `C:\Users\sforstner\csqcodes\dataprocessing\Stefan\squeezing\memos\kerr_memo_short_v32.pdf` |
| Fig. 3, K vs f0 (memo) | `...\memos\figs_short_v23\k_vs_f0_v32.png`; satellites only: `k_vs_f0_sat_v32.png`; script `k_vs_f0.py` |
| Per-dataset Kerr panels at 50 mK | `C:\Users\sforstner\csqcodes\dataprocessing\Stefan\squeezing\kerr_50mK\kerr_*.png` (#1, #3–#6, plus ridge and rowfit figures and `rowdata\`) |
| Same, as used in the memo | `...\memos\figs_short_v23\kerr_{1_v2_951,4_v4_152,6_v5_66}_50mK.png` |
| Raw squeezing heatmap #10 (colour scale as the fitted ridge plot) | `C:\Users\sforstner\csqcodes\dataprocessing\Stefan\squeezing\heatmaps\heatmap_10_v11_2948.png`; script `heatmap_raw.py <N>` |
| 34 vs 50 mK comparison for #1 | `C:\Users\sforstner\csqcodes\dataprocessing\Stefan\squeezing\slides\K_50mK.pdf` |
| Geometric-nonlinearity equations, one per page (current) | `C:\Users\sforstner\csqcodes\dataprocessing\Stefan\squeezing\slides\geom_eqs_crop_v4.pdf` |
| Same as 1200 dpi PNGs, in slide order | `C:\Users\sforstner\csqcodes\dataprocessing\Stefan\squeezing\slides\geom_eqs_png\eq-01.png` … `eq-10.png` |
| Origin-of-K numbers | `nonlin_origin.py` |

In the `slides\` folder, `geom_eqs.pdf`, `geom_eqs_v2.pdf` and `geom_eqs_crop_v2/v3.pdf` are **outdated**: they use the old x/z letters or the E₂D/σ form. Use v4.

## 7. Open points before writing
1. **Justify T_mode = 50 mK.** Every group-A K depends on it through 1/(n̄+½). The memo still says "34–157 mK" in its summary and in §K_th; update both.
2. **Leftover 34 mK statements in memo v32:**
   - §(e): the sensor bound "49 kHz at 34 mK", which tightens slightly at 50 mK;
   - the v3/v7 group-A softening appendix (K_th values and figures);
   - the "n̄+½ = 5 at 34 mK" line in the time-trace section;
   - the T column of the linewidth table, which has no K in it.
3. **#1 and #6 are above every mechanical estimate.** Both ladders stay at n_d ≲ n̄+½. Decide whether group A is reported as a measurement or with a caveat (Route A overestimate vs electronic origin).
4. **Clamping:** rigid vs soft decides whether the geometric K is 0.2–0.5 kHz or 10–25 Hz. This needs device-fabrication input: was the tube grown last over the electrodes (van der Waals clamping) or has metal on top?
5. **Unify the x/z notation** between the memo and the slides (section 4 above).
6. **Not committed to git:** the `t50` option in `kerr_fit.py`, memo v32, `kerr_50mK\`, `slides\` and `thermal_spectra\`.
