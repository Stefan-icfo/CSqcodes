# Handoff: one thermal calibration for group A of CD12_B5_F4 (status 2026-11-17)

For an agent continuing the group-A Kerr analysis in `C:\Users\sforstner\csqcodes\`. `SQ` stands for `C:\Users\sforstner\csqcodes\dataprocessing\Stefan\squeezing\`.

- **Main document:** `SQ\memos\kerr_beam_gates_groupA_v3.pdf`, Sec. 3.3–3.5. The `.tex` is next to it.
- **Read also:**
  - `..\HANDOFF_analysis_lessons.md` §1–2 (rules, how to run Python) and `..\HANDOFF_device_data_access.md`, both in `C:\Users\sforstner\csqcodes\dataprocessing\Stefan\`.
  - `SQ\memos\handoff_agent_2026-11-13.md` covers how to work in the code, the environment and the constraints.
  - `SQ\memos\handoff_manuscript_2026-11-13.md` covers the physics and the datasets.
  - Both predate the changes in §7.
- **Claude Code memory:** `C:\Users\sforstner\.claude\projects\c--Users-sforstner-csqcodes\memory\`, files `groupA-probe-calibration.md` and `groupA-mode-temperature.md`.

---

## 1. Hard constraints
From `C:\Users\sforstner\csqcodes\CLAUDE.md`:
- Never read or write `C:\Users\sforstner\csqcodes-codex\`.
- Treat the databases in `D:\databases CD12_B5_F4` as read-only: no DROP/ALTER/TRUNCATE, VACUUM, remove_run or pandas to_sql. The scripts below open them with `sqlite3` in `mode=ro`.
- Set the database path explicitly in every script.
- Never pip- or conda-install anything.

Working style (from the 11-13 handoff):
- Keep code short with minimal comments, and put the temperature in plot labels.
- Give output files as full `C:\` paths.
- Make a new memo version only when asked.
- Commit only when asked; the branch is `analysis_2026`.

## 2. The problem
Group A is five driven ladders taken at identical gates:

| # | database, runs | own thermal reference |
|---|---|---|
| 1 | v2 951–1025 | run 1185 |
| 3 | v4 29–115 | run 117 |
| 4 | v4 152–224 | own rows ≤ 30 µV |
| 5 | v5 4–64 | own rows ≤ 30 µV |
| 6 | v5 66–152 | run 154 for the area; line shape from the drift-aligned low-drive average (`SQ\therm_avg.npz`) |

- Gates g1–g5: −1.880, −3.000, 0.600, 0.600, 0.600 V.
- Mode near 137.98 MHz; cryostat at 34 mK.
- On these references K⁺ spreads 10× (157–1581 Hz at 60 mK).
- The satellites alone show the same nonlinear response in all five.
- The user asked to settle on one thermal calibration for all of them, namely #1's.

## 3. Method
**Satellite route** (`kerr_fit.py`):
- u = [2δω + √(δω² + 3ω_j²)]/3
- n_d = (P_tone/A_th)(n̄+½)
- K = u/n_d

**Duffing steady state:** n_d[(u−δω)² + Γ²] = α·V², with V the drive amplitude at the instrument in mV. This gives two per-row quantities:

| quantity | definition | what it depends on |
|---|---|---|
| c | u[(u−δω)²+Γ²]/V² in kHz³/mV²; equals K·α | satellites and drive only; hardly on δω |
| α | n_d[(u−δω)²+Γ²]/V² in phonons·kHz²/mV²; the drive coupling | the thermal reference (P_tone/A_th) and the mode temperature |

**Common calibration.** The gates are the same, so the drive coupling α must be the same in all five ladders. Take α₁ from #1 (median over the rows that enter K⁺) and use it for every ladder:
- K_i = K_own,i · α_i/α₁ = c_i/α₁. Per row: K_row · α_i/α₁.
- K⁻ and K_th scale by the same factor.
- Ladder i's own reference then holds (n̄+½)·α₁/α_i phonons.
- The ratios between ladders are c_i/c₁ and need no calibration.

**Calibration-free diagnostics:**
- c itself.
- K_th/K⁺ = (β/A_th)(P_tone/u). It equals 1 for a Duffing mode read out linearly, whatever the temperature or gain.
- Line width, ℛ = K(n̄+½)/2Γ and |B_j|α all scale with K·n_th. They come out the same on any calibration and so cannot pick one.

## 4. Results at 60 mK
Source: `SQ\groupA_cal\cal_common.csv`. α is in phonons·kHz²/mV².

| # | probe | α_i | α_i/α₁ | K⁺ own (Hz) | K⁺ on #1's (Hz) | K_th on #1's (Hz) | own reference holds | as T |
|---|---|---|---|---|---|---|---|---|
| 1 | below, 20 mV | 4.99 | 1 | 1581 | 1581 ± 112 | 668 | 9.07 | 60 mK |
| 3 | above, 20 mV | 51.8 | 10.4 | 157 | 1630 ± 207 | 2081 | 0.87 | 5.1 mK |
| 4 | below, 20 mV | 5.74 | 1.15 | 1102 | 1268 ± 196 | 764 | 7.88 | 52 mK |
| 5 | below, 20 mV | 3.93 | 0.79 | 1563 | 1231 ± 107 | 529 | 11.5 | 76 mK |
| 6 | below, 10 mV | 8.02 | 1.61 | 886 | 1425 ± 132 | 1126 | 5.64 | 37 mK |

- **K_A = 1.43 kHz ± 13%** (1.23–1.63 kHz).
  - c = 7.6, 7.8, 6.4, 6.2, 6.9 kHz³/mV² for #1, #3, #4, #5, #6.
  - Within a ladder the rows scatter by 7–15%; K⁺ per row falls slightly with drive on #4.
- **Systematics on the common scale:**
  - #1's δω taken from its satellites alone gives K₁ = 1200 Hz, i.e. ×0.76 and K_A = 1.08 kHz.
  - #1's bin averaging: divide by 1.0–1.7 (§5).
  - 50 mK instead of 60 mK: ×1.20.
- **Cost:**
  - #3's reference then holds 0.87 phonons, a tenth of the 9.07 expected at 60 mK.
  - Real cooling of the mode is ruled out. It would need ten times the damping, but Γ_sat is 377 Hz in #3 against 400–470 Hz in the other four.
  - So on #1's calibration the probe-above readout would miss about 90% of the thermal motion.
- **Alternative, #3's calibration:**
  - K⁺ = 0.12–0.16 kHz for all five ladders.
  - The probe-below references then hold 59–120 phonons, i.e. 0.39–0.79 K.
  - That would be heating by a noisy force, which leaves Γ unchanged, as observed.
- **K_th/K⁺ doesn't decide between them:**
  - With the thermal-fit δω: 1.28 for #3 against 0.42–0.79 for the probe-below ladders.
  - With δω from the satellites: 1.0 against 0.56–1.13.
- **Unresolved:** which probe sideband's thermal peak represents a mode at 60 mK. The answer moves K_A by a factor of 10.

## 5. What differs between the runs
Sources: `meta_groupA.csv` and `snapshot_diff.py`.

**The same in all runs:**
- gates g1–g5 and ch07;
- demodulator filter (50 kHz), FFT rbw (3.353 Hz), and 7 bursts × 20 repetitions per row;
- the 1.25 MHz readout frequency;
- the sensor, on the same flank of its Coulomb peak at 59–70% of the maximum;
- the cryostat at 33.6–34.6 mK, from the daily min/max log.

Nothing changes within a ladder. The background runs are taken with both oscillators 8 MHz off the mode.

On the temperature source: `runs.tempMC` is NULL for every group-A run in v2 and v4, and v5 has no such column. The Triton values inside the snapshots are cached and identical across runs hours apart. So the daily log is the only usable source.

**What differs:**

| | #1 | #3 | #4 | #5 | #6 |
|---|---|---|---|---|---|
| date (Aug 2025), database | 2–3, v2 | 5–6, v4_compacted | 6, v4_compacted | 6, v5 | 6, v5 |
| probe side (osc0 vs osc1) | below | **above** | below | below | below |
| probe amplitude (mV) | 20 | 20 | 20 | 20 | 10 |
| osc4: 75 mV at 139.75 MHz on sigout0, overload flag | off | **on, 1** | **on, 1** | off | off |
| sensor gate ch06 (V) | 0.9666526 | 0.9666582 | 0.9666426 | 0.9666426 | 0.9666426 |
| FFT bins averaged (avg_num) | **21** (70.4 Hz bins) | 1 (3.353 Hz) | 1 | 1 | 1 |
| drive-output autorange | on | on | on | off | off |
| coherent share of the drive tone | – | 0.91 | 0.40 | 0.42 | 0.57 |
| α, own reference, 60 mK | 5.0 | **52** | 5.7 | 3.9 | 8.0 |

The reference runs were taken in their ladder's setting: run 117 like #3, run 154 like #6.

- **Probe side** is the only setting that separates #3 from the other four.
- **The osc4 tone** was on in every v4 run: #3, #4, and references 117 and 119. #4 has it and still agrees with #1, #5 and #6, so it can't be the cause alone. It does sit 0.52 MHz from #3's probe but 3.0 MHz from #4's.
- **FFT bin averaging.**
  - The stored PSD is (mean |FFT| over avg_num raw bins)² / (50·rbw); see `utils/zurich_data_fkt.py` (`average_every_n_points`) and `experiments/zurich_experiments/spectrum_0825.py`.
  - A broad line survives this, apart from an estimator factor of 0.80 that the thermal line gets too. A coherent tone is diluted.
  - The v5 drive tone is a Hann-window line with the tone exactly on a bin: 0.25, 1, 0.25 in power. After 21-bin averaging such a line comes out 6.3× too weak against the thermal line.
  - #1's tone is different. In every one of its 140 single-burst spectra it fills three 70 Hz bins, at 0.53, 1 and 0.64 (`burst_tone.py`). Most of its power is therefore a ±100–200 Hz skirt, which is measured like the thermal line.
  - Bounding the coherent part by the neighbouring-bin level gives a correction of 1.0–1.7 to #1's tone power.
- **Skirt.** With the probe below, 43–60% of the drive-tone power lies in a ±20–70 Hz skirt; with the probe above, 9%. `kerr_fit`'s tone window contains it in every ladder: the power within ±500 Hz is 1.00–1.04 of the tone power used for n_d.
- **No direct pickup of the drive.** P_tone[(u−δω)²+Γ²]/V² is constant within each ladder. Its log slope is −0.05 to +0.19, where crosstalk would give 1.
- **Where the raw information is:**
  - v4_compacted contains only the spectrum runs: snapshots, but no per-run metadata (rbw etc.) and no per-burst spectra.
  - v2 and v5 keep the metadata in the partner run r−1.
  - v2 also keeps the per-burst spectra there (`avg_psd` against `time_param`).

## 6. Files
Everything is in `SQ\groupA_cal\` unless stated. The scripts only read the databases and write into this folder.

| file | what it does | runtime |
|---|---|---|
| `cal_common.py` | The method: α, c, K on #1's calibration, K_th/K⁺, implied occupations, tone power against window. Writes `cal_common.csv`, `cal_common.png`, `tone_window.png`. Reads `SQ\kerr_summary.csv` and `SQ\rowdata\rows_*.csv`. KFREE holds the 50 mK δω-free K⁺ from `SQ\kerr_v33\v33_tables.py`, rescaled to the summary's temperature. | ~1 min |
| `meta_groupA.py` | Settings per run from the snapshots, plus bin spacing. Writes `meta_groupA.csv`. | ~1 min |
| `snapshot_diff.py` | Lists every snapshot parameter that differs between one row of each ladder and the reference and background runs. | ~1 min |
| `fft_avg_check.py` | Per run: bin spacing, rbw implied at the tone bin, avg_num. | seconds per run |
| `burst_tone.py` | #1's per-burst tone profile, from the v2 partner runs. | ~1 min per row |
| `tone_profile.py` | Bin-by-bin tone profile of the rows that enter K. | ~10 s |
| `SQ\memos\kerr_beam_gates_groupA_v3.tex` | The memo. See note below. | compile twice |

Notes on the memo:
- Its figures are copies in `memos\figs_groupA_v3\`: `*_60mK.png`, `cal_common.png`, `tone_window.png`.
- It also uses `memos\figs_short_v33\ridge_*` and `..\beam_model\*`.
- Compile it from `memos\`.

To redo the numbers after a pipeline change:
1. Run `kerr_fit.py` on all datasets (~6 min from cache).
2. Run `cal_common.py`.
3. Copy the two PNGs into `memos\figs_groupA_v3\`.

## 7. Pipeline state (changed since the 11-13 handoffs)
- **`kerr_fit.py` default** is now the v33 group-A fix plus a mode temperature of at least 60 mK.
  - The fix: #3 and run 117 are mirrored back; #4 and #5 take their thermal reference from their own rows ≤ 30 µV; the thermal fits of #3–#5 run on the 8-bin average (`th_bin`).
  - The temperature: `T_MIN = 0.06`. This was the user's decision on 2026-11-17; memos v32 and v33 used 50 mK. Relative to 50 mK, K scales by ×0.834 and K_th by ×0.833.
- **`python kerr_fit.py v32`** (or env `KERR_V32=1`) runs the old pipeline: no fix, cryostat temperature. It reads and writes only `SQ\kerr_v32\`, the archive of the pre-fix default outputs.
- **`v32 t50`** reproduces memo v32's 50 mK refit into `SQ\kerr_50mK\`.
- **`SQ\kerr_v33\`** is the workspace that made memo v33, at 50 mK. Leave it untouched.
- **Default outputs** were regenerated at 60 mK on 2026-11-17:
  - files: `SQ\kerr_summary.csv`, `SQ\rowdata\`, `SQ\figs\`, `dw_sens.json`, `kth_err.json`, `satellite_Bj.json`, `satfit_rows.json`, `thermal_constrained_vs_free.json`, `rowdata\sat_dw.json`;
  - after any `kerr_fit.py` run, rerun in this order: `dw_sens`, `kth_err`, `satellite_Bj`, `sat_dw`, `calib_fig`, `compare_thermal`, `sat_asym`, `regen_ridge`.
- **Higher-order fits.** `higher_order.py` and `higher_params.py` now fit the 8-bin average for #3–#5, which takes minutes instead of 3.5 h. The `higher_order.csv` and `higher_params.json` in use are the v33 ones; their ΔAIC for #3–#5 comes from the full-resolution fit.
- **Not yet at 60 mK or on one calibration:**
  - `k_vs_f0.py`: its group-A points are hard-coded at v33 / 50 mK (1897, 188, 1321, 1875, 1063 Hz).
  - `nonlin_origin.py`: prints pre-v32 values at 34 mK.
  - `beam_model\groupA_check.py`: panel (c) is at 50 mK.
  - `thermal_spectra_pdf.py` and `heatmap_raw.py`: cryostat temperature in their titles, and they read the raw cache, so #3 is still unmirrored there.
  - Memo v33 is at 50 mK, on each ladder's own reference.
- **Nothing is committed.**

## 8. Open points
1. **The factor 10 between probe sidebands:** which reference represents a mode at 60 mK? The measurement that would decide it:
   - group-A gates, with osc4 off;
   - a thermal spectrum and a short ladder, with the probe both below and above the mode;
   - two probe amplitudes, at 34 and 150 mK;
   - stored with avg_num = 1.
2. **The v4 osc4 tone** (75 mV at 139.75 MHz on sigout0, overload flag set): ask the experimenters what it was for. It sits 0.52 MHz from #3's probe.
3. **The mirrored axis of #3 and run 117** is inferred from the oscillator settings, the acquisition script and the strong satellite. It still needs confirming by whoever took the data.
4. **#1's dilution factor** (1.0–1.7) could be narrowed by modelling the per-burst tone as a coherent Hann line plus a skirt, instead of bounding it.
5. **Groups B–D** use avg_num 10–21 and have single-bin drive tones.
   - In August, `SQ\memos\old\foldover_memo.tex` compared #7 and #10 with foldover sweeps that share their thermal reference. It found their satellite K too large by about avg_num.
   - The satellite values have changed since, and the pipeline has no correction.
   - Check this before comparing group A with B–D.
6. **Whether the one-calibration values should replace the own-reference values** in memo v33 and in the K-vs-f0 figure is the user's decision. Make new memo versions only when asked.
7. **Related, from another session** (memory `cb-temperature-v7.md`): in v7 the sensor electrons sit at about 280 mK while the mixing chamber is at 81 mK. This bears on how hot the mode can get.
