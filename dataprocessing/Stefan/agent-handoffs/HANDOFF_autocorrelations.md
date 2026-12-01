# Handoff: mechanical decay time from demod time-trace autocorrelations, CD12_B5_F4 (status 2026-12-01, parked)

This handoff is for an agent resuming the autocorrelation (ACF) work in `C:\Users\sforstner\csqcodes\`.
- `AC` = `C:\Users\sforstner\csqcodes\dataprocessing\Stefan\autocorrelations\`
- `DB` = `D:\databases CD12_B5_F4\`

The user parked this topic on 2026-12-01 to return to the satellite-peak fits and the mode temperature.

## 0. Bottom line
1. **v3/v6/v7 traces (34 mK, the "Γ ≈ 427 Hz" data): no mechanical decay time can be extracted.** The demodulator read by the script streamed at only 1716.6 Sa/s. The stored 110 kSa/s points are linear interpolation by the Zurich DAQ module. The 0.37 ms exponential that the stored-trace ACF gives is that interpolation. Background runs with no mode give the same value (§3).
2. **v23 (175 mK) is real 110 kSa/s data with a visible line.**
   - Quadrature ACF: Γ_q = 595–801 Hz (HWHM).
   - Spectrum: Γ_spec = 612–953 Hz.
   - The band-limited energy ACF follows the Gaussian (Siegert) prediction and adds nothing (§5).
3. **Independent upper bound:** the satellite core of driven ladder group A #1 (v2 951) has HWHM 363 Hz, so Γ ≤ 363 Hz.
4. **History with the user (read before you say anything).**
   - For months the user held Γ ≈ 427 Hz from their own v3/v7 quadrature-ACF fit and firmly rejected the interpolation argument (Sept–Oct 2026).
   - On 2026-11-30/12-01 they asked for the background check and then for the database/run IDs to verify it themselves. They had not said whether they accept it when the topic was parked.
   - Present data, not argument. Don't reopen it unless asked.

## 1. Constraints and how to work
- **Hard constraints** (from `C:\Users\sforstner\csqcodes\CLAUDE.md`):
  - Never touch `C:\Users\sforstner\csqcodes-codex\`.
  - Databases are read-only: open them with `sqlite3` `mode=ro`.
  - Set the database path explicitly in every script.
  - No pip/conda installs.
- **Style:** short code, minimal comments, temperature in plot labels, full `C:\` paths in replies, short answers. New memo versions and commits only when asked; the branch is `analysis_2026`.
- **Running Python:** prepend `C:\Users\sforstner\anaconda3\envs\qcodes;…\Library\bin;…\DLLs` to PATH and call that env's `python.exe` (PowerShell). Don't use `conda activate`, and don't use Python heredocs in Bash (they hang).
- **Claude Code memory:** `C:\Users\sforstner\.claude\projects\c--Users-sforstner-csqcodes\memory\`. Relevant files: `autocorr-datasets.md` (most complete log), `energy-acf-raw.md`, `trace-sitpos.md`, `energy-frequency-test.md`.

## 2. Data access gotchas
- **Loader:** `AC\acf_core.py`, `load(db, run, maxsamp)` returns x, y, dt, bursts and T_mK.
  - `load_fast` is slow on v3/380.
  - `extract_1d` takes more than 10 min per run and is unusable.
- **Row layout:** each results row holds one dependent parameter, so x and y sit in different rows; `select x,y` gives NaN.
- **Bursts:** ~1 s each, with a 7-sample gap between them.
- **Configuration** must come from the snapshot.
- **Demod numbering:**
  - Python (zhinst/QCoDeS) is 0-based and the LabOne GUI is 1-based.
  - In all scripts and memos here, "demod 4" means `zurich_demods4` = GUI **Demod 5**, and "demod 3" (v23) = GUI Demod 4.
  - In v3/v7 the GUI's Demod 4 (index 3) *was* at 110–220 kSa/s, but the script read index 4. This is a plausible source of the user's belief that the traces were taken at 100 kHz.
- **Runs that fail to load:** v3 386 and 390 ("too many indices"); skip them. v23 run 60 has no `time_param`.
- **Names that don't match the configuration:** v6 301–325 and v7 45–94 are named `backgautocorr_thermal_130MHznofilter`, but the snapshot has demod 4 at 136.385 MHz. Neither shows a mechanical line.

## 3. The acquisition artefact (v3, v6, v7; also v8 at 8×)
**Acquisition script** `C:\Users\sforstner\csqcodes\experiments\zurich_experiments\takedemodtimetrace_long.py`:
- line 28: `demod_ch=4`;
- line 38: `SAMPLING_RATE = 109.86e3`, which is the DAQ-module grid columns, not the demod rate;
- line 92: `daq_module.grid.mode(2)`, which is linear interpolation.

The demod's own rate is never set.

**Snapshot** (v3 381, v3 388, v7 45): `zurich_demods4` has rate 1716.6 Sa/s, timeconstant 162 ns, order 3. That makes the demod about 1 MHz wide.

**Evidence in the data:**
- **Kinks:** in v3 381 and v7 45, x is piecewise linear. The second difference is nonzero only once per 64 samples, always at the same phase (2.8% of samples). In v23 run 55 it is nonzero at 95% of samples. Run 380 uses a 220 kSa/s grid (128×).
- **Variance:** cyclostationary, 1.48 at the true samples ("knots") and 0.75 midway.
- **Spectrum:** sinc² nulls at multiples of 1716.6 Hz.
- **Energy ACF:** an undamped 1716.6 Hz ripple.

Scripts: `acf_interp_test.py`, `acf_interp_fig.py`, `acf_knots.py`, `acf_energy_ripple.py`, `acf_energy_knots.py`.

**Stored-trace quadrature ACF, exponential fit over 0–12 ms** (`acf_bg_compare.py`, from the `acf_energy_raw.npz` `_C` keys):

| set | demod 4 | τ | Γ |
|---|---|---|---|
| v3 380–385 autocorr | 137.99 MHz (on the mode) | 0.377 ms | 422 Hz |
| v3 388/389/391 background | 130 MHz (8 MHz off) | 0.382 ms | 417 Hz |
| v7 45–94 "background" | 136.385 MHz | 0.378 ms | 421 Hz |

**True samples only** (`acf_knot_psd.py` → `acf_knot_psd.npz`, `acf_knot_plot.py`):
- Spectra are white and consecutive true samples are uncorrelated: |ρ1| = 0.002–0.015 on the mode, 0.013–0.015 off it.
- The signal/background spectrum ratio is flat. At 2σ, the mode share of the sample variance is β < 0.041 if Γ = 427 Hz and β < 0.018 if Γ = 150 Hz.
- The folded-Lorentzian fits pick up only narrow spurs about 10–16 Hz wide.
- Noise folding: the 3rd-order NEBW is 0.094/TC = 579 kHz per side, so about 1.16 MHz of noise lands in 1716.6 Hz. The line's peak/floor drops by about 675×.

**Corrected energy ACF** (`acf_energy_shape.py`, `acf_energy_clean.png`):
- After dividing out the clock-phase variance, its shape is exactly linear interpolation of uncorrelated knots (rms 0.002).
- Any field τ_q ≤ 0.12 ms fits equally well.
- The plain exponential fit gives Γ_E 271 Hz, which is meaningless here.

Memo: `AC\memos\acf_energy_ripple_memo_v2.pdf`. It does not yet contain the τ_q scan, the mode-share test or the background comparison.

**v8 1808–1811** (demod at osc0 = 140.585 MHz) show a real line:
- +4.92 kHz from the demod frequency, Γ ≈ 3.96 kHz HWHM, peak/floor 12.
- But demod 4 ran at 13.7 kSa/s and was filled 8× (true spacing 73 µs, Nyquist ±6.9 kHz).
- Treat its ACF Γ (4.08 kHz) with the same caution; it has not been re-analysed on true samples.

## 4. Dataset map (thermal x/y traces)
| set | database, runs | T | status |
|---|---|---|---|
| v3 autocorr | `CD12_B5_F4v3.db` 380–385 | 34 mK | interpolated 64× (128× for run 380); no line in true samples |
| v3 background | `CD12_B5_F4v3.db` 388–391 | 34 mK | demod 130 MHz; same ACF as signal |
| v6 "background" | `CD12_B5_F4v6.db` 301–325 | 34 mK | demod 136.385 MHz; white |
| v7 "background" | `CD12_B5_F4v7.db` 45–94 | 34 mK | demod 136.385 MHz; white; sensor in CB tail |
| v8 line | `CD12_B5_F4v8.db` 1808–1811 | ~136 mK | real line, 8× filled |
| v8 other | `CD12_B5_F4v8.db` 1170–1179, 1472, 1793–1796 (backgrounds); 1854–1857 (narrow line −0.32 kHz, Γ 550–650 Hz, among spurs) | ~136 mK | |
| v23 series | `CD12_B5_F4v23_23_10_25_repaired.db` 55–155, 7 gate steps × 5 runs | 175 mK | demod 3, real 110 kSa/s; line in all steps except 4 |

`AC\acf_bg_survey.py` → `acf_bg_survey.csv` lists every run with "autocorr" in its name, across databases, with its demod/osc settings and gates.

## 5. v23 details
Scripts: `acf_v23.py` (cache `acf_v23.npz`, summary `acf_v23.json`), `acf_v23_short.py`, `acf_v23_short_fit.py`. Memo: `AC\memos\acf_memo_v2.tex`.

- **Lines:** −0.64 to −1.01 kHz from the demod frequency.
  - Γ_q is fitted on |g1| from lag 4, because lag 1 is the detection chain.
  - The band-limited data ("F" keys) use a Gaussian filter centred at −0.9 kHz with σ = 3 kHz.
- **Band-limited energy ACF:**
  - It matches the Gaussian prediction from the measured quadrature ACF.
  - The fast 0.1 ms drop is mostly the band filter itself. The line share in the band is only 0.10–0.26 and enters the energy ACF squared.
  - Siegert fit with line/floor fixed from the spectrum: Γ 870–1210 Hz. This is model-dependent: 550–1230 Hz depending on the fit window and the slow-term treatment. With β free, the fit collapses to β = 0.02.
  - **Quote Γ_q, not the energy-ACF Γ.**
- **Slow plateau:** a few % with τ_E ≈ 2.2 ms. It fails the two-band B/β² test, so it is background or detection chain, not mode energy.

## 6. Open items (none requested yet)
1. Memo v3 of `acf_energy_ripple_memo`: add the τ_q scan, the mode-share test and the background comparison (`acf_bg_compare.png`, `acf_knot_psd.png`). About 10 min.
2. Recommend new-measurement settings:
   - read the demod that is actually configured;
   - demod rate ≥ 14 kSa/s (better 110 kSa/s);
   - TC such that the filter bandwidth is below half the sample rate (about 10–50 µs, order 3–4), centred on the line;
   - grid rate equal to the demod rate, or `grid.mode(4)` (exact), so there is no interpolation.
3. Re-analyse v8 1808–1811 on true samples (73 µs spacing).
4. Cross-check against the satellite-core width, Γ ≤ 363 Hz. That fitting is the next topic and lives in `C:\Users\sforstner\csqcodes\dataprocessing\Stefan\squeezing\`.

## 7. Git state
- Everything listed above that was created since commit `02ca858` is untracked in `AC\`, including the `acf_bg_*`, `acf_knot_*`, `acf_energy_{knots,ripple,shape}`, `acf_mode_share` and `acf_v23_short*` scripts, PNGs and memos.
- `*.npz` caches are gitignored and exist only locally.
- Nothing has been committed for this topic.
