# HANDOFF: tone copies at +-15 kHz and the 50 Hz comb kernel in the line-shape fits (#1)

Status: planned 21 Dec 2026, not started. Baseline analysis (`FE_FILTER` unset). Two corrections to the model spectrum,
to test as misfit candidates. Numbers from `squeezing/finite_exc/line_vs_tone.py` -> `finite_exc/out_v1/line_vs_tone.json`.

## 1. Copies of the tone at multiples of 15 kHz (the promising one)
**Finding (#1, 1.65-8.5 mV):** the fixed lines (`out_v1/fixed_lines_1.json`) are copies of the central peak (|x| < 0.7 kHz).
- Each holds a nearly constant fraction of the central peak's power while that power grows 2.2x (1.65 -> 5.9 mV).
- In the background run they are about 1000x weaker (+15 kHz: 5.5 fW in N against ~3500 fW at 4.1 mV).
- Positions: +-15, +-30, +-45, +-60, +-75 kHz, plus a family at +-21.7, -23.5, +-38.4 kHz (the "7.5 kHz comb").
- Fractions of the central-peak power: **+15.0 kHz 4.5-6.6 %** (1.65-4.9 mV); -21.7 kHz 0.7-1.2 %; -15.1 and -14.6 kHz
  0.4-0.7 % each; +-30, +-45, +-60 kHz 0.1-0.4 % each. All clean lines together about 10-12 %.
- Strongly asymmetric (+15 is about 10x -15), so not a plain AM or PM modulation; origin open (spur mixing in the
  detection or lock-in, a 15 kHz pickup on a gate or the sensor, ...).
- Lines on a sideband are contaminated and were left out: +-6.5 kHz at 2.4-2.9 mV, +15 kHz above 7 mV.

**Why it matters:** whatever copies the tone presumably copies the whole signal, including the mechanical sidebands.
That puts a copy of the strong sideband at w_j + 15 kHz with about 5-7 % of its power: as broad as the sideband, moving
with drive, never masked (only the narrow tone copies are masked). It lands in the 10-30 kHz flank where every fit
misses. Distinguishable from the curved 2 w_j line (that one sits at 2 w_j, the copy at w_j + 15 kHz).

**Tests:**
1. Look first: residuals of v5 / the delta-per-slice fit around w_j + 15 kHz (and -w_j + 15, w_j - 15, +-30) per
   slice; a bump that moves with w_j is the signature.
2. Model: mu = N + A_T * (S(x) + sum_k e_k S(x - k*15 kHz)) + b, with S the incoherent model spectrum on the data bins
   (15 kHz = 213.0 bins of 70.41 Hz, so shift on the bin grid). The coherent tone (coh) is not in S, and its copies
   stay masked. Start with e_+15 free (expect ~0.05) and e_-15, e_+-30 fixed to the measured tone fractions; then all
   free. Where: `finite_exc/d2fit.mu_of` (used by every stochastic fit and by jacobi_dfree via DF.mu_of), behind an
   option so the default stays unchanged.
3. Refit v5 (flat background, `thermal_duffing_fit.py TDflat7`) and the delta-per-slice fit (`dfree_fit.py`) with the
   copies; compare the misfit by region (`filter_regions.py`) with the fits without them.
4. Check that the fitted e_k agree with the tone-copy fractions; if they do, the copy is in the detection (acts on the
   whole signal).

## 2. The 50 Hz comb as a convolution kernel (correctness, small effect)
**Finding (#4, 3.35-Hz bins, resolved; 1.65-5.9 mV):** of the power within +-0.7 kHz of the tone, the carrier (delta)
holds 0.36-0.38, the +-50 Hz lines 0.21-0.23 each, +-100 Hz 0.03-0.04 each, all lines out to +-400 Hz 0.58-0.60,
the continuum between them about 0.04. At 0.15-0.5 mV the carrier is 0.21-0.28 and +50 > -50 Hz (0.20-0.27 against
0.11-0.17). #1 (70.41-Hz bins): the centre bin holds 0.30-0.33 of the central power, consistent. The +-50/100 Hz part
matches a 1.19 rad phase modulation (carrier 0.455, +-50 Hz 0.249 each); the lines from +-150 Hz out carry ~8 %, far
more than that modulation predicts. User (21 Dec): the comb is most likely the mode driven by 50 Hz noise
(`HANDOFF_zero_frequency_peak.md`).

**What to do:** convolve the simulated spectrum with the normalised measured central-peak shape (per drive, from #4,
including its asymmetry at low drive) before it is binned to 70.41 Hz (`thermal_duffing_fit.task` -> `DM.to_bins`;
the simulation resolution is about 35 Hz). Kernel rms width about 80-90 Hz.

**Expectation (worked out 21 Dec):** a convolution conserves power, so the tone constraint (total within +-0.7 kHz)
is already right. Peak height after convolution: sum_k p_k / (1 + (50k/G)^2), i.e. about -10 % for a side peak of
half-width 200 Hz and -4 to -7 % at 300-400 Hz; flanks and tail unchanged. It lowers the model's peaks further, while
the unweighted fits already reach only 0.4-0.5 of the strong peak, so it should not close the side-peak gap. The
physical version was tested in `memos/misfit/extra_drive_50Hz.pdf` (drive phase-modulated by 1.19 rad: misfit 6.05
-> 6.09). Include it for correctness in the next round of fits, not as a fix.

## Rules
Baseline only unless asked (`with_filter.py` for the filtered variant); new outputs under new names (never overwrite
out_v1 / out_jacobi files); 3.42 mV excluded; one 12-process job at a time; memos as new files in `squeezing/memos/misfit/`.
