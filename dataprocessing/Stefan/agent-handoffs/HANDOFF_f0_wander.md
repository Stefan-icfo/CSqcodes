# HANDOFF: f0 wander - unlocked at low drive, quiet at drive?

Status: planned 21 Dec 2026, not started. Baseline analysis (`FE_FILTER` unset).

## Question
`sat_dw_lowrows.png` (`memos/kerr_memo_short_v29-v31`, made by `squeezing/sat_dw.py`, `low_rows`) shows the mode position
of the low-drive rows moving by about 1-3 kHz from row to row in every dataset. The burst analyses found no jumps within
#1's driven slices. Is f0 wander suppressed by the drive (locking, TLS saturation at large amplitude), or just episodic?
Does wander within a row matter for the fits or for the thermal calibration?

## Known (21 Dec)
- #1's ladder runs in time order with drive: 0.01-0.46 mV are the first 36 min (2 Aug 16:29-17:05), 0.55-8.5 mV the
  last 27 min.
- Low rows: the mode position moves about 2 kHz, with a step at about 30 uV (16:39). The stochastic delta-per-slice
  fit jumps there too (1.6-2.0 kHz at 10-25 uV, 3.8-4.8 kHz at 36-62 uV).
- Driven rows 0.55-5.9 mV: per 7-s block detuning from (w_j, n_d) via w_j^2 = (u - dw)(3u - dw), u = K n_d,
  K = 2.28 kHz (the `rep_f0.py` relation on `sideband_dk/rep_blocks.npz`). Within a slice the 10-90 % span is 0.22-0.70 kHz
  at block noise 0.06-0.30 kHz, so the real wander is about 0.1-0.2 kHz at most; the slice medians stay within +-0.1 kHz
  (neighbouring slices differ by a median 0.07, at most 0.19 kHz).
- Repeat ladders $2/$3 (same drives; 0.55-5.9 mV about 8 h after #1): slice medians spread 0.33-0.55 kHz, neighbours
  differ by up to 0.9-1.15 kHz, spans of 1-2 kHz within the switching runs (hops of about 0.9 kHz, about one per
  11-12 min).
- Locking is partial: at strong drive the sideband positions hardly follow f0 (d w_j / d f0 = 0.02-0.08), because the
  amplitude adjusts so that f0 + K n stays near the drive; but n_d and R follow f0, so the per-block detuning sees f0
  changes in full.
- Reading so far: #1's driven part was simply quiet (episodic activity); the repeats, with hops at the same drives,
  argue against a general suppression by the drive. Not a misfit candidate for #1's seven fitted slices (positions move
  <= 0.02 kHz, R <= 5-10 %).

## Task 1 (the cheap check, 30-45 min): wander within rows where the mode is not locked
Data (v2, read only):
- #1 low rows: 0.01-0.46 mV, 22 slices, bursts in the even partner runs of 950-1025 (140 bursts, about 0.7 s apart,
  about 10.2 periodograms each; `sideband_dk/burst_view._load`).
- Repeat ladder low rows: rep1 and rep2 at 10, 12, 14, 17, 21, 25, 30, 36, 43, 52, 62, 74 uV and up (burst runs 1032,
  1034, ... even; 1D runs odd; 9 min and about 700 bursts each), from 2 Aug 18:07, half an hour after #1 ended:
  hours of unlocked f0(t). Also 12 and 14 uV in runs 1028-1031 (17:53).
- Undriven reference: burst run 1184 (8.6 min, 3 Aug 07:47), partner of 1185; background 1186/1187.
Method: per group of 5-10 bursts (3.5-7 s) fit the line position by shifting a template (the row mean, or 1184's
mean), as `sat_dw.low_rows` does for whole rows, on (P - N) with N from 1187, within about +-3 kHz. Position noise from
the scatter of shuffled groups.
Output: f0(t) per row; within-row rms and 10-90 % span against the noise; steps between rows; hop sizes and waiting
times; compared with the driven-row witness (per-block detuning) of $1/$2/$3.
Decide: (a) much more wander within low rows than within driven rows (at similar times) means the drive suppresses
it; (b) similar statistics mean it is episodic.

## Task 2: consequences
Which calibration is affected: the main (model-free) route, since `sideband_1_mf` (`sb_mf`, `sb_win`, `rep_ladder`,
`own_cal`: n_d, theta, the tone-based K), uses the summed area A0 and the model-free detuning dw_tone, so wander touches it
in neither way. Only the older routes still use `kerr_fit`'s fitted calibration: route A (rowdata K_row) and the DK
sideband fits (`sb_dk_fit`: K_A, K_R, Kth_dk), plus theta of the earlier fits (`th_fit`). The two areas differ by 1.63x
(summed 193 590 fW, fitted 118 998 fW).
- Summed undriven area (`sb_mf` A0): wander conserves it. Check: the sum of run 1184's bursts realigned (each group
  shifted back) equals the sum without realigning; also check whether the area per burst group changes with the f0
  state (charge switching near the sensor could change the transduction).
- Fitted calibration (`kerr_fit`: quasistatic line, Gamma fixed to the satellite width 0.43-0.47 kHz): fit the
  realigned (de-wandered) undriven line and the raw one; compare f0, eta, K_th and the fitted area. Wander broadens
  both sides, while the model's only free broadening is its one-sided Kerr tail, so the fit has to compensate with eta,
  the floor and f0. Note the free-width fit of the undriven line gives Gamma 2.4 kHz against 0.43 kHz from the
  satellites.
- Detuning: the calibration run is from 3 Aug 07:47, 15 h after #1. Compare its f0 with each #1 slice's in-situ detuning
  (per-block witness). The offset enters route A (u changes by about 2/3 of a dw change), the sideband fits and the
  question whether R "singles out the undriven line's detuning".
- If the low rows wander a lot within a row: give the low-drive slices of the stochastic fits (10-460 uV) an option to
  average the simulation over a few detunings with the measured weights.

## Rules
Baseline only (`with_filter.py` for the filtered variant); new outputs under new names in
`squeezing/finite_exc/out_v1/f0_wander/` (code in `squeezing/finite_exc/`); memos in `squeezing/memos/misfit/`; 3.42 mV excluded; read-only database
access; one 12-process job at a time.
