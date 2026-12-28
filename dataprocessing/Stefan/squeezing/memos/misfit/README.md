# #1: trying to explain the misfit of the finite-excursion fits

This folder holds the story of the attempts to explain why the finite-excursion (stochastic Duffing) model does not fit dataset #1,
with the memos of the attempts (paths below relative to `memos/`). The fits with the model itself stay in `memos/finite_exc/`.

## The misfit
The finite-excursion fits of #1 (`memos/finite_exc/`, e.g. `curved_2wj_lines_v5`: flat background, 12.5 per bin; `delta_free_fit_v2`:
detuning per slice, 12.4) leave a systematic misfit on the seven fitted slices (0.55-5.9 mV):
- the shoulder next to the strong sideband (0.7-10 kHz) is too low (model/data 0.75-1.01);
- the strong side peak is too low at low drive (0.33-0.80 of its height), the tone too small (0.34-0.71);
- side peaks and tail want different parameters: k1 about 3.7-3.9 kHz for the peaks, about 6 kHz for the tail (`finite_exc/stoch_peaks`).

## Attempts to explain it
| date | attempt | memo | result |
|---|---|---|---|
| 11-16 Dec | drive-dependent noise level | `misfit/noise_level_fit`, `noise_level_flat_fit(_v2)` | helps (11.4 vs 12.5 per bin with a flat background), fails outside the fitted range; set aside as unspecific (user) |
| 16 Dec | 50 Hz lines around the drive as an extra drive | `misfit/extra_drive_50Hz` | no shape change |
| 19-21 Dec | readout filter / background subtraction | `readout_filter/` (summary: `section summary memos/readout_filter_summary`) | every fit 23-80 % worse; amplitude beyond +-15 kHz not trustworthy; parked |
| 22 Dec | step outward of the strong side peak | `misfit/step_fit` | 9.1 per bin, k1 3.59; the conflict moves into the step |
| 22 Dec | tone copies at +15 kHz (handoff) | `misfit/tone_copies` | something copies the whole signal 15 kHz up by a few per cent (bump at w_j + 15 kHz in every slice); refit 10.32 per bin (12.35 without), k1 6.07 -> 5.41 kHz; every region gains about 16 %, the shoulder still dominates; strength and origin of the copy open; 50 Hz comb kernel negligible |
| 22 Dec | f0 wander within rows (handoff) | `misfit/f0_wander` | episodic, #1 quiet within its rows; smearing never helps: not the misfit |
| 22 Dec | undriven line shape carried to the strong sideband (handoff) | `misfit/thermal_shape` | template fit: the undriven line (pedestal in place) at +w_j with 0.84-0.98 of its weight plus a narrow pair growing with drive; better than the stochastic fit on all 18 slices, 5.9 per bin on the fitted slices |

Earlier, from the sideband analysis: `sideband_A/sideband_1_local` (local fits need a step outward of the strong sideband; App. B: fast
f0 jitter with a quiet fraction reproduces the shoulder) and `section summary memos/freq_noise_summary` (slow f0 jitter excluded, fast not).

Handoffs: `agent-handoffs/HANDOFF_tone_copies_and_comb.md`, `HANDOFF_f0_wander.md`, `HANDOFF_thermal_shape_inherited.md`.
