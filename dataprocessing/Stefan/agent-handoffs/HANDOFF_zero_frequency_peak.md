# HANDOFF: the zero-frequency peak (incoherent peak at the drive frequency)

Status: planned 21 Dec 2026, not started. Baseline analysis (`FE_FILTER` unset). No phase information: only power
spectra and burst PSDs are stored, so the coherent tone cannot be removed by coherent averaging.

## Goal
Separate, around the drive tone (x = 0), three things that share the same few bins:
1. the coherent tone (delta peak, broadened only by the instrument and the bin),
2. the lines at multiples of 50 Hz around it,
3. the **zero-frequency peak**: an incoherent continuum from slow fluctuations of the driven state's mean amplitude
   (orbit picture: the m = 0 Fourier component, smeared by quasi-energy diffusion), width about the energy relaxation
   rate, expected to narrow and grow towards the bifurcation (critical slowing down).

All fits so far mask the tone window (|x| < 0.7 kHz) and constrain only its total power (3 %), so this region is unused.

## What is known
- `memos/finite_exc/extra_drive_50Hz.pdf` (16 Dec):
  - #4 (3.35-Hz bins) resolves lines at every multiple of 50 Hz out to beyond +-400 Hz. -50 Hz holds 0.50-0.58 of
    the tone at all drives 0.15-5.9 mV; +50 Hz holds 0.57-0.84 (more at low drive); +-100 Hz 0.06 at 5.9 mV, up to
    0.17/0.34 at 0.15 mV.
  - At high drive this is a phase modulation of 1.19 rad at 50 Hz (J1^2/J0^2 = 0.54).
  - Absent in the undriven run; much weaker (0.07) in run 115 (25 mV, other sensor working point).
  - Phase modulation does not change the sideband fits; amplitude modulation makes them worse.
- **User (21 Dec):** the 50 Hz lines are most likely the *mechanical mode driven by 50 Hz noise* (e.g. gate ripple
  modulating f0), not electronic pickup, which would be at the same frequencies but weaker. The memo's conclusion
  ("probably detection") is therefore open. Evidence for mechanics: the +-50 asymmetry and the growth at low drive.
  Evidence for detection: the near-constant -50 Hz line and the weak lines at the other sensor working point.
- If the lines are mechanical, they are a known narrow-band probe of the driven state's slow response, and the
  zero-frequency peak is the same physics with random input. Their ratio should then be the same at every drive.

## Data
| set | runs | bins | bursts | notes |
|---|---|---|---|---|
| #1 v2 | 1D 951-1025 odd; bursts 950-1024 even | 70.41 Hz | 140 per slice, ~0.7 s apart, NA ~ 10.2 periodograms each (`burst_view.NA`) | lines not resolved; tone 10 Hz below its bin centre; background 1187, undriven 1185 |
| #4 v4 | 152-224 even (`kerr_fit` "4 v4 152") | 3.35 Hz | none (v4 compacted) | resolves the lines; background 119, thermal 117 |
| #3 v4 29, #5/#6 v5, #7 v8 | see `kerr_fit.DATASETS` | check | check | check bin width before use |

Loaders: `kerr_fit.cached` (1D, all sets), `sideband_dk/burst_view._load` (bursts, read-only sqlite).
3.42 mV is excluded everywhere (user rule).

## Task 1: shape at full resolution (#4)
1. For every #4 slice take +-500 Hz around the tone at 3.35 Hz.
2. Fit: tone (instrument kernel with the tone's sub-bin offset; check the kernel on narrow fixed lines) + lines at
   k * 50 Hz (k = +-1..+-8, free heights) + a continuum centred on the tone (Lorentzian, free width and weight) + local
   flat background. Whittle likelihood with M from the scatter far from the tone.
3. Per drive: line heights relative to the tone (upper and lower separately), continuum width and weight.
4. Mechanical or detection?
   - Drive dependence of the line/tone ratios: an electronic phase modulation has one index at every drive; a
     mechanical f0 or force modulation follows the slope of the driven response and grows towards the bifurcation.
   - Upper/lower asymmetry: AM and PM together make the +-k lines unequal. Fit a_m, p_m and their relative phase from
     the +-1 and +-2 lines.
   - Fall-off with k beyond the mains harmonic content.
   - Run 115 (lines 0.07): what differs (sensor slope, gate voltages)?
5. Continuum: width and weight against drive; compare with the energy relaxation rate and with critical slowing down
   near the bifurcation; continuum/line ratio against drive (same susceptibility if both come from slow f0 noise).

## Task 2: burst-to-burst scatter (#1)
1. Per slice load the 140 burst PSDs (raw, no filter) and keep the bins within +-8 bins (+-560 Hz) of the tone.
   Mean mu_b and covariance across bursts.
2. Model per bin b: coherent power C_b (tone and 50 Hz lines: stable within a burst) times a common slow factor
   (1 + eps(t)) shared by all coherent bins (switching, f0 hops: a rank-1 covariance proportional to C_b C_b'), plus
   incoherent power N_b with chi^2 scatter, var = (2 C_b N_b + N_b^2) / NA. Fit C_b, N_b and var(eps).
   N_b across the tone window is the zero-frequency peak; the 50 Hz lines count as coherent here.
3. Checks: bins far from the tone and away from the sidebands must give C = 0 and reproduce NA ~ 10.2. Slices with
   switching steps (`rep_switch_count`, `burst_switch`) need the bursts split at the step or excluded.
4. Compare N_b with the continuum from Task 1 (#4) and, later, with the models.

## Later
- Model prediction: the stochastic simulations remove only the mean, so their spectra contain the continuum. Compare
  the stored S of `finite_exc/out_v1/all_TDflatd.json` (and the peak-weighted fits) in the tone window with N_b.
  The Jacobi model gives it from the m = 0 coefficient and the populations.
- Measurements that would settle it (not "drive far off resonance": if the lines are the mode's own response to 50 Hz
  components of the drive or force noise, off resonance both tone and lines are only weak electrical feedthrough, user
  21 Dec):
  - inject a weak known extra tone or modulation at f_d +- Delta (Delta not a multiple of 50 Hz) and map the mode's
    response to it against Delta and drive: the calibrated version of the same physics, which predicts the 50 Hz
    line heights;
  - sweep the drive frequency across the resonance at fixed amplitude: a mechanical response favours the 50 Hz line
    on the side nearer f0, a detection modulation only scales with the tone;
  - clean the 50 Hz out of the drive and gate lines (filters, battery supplies) and see whether the lines drop;
  - vary the sensor working point, and record I/Q traces so the tone can be removed by coherent averaging.

## Output
New memo folder `squeezing/memos/zero_freq_peak/` (one subfolder per topic); scripts in a new `squeezing/zero_freq/`
with outputs in its `out/`. Short code, minimal comments. Wrap-up memo in `section summary memos` at the end.
