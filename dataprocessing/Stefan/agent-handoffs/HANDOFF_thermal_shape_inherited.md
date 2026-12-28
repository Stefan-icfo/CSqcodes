# HANDOFF: is the undriven thermal line shape carried over to the strong sideband?

Status: planned 21 Dec 2026, not started. Baseline analysis (`FE_FILTER` unset). Misfit candidate for the #1 line-shape
fits (see `memos/finite_exc/curved_2wj_lines_v5.pdf`, `jacobi_dfree_all_v2.pdf`, the peak-weighted stochastic fits).

## Hypothesis (user, 21 Dec)
By eye, especially in the weaker-driven slices, the driven spectrum looks like the undriven thermal line, its peak and
its long one-sided tail unchanged in shape, moved so that its peak sits on the strong sideband at +w_j.

## Physics so far
- Position: standard. The strong sideband is the mode's own thermal motion dressed by the driven amplitude: small
  fluctuations oscillate at the drive plus (2u - delta), u = K n_d, pulled to w_j by the +/- coupling (squeezing),
  which also makes the weak sideband as a mirror image with relative weight 1/R. With white noise and damping the
  undriven line and the sideband are Lorentzians of the same width Gamma, so the shape is trivially retained.
- Shape: #1's undriven line is far broader than Gamma (free fit 2.4 kHz against 0.43-0.47 kHz from the satellites,
  plus a tail to beyond +30 kHz). For the sideband to inherit it, the broadening must move the dressed frequency
  one-to-one:
  - slow f0 changes (slower than about 1 ms) are NOT inherited: the driven amplitude readjusts, d w_j / d f0 =
    0.02-0.08 at strong drive (`section summary memos/freq_noise_summary.pdf`);
  - fast f0 jitter (faster than the amplitude can follow) IS inherited one-to-one, the weak sideband getting the
    mirror image: the fast-jitter model of App. B of `memos/sideband_A/sideband_1_local.pdf` (quiet fraction 16-33 %)
    reproduced the shoulder in absolute power within 10-20 % from 0.55 to 5.9 mV;
  - thermal Kerr spread (stochastic and Jacobi models) is inherited with a different shape: under drive the spread
    follows the orbit-frequency dispersion nu(h) of the driven state (which even dips before it rises), not the
    undriven K n. Possibly why those models need k1 ~ 6 kHz for the tail but ~ 3.7 kHz for the side peaks.
- So if the impression holds quantitatively, it points away from the single-mode thermal-Kerr picture, towards fast
  jitter or a broadening of the undriven line that the drive carries along.

## Test 1: template fit (the main test, 30-45 min)
- Template U(x): the undriven line, P - N of run 1185 with background 1187 (70.41-Hz bins, same as #1), smoothed
  enough not to inject its own noise (e.g. running mean, or the quasistatic fit plus a smoothed residual). Alternatives:
  the mean of the lowest rows (10-30 uV), or the realigned undriven line from `HANDOFF_f0_wander.md` (preferred once it
  exists: the slow-wander part of the width should NOT be inherited).
- Model per #1 slice: N + floor + a U(x - x_s) + b U(-x - x_s) (mirrored, for the weak sideband) + optional narrow
  Duffing part (a Lorentzian pair at +-w_j, width Gamma_sat), the tone window |x| < 0.7 kHz and the fixed lines masked
  as in the fits. x_s puts U's peak on the tracked strong side peak (`finite_exc/out_v1/stageA_1.json`, main x0; or
  rowdata wsat_kHz), free within +-0.3 kHz. Fit a, b (expect b ~ a/R), the narrow part and the floor.
- Likelihood: the Whittle term of the fits (pairs of bins, M from the burst scatter; `fe_data.data()`,
  `d2fit.nll`/`pairs`), so the misfit per bin is directly comparable with v5 and the delta-per-slice fit; misfit and
  model/data area by region as `filter_regions.py` (weak side, 0.7-10, 10-20, 20-30 kHz).
- Read-out: misfit against v5 per slice and region; a and b against drive; the share of the narrow part (the quiet
  fraction of App. B?).

## Test 2: tail length against drive
- Per slice measure the tail beyond the strong side peak in kHz (e.g. the offset from the peak where P - N falls to
  1/2, 1/e and 1/10 of the peak height, and the first moment over [w_j + 0.7, w_j + 15] kHz), and the same on U.
- Inherited shape: the tail length stays the same at every drive and equals U's. Driven-state dispersion: it changes
  with drive. Compute the same numbers on the v5 and Jacobi model curves for contrast.

## Test 3: mirrored tail on the weak side
- An inherited shape puts a mirrored tail below -w_j at about 1/R^2 of the strong side's. Compare the weak-side region
  of the data with v5 (model/data area there is 0.95-1.09 now) and with the template fit's b term.

## Other datasets
#4 (v4, 3.35-Hz bins, background 119, thermal 117) and #3-#6 for the same template test if #1 supports the hypothesis.

## Output and rules
Scripts in `squeezing/finite_exc/` (outputs in `finite_exc/out_v1/thermal_shape/`), memos in `squeezing/memos/misfit/`;
short code; never overwrite existing outputs; 3.42 mV excluded; read-only database access; one 12-process job at a time.

## Related: core + step fit (running 22 Dec 2026)
Phenomenological version of the inherited shape in the full-spectrum stochastic fit: `finite_exc/dfree_fit.py ... step` splits each
slice's incoherent part into the stochastic core q*S and a step (1-q)*W*J (W = the slice's incoherent weight, so the sum is kept; J an
edge of half width 0.35 kHz at the tracked strong side peak, falling as exp(-x/17 kHz)); q per slice is the only extra parameter
(user: keep core + step at the undriven weight). Outputs out_v1/fit_TDflatd_step_{a,b}.json; memo memos/misfit/step_fit (done 22 Dec: 9.1/bin, k1 3.59; conflict moved into the step).

## Consistency check, low priority (user, 22 Dec): kicks + the mode's own Kerr shift
Not to spend hours on; check for consistency at some point.
- Idea: a mode kicked now and then (sudden force changes) rings down; a hardening mode sweeps down in frequency and leaves the same
  power at each frequency, so each ring-down is a flat plateau from f0 up to f0 + K E_kick (a step at the resonance); exponential kick
  energies give the measured undriven shape (sharp edge, p = 0, exponential fall). App. B's argument against the mode's own energy
  (p = 0 instead of p = 1) assumed a thermal energy spread. Under drive the kicks would put excursions outward of the strong sideband
  (weight conserved, weak side small, core growing with drive).
- Consequence: the undriven area would contain kick energy, so n_d is underestimated and K overestimated (true K smaller by the
  thermal share of the area); same direction as the group-A inconsistency in satellite_strong_weak.
- Against it (user): on the first device the same one-sided behaviour appeared with the tail on the OPPOSITE side, in a much less
  nonlinear (also hardening) mode. The own Kerr shift always puts the tail on the hardening side and scales with the nonlinearity, so
  this argues against kicks + own Kerr (and also against tension coupling to other modes, which only raises the frequency).
- Test if wanted: Jacobi orbit ensemble (pt_jacobi.py / jacobi_dfree.py) with a ring-down population P(h) ~ S(h)/|dh/dt| for random
  kicks instead of laws B/V, mean kick energy from the undriven 17 kHz; or the stochastic simulator with Poisson kicks.
- Direct discriminator (needs a measurement): a time trace of the undriven mode; thermal motion with or without frequency jitter has
  <E^2>/<E>^2 = 2, kicks give more. No group-A trace exists.
