# Handoff: how to process autocorrelations (demodulated x/y time traces)

Written 2026-10-07 from the CD12_B5_F4 autocorrelation work. A recipe for the next agent, not a
results summary. General environment, database and memo rules: `dataprocessing/Stefan/HANDOFF_analysis_lessons.md`
(read that first). Code: this folder. *CD12* marks device-specific values.

## 0. What the user wants (keep these)
- Short code, minimal comments. Time estimate up front for anything > 2 min. Temperature in every plot label.
- Memos in `memos/`: text at most half a page, then figures and a table of the fitted numbers. Plots zoomed on
  the part that carries information.
- **Quadrature result:** exponential over 0-12 ms, Gamma = 1/(2 pi tau). The user regards *CD12* v3/v7
  Gamma ~ 427 Hz as correct. Don't re-argue artefacts once the user has decided ("don't overthink it").
- **Energy autocorrelation = raw <E(t)E(t+tau)>, E = x^2 + y^2 as measured. Never subtract the mean of z or of E.**
  It tends to the constant <E>^2; plot in units of <E>^2 and mark that level. The mean-subtracted autocovariance
  was rejected ("that's just the quadrature ACF squared").
- Check your own claims against the user's other evidence before concluding. Example: the driven-blob
  orientation was first read as "not Duffing"; the user pointed out that the satellites prove Duffing dynamics,
  and the resolution was detector gain, not physics.

## 1. Find the traces
- Time traces: `runs.parameters` contains `time_param,x,y,...` (spectra contain `freq_param,avg_psd`). Group the
  experiment names with digits replaced by `#`, then group runs by configuration from the snapshot (gates
  `chNN/parameters/dc_constant_V`, `zurich_oscsN/parameters/freq`, `zurich_demodsN/parameters/{freq,rate,timeconstant,order}`).
- Classify by snapshot, not by name. `backg...` runs can contain the signal. `fidelity`, `decaytime`, `_test`
  are charge readout. A run demodulated away from the mixing frequency has no line.
- Some runs are empty: wrap loads in try/except. Example: `acf_find_v8.py` (survey + quick Gamma per run).
- *CD12* datasets: v3 380-391 and v7 45-94 (34-36 mK, group A gates, demod 4); v8 1808-1811 (137 mK, line at
  +4.9 kHz); v8 1858-1861 (ring-up/down, 37.5 mV drive); v23 55-155 (175 mK, 7 gate steps x 5 runs, demod 3, full rate).

## 2. Load
- One dependent parameter per results row: read x and y per channel (`where x is not null order by id limit N`)
  and assert equal `time_param`. `acf_core.load(db, run, maxsamp)`; `load_fast` is slow on very large runs.
  Never `extract_1d` for traces (>10 min/run).
- Records are bursts (~1 s) with short gaps: split where diff(t) > 1.5 dt; compute everything per burst and
  average, weighting by length.
- **Check demod `rate` (snapshot) against 1/dt.** If 1/dt > rate, the DAQ grid (`grid.mode(2)`) interpolated
  between demod samples. Signatures: spectral nulls at multiples of the rate, a non-decaying ripple at the rate
  in the energy ACF, <E^2>/<E>^2 = 2.10. Report it as a fact; the user decides what it means.
- Temperature: daily min/max file per device (`acf_core.temp_mK`, point `TEMP_LOG` at the device's file). It
  cannot resolve steps within a day; use nominal temperatures in run names for those.

## 3. Quadrature ACF
- z = x + iy, burst mean removed. C_z(tau) = <dz*(t) dz(t+tau)> by FFT: zero-pad to 2^k, divide by (N - lag).
  `acf_core._acf`, `acf_stack`.
- Plot |g1| = |C_z|/C_z(0) and Re g1 (Re g1 oscillates at the mode-demod detuning; |g1| does not).
- Fit a e^{-t/tau} + c over 0-12 ms, lag 0 excluded. Narrow windows with a free offset fail.
  Full-rate data: the first 1-3 lags are the demod filter / detection chain (|g1| ~ 0.3 at lag 1); start at lag >= 4.
- Better shape: zero-slope damped oscillator e^{-t/tau}[cos wt + sin wt/(w tau)] (`acf_dcos_fit.py`). A
  free-phase cosine gives a hump at t=0; double exponentials came out degenerate.
- Cross-check with a Lorentzian + white floor fit to the PSD of the same z. **Normalise the PSD by its floor
  before `curve_fit`** (raw ~1e-13 values make bounded fits return p0).
- Combine runs of one configuration; error = run-to-run spread / sqrt(N).

## 4. Energy ACF
- Raw <E(t)E(t+tau)> per burst, E = x^2 + y^2, nothing subtracted; normalise by <E>^2 only for plotting.
- Gaussian (Isserlis) reference per burst, with burst mean z0, C = <dz* dz>, D = <dz dz>:
  `<EE> = <E>^2 + |C|^2 + |D|^2 + 2|z0|^2 Re C + 2 Re(z0*^2 D)`; for X = x^2: `<X>^2 + 2 Cxx^2 + 4 x0^2 Cxx`.
  Data minus this = non-thermal dynamics. Thermal: <E^2>/<E>^2 = 2. Code: `acf_energy_raw.py`, `acf_v23.py`.
- Always do x^2 and y^2 separately: a mode-demod detuning gives antiphase structure that cancels in E; gain or
  variance modulation shows in phase in both.
- **Broadband E is dominated by detection noise.** Slow power fluctuations of the chain give a plateau
  (*CD12*: 4-4.5 % of <E>^2, decaying over tens of ms, present with no line at all). The mode's own energy
  correlation is ~beta^2 (beta = mode share of the power; *CD12* v23: 1-3 %), i.e. invisible.
- **Band-limit before squaring:** z through a Gaussian filter of width sigma around the line, then square. Repeat
  with a second sigma (e.g. 3 and 8 kHz): a real energy correlation survives both; a filter-edge artefact
  (frequency wander converted to amplitude) shrinks in the wider band. Fit the excess (data - Gaussian) from
  after the filter's own correlation (~0.15 ms for 3 kHz) with B e^{-t/tau_E} + c; Gamma_E = 1/(4 pi tau_E).
- Energy outliving the field (tau_E >> tau_q/2) = frequency noise or slow transduction fluctuations; these
  data do not separate the two.

## 5. Driven traces (ring-up/ring-down, squeezing)
- Split driven/undriven segments on a 20 ms smoothed |z| (threshold mid between 5th and 95th percentile),
  trim 30 % at each edge. Undriven segments of the same trace are the control for everything.
- Reference each driven segment to its coherent response: dz = (z - mean) * e^{-i arg(mean)} gives
  dx_par (amplitude) and dx_perp (phase). Notch fixed instrumental lines (*CD12*: 15.0012 kHz coherent, driven only).
- **Find where the fluctuations are before choosing a band.** Complex PSD of driven (mean removed) vs undriven.
  Under strong drive the fluctuations about the driven state move to the satellites at +-omega_j (*CD12*: +29.7 kHz,
  HWHM ~300 Hz, ~70 Gamma). A band around the drive frequency is then empty and looks like a "squeezed"
  quadrature: it is not.
- Broadband variances can hide this: a deficit near the drive cancelled by extra driven noise at high frequency
  gave v_perp = 1.000 by coincidence. Always resolve by frequency.
- **Squeezing test in the satellite band:** z restricted to |f| = omega_j +- 0.6-1.2 kHz; subtract the floor
  measured in flanking bands of the *driven* segments as a full 2x2 covariance (the driven floor is higher and
  slightly anisotropic); undriven through the same procedure as a null test. `acf_v8_ellipse2.py`.
- Calibrate to thermal with the undriven mode variance per quadrature (same traces, small-signal gain), correcting
  for the Lorentzian fraction outside each band (`acf_v8_calib.py`).
- Compare with the linearised Duffing prediction, computed numerically (`acf_v8_ellipse.py`, Lyapunov equation):
  for omega_j >> Gamma, v_par/v_perp = omega1/omega2 = (u - dw)/(3u - dw), u = K n_d; at dw = 0 amplitude 0.67,
  phase 2.0 of thermal; v_par v_perp >= 1 always; squeezed quadrature >= 1/2. Satellites and ellipse are tied:
  I-/I+ = tanh^2 phi, variance ratio e^{4 phi}.
- **The detector is not linear for a large coherent motion:** amplitude excursions are read with dS/dA, phase
  excursions with S(A)/A. Satellite frequencies and widths do not depend on this; the ellipse orientation, the
  satellite power and I+/I- do. *CD12* v8 1858-1861: measured v_par/v_perp = 1.12-1.24 and both quadratures
  0.35-0.43 x thermal, i.e. orientation and area both off. Either the gain drops (g_par ~0.8, g_perp ~0.4) or the
  driven mode is colder (~46 mK). **Measure S(A) (V_pk vs drive on the same ladder) before claiming squeezing.**
- Short windows (re-referencing each window to its own drive phase) test slow frequency noise; remember they also
  high-pass the mode's own fluctuations, and the denominator is mostly white floor. Check the time scale of any
  excess with its own ACF (`acf_v8_shortwin.py`, `acf_v8_shortwin_acf.py`).

## 6. Workflow
- One script per analysis: load per run -> cache to `.npz` after every run -> fit and plot from the cache (seconds).
- Background long runs with `python.exe -u script.py > log 2>&1` and a Monitor that also matches
  `Traceback|Error`. Stop old monitors on the same log.
- Don't `import` analysis scripts that run at module level (it reruns them); copy the small helpers instead.
- Look at every fit plot: fits locked onto the detection-chain spike, the filter's own decay, or a bound
  (pinned) several times.

## 7. Code index (this folder)
| script | what |
|---|---|
| `acf_core.py` | load, burst split, `temp_mK`, FFT ACF, exponential fit, PSD |
| `acf_filter.py` | demod settings from the snapshot, filter bandwidth |
| `acf_quad.py`, `acf_dcos_fit.py` | quadrature ACF: exponential, damped oscillator |
| `acf_energy_raw.py` | raw energy ACF + Gaussian prediction + x^2/y^2, several groups |
| `acf_v23.py` | complete per-configuration pipeline: PSD, quadrature, broadband and band-limited energy (two bands), cache |
| `acf_find_v8.py`, `acf_v8_signal.py` | survey a DB; analyse candidate runs |
| `acf_v8_shortwin*.py`, `acf_v8_band.py`, `acf_v8_satband.py`, `acf_v8_ellipse*.py`, `acf_v8_calib.py` | driven blob: windows, bands, satellite, ellipse, calibration |
| `memos/acf_memo_v2.tex`, `memos/acf_v8_shortwin_memo.tex` | latest memos |
