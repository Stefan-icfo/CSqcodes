# Handoff: lessons from the CD12_B5_F4 analysis (QCoDeS DBs, spectra, autocorrelations)

Written 2026-10-05 from the CD12_B5_F4 sessions (Kerr memos, autocorrelation memos). Meant for a new
project: a temperature analysis of another device measured with the same QCoDeS + Zurich + QDAC setup.
Items marked *CD12* are device-specific (paths, runs, frequencies); re-derive them for the new device.

## 1. Ground rules (the user's, keep them)
- Databases are read-only: `sqlite3.connect("file:<path>?mode=ro", uri=True)`. Never DROP/ALTER/TRUNCATE/VACUUM,
  no `remove_run`, no pandas `to_sql`. Set the DB path explicitly in every script (`initialise_or_create_database_at`),
  never rely on the global `qc.config` default.
- No pip/conda installs (the env is shared with another running process). Never touch
  `C:\Users\sforstner\csqcodes-codex\` (another agent works there). Don't kill the user's own python processes (e.g. plottr-inspectr).
- Short code, minimal comments. Use `dataprocessing/extract_fkts.py` (`extract_1d`, `extract_2d`) and
  `utils/CS_utils.py` (metadata/gate readers, peak shapes) where they fit.
- Put the temperature in every plot label or title.
- Give a time estimate before anything longer than ~2 min and post short progress notes. Fix exactly the thing
  asked; no full pipeline rerun for one figure.
- When the user states a result from their own earlier analysis, accept it and move on ("don't overthink it").
- Memos: LaTeX in a `memos/` subfolder, text at most half a page, the rest figures plus a table of fitted numbers.
  Zoom plots onto the part that carries information (drop long flat tails).

## 2. Running Python here
```bash
export PATH="/c/Users/sforstner/anaconda3/envs/qcodes:/c/Users/sforstner/anaconda3/envs/qcodes/Library/bin:/c/Users/sforstner/anaconda3/envs/qcodes/DLLs:$PATH"
python.exe -u script.py > script.log 2>&1
```
- No `conda activate` (hangs the harness); without the DLL dirs on PATH, `import sqlite3` fails.
- No `python - <<'EOF'` heredocs (they hang on stdin). Heredocs also turn `\\` into `\` (broke LaTeX tables):
  write scripts to files with the Write tool.
- Long jobs: background with `-u` and a log; cache per-run results to `.npz`, saving after every run, so reruns
  only refit/replot (seconds instead of 10+ minutes).
- Don't `import` analysis scripts that run at module level (re-executes them); shared helpers go in a module.
- Don't name temp files after stdlib modules (`grp.py` broke imports).
- `matplotlib.use("Agg")`; mathtext needs `\frac{1}{4}` (not `\frac14`); use raw strings for labels containing `\tau`.

## 3. QCoDeS database anatomy
- `runs` (run_id, exp_id, name, result_table_name, run_timestamp, completed_timestamp, parameters, snapshot, ...)
  and `experiments` (exp_id, name). The meaningful label is `experiments.name` (join on exp_id); run_id != exp_id;
  `result_counter` is not a point count. Each run's data sits in its own `results-<exp>-<n>` table.
- **One dependent parameter per row.** x, y, Phase, ... are in different rows sharing `time_param`;
  `select x, y` returns NaN pairs. Read each channel separately and assert the time bases agree:
  ```python
  a = {ch: np.array(c.execute(f"select time_param,{ch} from '{T}' where {ch} is not null order by id limit {n}").fetchall())
       for ch in ("x", "y")}
  assert np.array_equal(a["x"][:, 0], a["y"][:, 0])
  ```
- `runs.parameters` lists the parameter names: time traces contain `time_param,x,y,...`, spectra `freq_param,avg_psd`.
  Cheapest way to survey a DB; group experiment names with digits replaced by `#`.
- `extract_1d` takes >10 min on a multi-million-point trace: use direct SQL with `limit` for traces.
- Empty runs exist (name, no rows): wrap per-run loads in try/except.
- Configuration lives only in the snapshot JSON (runs-table metadata is mostly NULL). Flatten `{"value": ...}` nodes:
  ```python
  def walk(o, p=""):
      if isinstance(o, dict):
          if "value" in o and not isinstance(o["value"], (dict, list)): yield p, o["value"]
          for k, v in o.items():
              if k != "value": yield from walk(v, p + "/" + str(k))
      elif isinstance(o, list):
          for i, v in enumerate(o): yield from walk(v, p + "/%d" % i)
  ```
  Paths: QDAC gates `.../chNN/parameters/dc_constant_V`; Zurich oscillators `.../zurich_oscsN/parameters/freq`;
  demods `.../zurich_demodsN/parameters/{freq,rate,timeconstant,order,oscselect,enable}`. The snapshot is taken at
  run start: a demod the script enables later reads `enable = 0`.
- Before combining runs, group them by configuration (gates, oscillator frequencies, demod settings) from the snapshot.
- Some DBs are repaired copies (`*_repaired.db`, tool in `dataprocessing/db_repair/`). Never run
  `PRAGMA integrity_check` on the multi-GB DBs on D: (hours). Per-run table counts are fine.
- Spectrum `freq_param` conventions differ between DBs (*CD12*: v47/v49 mixed down, true f = freq_param - 2.5 MHz;
  v5 absolute). Check per DB.

## 4. Temperature (main caveat for a temperature analysis)
- **The snapshots contain no fridge temperature** (checked CD12 v23 and v49: station = QDAC, manual, zurich,
  keithley2400; only the Zurich FPGA temperature). Temperature comes from separate text files in the repo root.
- **New device CD11_D7_C1**: `CD11_D7_C1_mc_plate_daily_min_max_2024-03_to_2025-05.txt`, the mixing-chamber plate,
  one row per **date** from 2024-03-01 to 2025-05-31. Tab-separated, header `date  min_temperature_K  max_temperature_K`,
  values in **K** (e.g. 0.0187). Runs outside that range have no temperature.
- *CD12*: `minmaxtemp_triton2_CD12_B5_F4.txt` has the same format. `acf_core.temp_mK(ts)` reads such a file (module
  constant `TEMP_LOG`) and returns the daily midpoint in mK for the run's date (from `run_timestamp`, Unix s). Point
  `TEMP_LOG` at the CD11 file and it works unchanged.
- **Daily resolution only.** The file cannot resolve temperature steps within a day: all CD12 v23 runs named
  "170mKstep..." map to 174.8 mK. Some days span a wide range (CD11 2025-05-29: 35-106 mK), where the midpoint is
  meaningless.
  - Carry the daily min-max as the temperature uncertainty and flag days with a large spread.
  - For steps within one day, use the nominal temperature in the experiment name (`170mKstep_...`, `..._temp=<n>mk`),
    checked against the day's min-max.
  - Ask the user whether a time-resolved fridge log exists if those steps matter.
- *CD12*: temperature series exist in v45/v46 (with 1.35 MHz backgrounds), found in an earlier DB survey, not analysed.

## 5. Time-trace acquisition (Zurich DAQ module)
- `experiments/zurich_experiments/takedemodtimetrace.py` (`demod_ch=3`, 7 bursts) and `takedemodtimetrace_long.py`
  (`demod_ch=4`, 100 bursts); both set `daq_module.grid.mode(2)` (linear interpolation onto a fixed grid).
  Confirm the demod channel per run from the snapshot.
- Records are bursts (~1 s) separated by short gaps (7 samples): split where diff(t) > 1.5 dt and compute ACF/PSD
  per burst, then average. Never treat a record as contiguous.
- **Compare the demod `rate` (snapshot) with the data dt.** If 1/dt > rate, the grid interpolated between demod
  samples (*CD12* v3/v7: 1716.6 Sa/s on a 109.9 kSa/s grid, 64x). Signatures: spectral nulls at multiples of the rate;
  in the energy ACF a non-decaying ripple at the rate and <E^2>/<E>^2 = 2.10. The user accepts the v3/v7 quadrature
  Gamma regardless: report such artefacts as facts, don't argue.
- Full-rate data (*CD12* v23, demod 3 at 109.9 kSa/s): the first 1-3 lags are the demod filter / detection chain
  (|g1| = 0.29 at lag 1); start fits at lag >= 4.
- Demod filter 3 dB bandwidth = sqrt(2^(1/order) - 1) / (2 pi tc) (`acf_filter.bw_3db`). If it is far wider than the
  line, deconvolving it moves Gamma by < 0.1%.
- *CD12* mixing readout: x/y demodulated at osc1 - osc0 (1.25 MHz) while osc0 tracks the mode; the line sits offset
  from the demod frequency (-0.6 to -1 kHz in v23). Runs demodulated elsewhere show no line: classify by snapshot.
- Labels mislead: `backg...` runs may contain the signal; `fidelity`, `decaytime`, `_test` groups are charge readout
  (non-mechanical). Ring-up/ring-down: driven (upper) and undriven (lower, switched ~1/s) branches are analysed
  separately. Spurs (*CD12*: 12 kHz, 15 kHz) show up as persistent periodic structure.

## 6. Autocorrelation methods the user expects (z = x + iy)
- **Quadrature ACF** C_z(tau) = <dz*(t) dz(t+tau)>, per burst by FFT (zero-pad to 2^k, divide by N - lag), averaged
  over bursts and runs. Lorentzian HWHM Gamma <-> |C_z| ~ exp(-2 pi Gamma tau), Gamma = 1/(2 pi tau).
  - Exponential + offset over 0-12 ms (the user's window). Narrow windows with a free offset fail (0-0.8 ms gave 89 ms).
  - Better shape: zero-slope damped oscillator exp(-t/tau)[cos wt + sin wt/(w tau)] (`autocorr_Stefan_v2.py`).
    A free-phase cosine produces a hump at t = 0; double exponentials came out degenerate.
  - Compare with a Lorentzian + floor fit to the PSD of the same data.
- **Energy autocorrelation**, the user's definition, insisted on: raw <E(t)E(t+tau)> with E = x^2 + y^2 exactly as
  measured. Use both quadratures and subtract nothing. It tends to the constant <E>^2, not to zero: plot in units of
  <E>^2 and mark that level. Don't present the mean-subtracted autocovariance (rejected as "the quadrature ACF squared").
  - Gaussian (Isserlis/Siegert) reference with burst mean z0, C = <dz* dz>, D = <dz dz>:
    `<EE> = <E>^2 + |C|^2 + |D|^2 + 2|z0|^2 Re C + 2 Re(z0*^2 D)`. Data minus this = non-thermal dynamics.
    Thermal: <E^2>/<E>^2 = 2.
  - Gamma_E = 1/(4 pi tau_E) from an exponential energy decay (a damped thermal mode's energy decays twice as fast as its field).
  - Repeat for x^2 and y^2 separately: a mode-demod detuning gives antiphase oscillations that cancel in E;
    a variance or gain modulation shows in phase.
  - When the mode is a small share beta of the broadband power (*CD12* v23: 1-3%), its energy correlation (~beta^2)
    drowns. Band-limit z around the line (Gaussian filter in frequency, then square). Repeat with a second bandwidth:
    a real effect survives both.
  - Slow detection-chain power fluctuations give a broadband plateau (*CD12*: 4.2-4.5%, decaying over tens of ms,
    also with no line present) and push <E^2>/<E>^2 to ~2.09.
- *CD12* results for reference: v3/v7 Gamma ~ 427 Hz (user-accepted); v8 1808-1811 Gamma ~ 4 kHz, Gamma_E ~ 1 kHz;
  v23 gate series Gamma 600-950 Hz, band-limited energy tau_E ~ 2.2 ms (Gamma_E ~ 36 Hz) in the steps with the strongest
  line. Energy outliving the field = frequency noise or slow transduction fluctuations (not separated).
- Untested suggestion for a temperature series: mode power (PSD area) vs T, Gamma and Gamma_E vs T, <E^2>/<E>^2 vs T.

## 7. Fitting
- `curve_fit` on raw PSD values (~1e-13) can stall and return p0, notably with bounds: normalise by the floor first.
- Multistart with a few seeds, subsample to ~700 points, `maxfev=20000`; large seed grids are slow.
- Error bars: fit runs separately and use the run-to-run spread; plot +-3 sigma bands from the run scatter.
- Look at every fit before trusting it: fits locked onto the detection-chain spike or the filter's own decay several times.

## 8. LaTeX memos
- MiKTeX `pdflatex`; `caption.sty` is missing, so use `\small` in captions.
- PDFs open in the user's viewer are locked: build with `-jobname <name>_new` and say so.
- `\graphicspath{{../}}` when the memo sits in `memos/` with figures one level up.
- Tables float away from their figure: put the tabular inside the figure environment.
- Check the .log for overfull boxes; check layout with `pdftoppm -r 40 -png memo.pdf page`.

## 9. Code to reuse (*CD12* repo, `dataprocessing/Stefan/autocorrelations/`)
- `acf_core.py`: `load` (per-channel, burst split, row limit), `temp_mK`, `_acf`, `acf_stack`, `fit_exp`, `psd`.
- `acf_filter.py`: `demod_settings(db_dir, db, run, ch)` from the snapshot, `bw_3db`.
- `acf_v23.py`: the most complete template. Per configuration: PSD + Lorentzian, quadrature ACF, broadband and
  band-limited raw energy with the Gaussian prediction and x^2/y^2 split, per-run npz cache, two figures, JSON.
- `acf_quad.py` (exponential, 0-12 ms), `acf_dcos_fit.py` (damped oscillator), `acf_energy_raw.py` (raw energy for several groups).
- `acf_find_v8.py`: survey a DB for autocorr runs and get a quick Gamma per run.
- Memos: `memos/acf_memo_v2.tex` (latest). DB repair: `dataprocessing/db_repair/`.
