# Handoff: CD12_B5_F4 data — measurement types and database access

For an agent or chat doing general analysis on this device, mechanical or not. Written 2026-11-02.
Ground rules, Python setup, time-trace and fitting lessons are in `HANDOFF_analysis_lessons.md` (same folder). Read §1–3 there first.
This file covers what is measured, where it is, and how to load it.

## 1. Device and instruments
- **CD12_B5_F4**: suspended single-wall carbon nanotube, vibrating segment L ≈ 800 nm. A quantum dot in the tube is used as a charge sensor. The mechanical mode is at 136–155 MHz, depending on the gate configuration.
- **QDAC gates** (QCoDeS parameter `QDAC_chNN_dc_constant_V`):

  | Channel | Role |
  |---|---|
  | ch01–ch05 | gates g1–g5 |
  | ch06 | sensor gate "gcs"; its value is the *sit position* on the sensor's Coulomb peak, written `sitpos` / `V_ch06` |
  | ch07 | about 0 V in every run; role not checked |

- **Zurich UHFLI**: `zurich_oscsN` oscillators set the drive and mixing frequencies; `zurich_demodsN` produce x, y, R and phase.
  - Experiment names say where the drive goes, e.g. "mV on gate@inst" and "mV on source@inst".
  - "vsac@inst" is the AC excitation used for the conductance measurements.
- **Keithley 2400**: bias for the Coulomb diamonds.
- **Temperature**: the snapshots contain none. Use `csqcodes/minmaxtemp_triton2_CD12_B5_F4.txt`.
  - Tab-separated: `date min_temperature_K max_temperature_K`, one row per day, 2025-07 to 2026-01.
  - Daily resolution only: use the run date, and carry min/max as the uncertainty.
  - For temperature steps within one day, the nominal value is in the experiment name (`200mK_step`, `#mK_simple_mech`).
  - Put the temperature in every plot label.

## 2. Databases
Folder `D:\databases CD12_B5_F4\`. Each file covers one cooldown period; the version number grows with time. 49 CD12 files, 36 503 runs in total.

| File | Dates | Runs |
|---|---|---|
| `CD12_B5_F4.db` (base) | 2025-07-08–07-25 | 1013 |
| `v2` | 07-25–08-04 | 1504 |
| `v3` | 08-04–08-05 | 390 |
| `v4_compacted` | 08-05–08-06 | 125 |
| `v5` | 08-06–08-08 | 355 |
| `v6` | 08-08–08-10 | 325 |
| `v7` | 08-10–09-08 | 915 |
| `v8` | 09-08–09-16 | 2242 |
| `v9` | 09-16–09-22 | 3791 |
| `v10` | 09-19 | 43 |
| `v11` | 09-22–10-09 | 4245 |
| `v12_repaired` … `v17_161025` | 10-09–10-17 | 41–209 each |
| `v18_171025` | 10-17–10-31 | 873 |
| `v19_211025` | 10-21–10-27 | 1383 |
| `v20` … `v48` (`vNN_DD_MM_YY.db`) | 10-24–12-12 | 2–1778 each |
| `v49_15_12_25` | 2025-12-23–2026-01-04 | 772 |

- **Dates and run counts per file:** `metadata_timeline/gate_timeline.csv`, columns `db, run_id, exp, time, ch01..ch07` with `_src` and `_swept` for each channel.
- **`*_repaired.db`:** repaired copies (v12, v21, v23, v41, v43). Use these and not the originals. The repair tool is `dataprocessing/db_repair/`; in v43, run 1778 was lost.
- **Files to skip:** `CD13_E3_C2.db` is a different device. `corrupted/`, `v27` (0 MB) and `v29_12_11_25` (2 runs) are empty or near-empty.
- **WAL files:** `-wal`/`-shm` files sit next to many DBs; read-only access is fine.

## 3. Access
**Hard rules:**
- Read-only only: no DROP, ALTER, TRUNCATE, VACUUM, `remove_run` or `to_sql`.
- Set the DB path explicitly in each script.
- No pip/conda installs.
- Never touch `C:\Users\sforstner\csqcodes-codex\`.
- Python setup is in the lessons file §2: the env `qcodes`, with its DLL dirs on PATH.

**QCoDeS** (convenient; reads whole runs):
```python
import qcodes as qc
qc.initialise_or_create_database_at(r"D:\databases CD12_B5_F4\CD12_B5_F4v8.db")   # creates an empty DB if the path is wrong: check it exists
ds = qc.load_by_id(1160)
d = ds.get_parameter_data()            # {dependent: {dependent: array, setpoint: array, ...}}
ds.exp_name, ds.run_timestamp_raw, ds.metadata, ds.snapshot
```
`dataprocessing/extract_fkts.py` has `extract_1d(run_id, data_1d_name, setpoint_name)` and `extract_2d(run_id, data_2d_name, setpoints1_name, setpoints2_name)`. Two caveats:
- They import a global DB path from `csqcodes/database.py` (currently v19), so set the DB first.
- They are slow on multi-million-row traces.

**Direct SQL** (fast, read-only; best for surveys and long traces):
```python
import sqlite3
c = sqlite3.connect(r"file:D:\databases CD12_B5_F4\CD12_B5_F4v39_29_11_25.db?mode=ro", uri=True)
c.execute("select r.run_id, e.name, r.run_timestamp, r.result_table_name, r.parameters "
          "from runs r join experiments e on r.exp_id = e.exp_id")          # e.name = meaningful label; runs.name is always "results"
c.execute("select layout_id, parameter, label, unit from layouts where run_id=?", (run,))   # stored parameters + units
c.execute("select dependent, independent from dependencies")                                 # which setpoints each depends on
c.execute(f'select time_param, x from "{table}" where x is not null order by id limit 200000')
```
- **One dependent per row:** query each channel separately (lessons §3).
- **Runs with zero rows exist:** wrap loads in try/except.

**Gate voltages per run:**
- Fastest: `gate_timeline.csv`.
- Otherwise:
  - The runs-table columns `qdac_ch0N_dc_constant_V`; about 47 % of runs have none.
  - The snapshot path `station.instruments.QDAC.submodules.chNN.parameters.dc_constant_V.value`.
  - The values written into the experiment name (`g1=0.9,g2=0.3,...,gcs=...`).
- A full rescan of all DBs reads about 20 GB and takes 9–20 minutes, so always reuse the CSV.

## 4. Measurement types
Found by grouping `experiments.name` (digits replaced by `#`) across all CD12 DBs. Parameters were checked on sample runs in v11–v49. Counts are approximate.

| Type (name pattern) | Runs / DBs | Stored (dependent ← setpoints) | Notes |
|---|---|---|---|
| **Conductance vs sensor gate** `Conductance_sens…`, `…sens_sitpos…`, `…adjust_bias…` | ~3600 / 47 | `G, V_r, Phase, R, I, V_r_sens, Phase_sens, I_sens` ← `QDAC_ch06_dc_constant_V` | Sensor Coulomb peak; sets the sit position and dG/dV. Fits: `utils/CS_utils.py` (`thermal_CB_peak`, `breit_wigner_fkt`, `get_slope_at_given_sitpos_*`). |
| **Conductance, rf** `Conductance_rf…` | ~510 / 32 | `G, V_r, Phase, R, I` ← `QDAC_ch06` | Same without the sensor channels. |
| **Gate linesweeps (2D)** `adjustment_linesweep…`, `g#_widerange_linesweep…` | ~565 / 32 | `G, V_r, Phase, I_sens` (+ `aux_gate1_V, aux_gate2_V`) ← `QDAC_chXX, QDAC_ch06` | Sensor response vs a device gate and the sensor gate; up to 1.5 M rows. Scripts: `process_linesweeps.py`, `extractfromdatabase2d_stitch*.py`. |
| **Charge stability maps** `charge_stability…` (+ `_aux` partner run) | ~650 / 28 | `G, fit, Vg1, Vg2` ← `GVg_num_param, CS_V_param` | Sensor re-tuned along each line; `fit` = the sensor-peak fit. Script: `extractfromdatabase2d_stitchC/D_stability_diagrams.py`. |
| **Coulomb diamonds** `Diamond_g#_…_vsdac…` | 89 / 4 (base, v7, v48, v49) | `GIV, GIVzero, GIV5, G, I, R` ← `keithley2400_volt, QDAC_ch02` | Bias vs gate; v49 ones are during warming. |
| **Detuning / charge-readout tests** names with `epsilon_#`, `fidelity…` with `delta` | ~120 / 18 | `G, V_r, Phase, outer_gate1, outer_gate2` ← `delta, QDAC_ch06` | Detuning axis between two gates (`CS_utils.make_detuning_axis*`). |
| **Demodulated time traces** `…demodtimetrace` (`fidelity…`, `LOOPSTART…`, `_decaytimes…`, `_bandwithtest…`, `…Khzfilter…drive`) | ~8200 / 26 (v19–v49) | `x, y, v_r, Phase, v_r_avg, code_time, time_since_burst_start` (+ `x_proxy, y_proxy`) ← `time_param` | Millions of rows, recorded in bursts. `fidelity`, `decaytime` and `LOOPSTART` are charge readout (non-mechanical); others are ring-down / thermal records. Lessons §5–6; code in `autocorrelations/` (`acf_core.load`). Where the sensor sat (slope / top / off the peak): §6. |
| **Spectra, 2D layout** `thermal_gcs=…`, some `Spectrum_…` (e.g. v11 run 2377) | many | `avg_psd [W/Hz]` ← `time_param, freq_param` | Time-resolved spectrum. Both layouts coexist (v2, v8 and v46 have the 1D one): check `runs.parameters`. |
| **Spectra, 1D layout** `thermalV_gcs_=…`, `Spectrum…`, `g#_thermalV…`, `sl_amp_sweep…`, `…temp_meas…` | ~14 000 / 38 in total with the old layout | `avg_avg_psd_nodrive, avg_avg_psd_nodrive_substracted, avg_avg_psd_background [W/Hz]`, `V_fft_avg_avg [V]` ← `freq_param` | Thermal (undriven) or weakly driven mode spectra. Usually in **pairs** of consecutive runs: `X_at_…` and `X_1D…_at_…`. Name holds gcs, gate and output frequency. `kerr_fit.load_psd(run_id)` reads `avg_avg_psd_nodrive` (freq in MHz); `kerr_fit.load_dataset` subtracts a background run. |
| **Noise / background spectra** `background…`, `sens#e#_background…`, `sens_background…` | ~1270 / 40 | as the spectra | Off-mode backgrounds, plus broadband noise surveys (v18, v43, v47, v49). |
| **Driven response sweeps** `…simple_mech__…` (`find_mech_*`, `driven_vs_sitpos_*`, `*_power_sweep`, `avg_mode_at_low_drive*`, `#mK_simple_mech`, `for_avg_singledot_config_step_*`) | ~6400 / 43 | `I_rf, V_r, Phase, I_rf_avg` ← `zurich_oscs0_freq` | Drive-frequency sweeps (foldover). The name holds drive amplitude, gate values and gcs. Helpers: `squeezing/foldover_fit.load_drive(rid)` (complex response, drive amplitude); `squeezing/driven_map.ladder(ver, r0, r1)` (sit-position series, cached). |
| **Autocorrelation runs** `backgautocorr…`, `…autocorr_background…` | ~170 / 9 | time traces or spectra (as above) | Lessons §6. |

**Spectrum frequency axis:** `freq_param` is in Hz but its convention differs between DBs.
- Mode spectra (around 120–160 MHz): absolute frequency.
- Broadband noise surveys in v43, v47 and v49: mixed down, so the true frequency is `freq_param − 2.5 MHz`.
- Check per DB, e.g. against the known mode frequency.

## 5. Known structure and code to start from
- **Gate configurations and groups:** `squeezing/kerr_fit.py` → `DATASETS` (drive ladders, thermal and background runs per dataset). `squeezing/foldover_fit.py` → `DATASETS` (foldover ladders).
- **Run indexes and surveys:** `metadata_timeline/gate_timeline.py` (run index + gate timeline; `--rescan` only if new runs appear). `autocorrelations/acf_find_v8.py` (survey a DB for trace runs). `metadata_timeline/trace_sitpos.py` (sensor working point of every trace run, §6).
- **Snapshot contents** (Zurich demod settings, oscillators): lessons §3 and `autocorrelations/acf_filter.demod_settings`.
- **Memos and results so far:** `squeezing/memos/` (Kerr memo `kerr_memo_short_v30`), `autocorrelations/memos/`.

## 6. Where the sensor sat during the demod time traces
Tool: `metadata_timeline/trace_sitpos.py`. It takes about 40 s from the caches; `--rescan` re-reads `runs.parameters` of all 50 DB files, about 4 min. Outputs, in the same folder:
- `trace_sitpos.csv`: one row per trace run. There are 8525; 2 runs without a timestamp are missing.
- `trace_sitpos_series.csv`: one row per series (consecutive runs with the same DB, name pattern and g1–g5). It adds the daily temperature range and, from the snapshot of the first run, demods 3 and 4 and osc0/osc1. osc1 is the mode window. The demod `enable` flags can be stale.

**Method.** Each trace's ch06 is placed on a single-gate sensor sweep, G vs ch06 (`Conductance_sens…` / `Conductance_rf…`), with g1–g5 within 1 mV.
- **Reference sweep:** the one nearest in time that covers ch06. For the mechanical traces it is a median of 57 min away, at most 6 h.
- **Drift correction:** when there are sweeps both before and after, at most 6 h apart, the peak position is interpolated in time. The peak drifts by up to 0.3–0.4 mV during a 2 h ladder.
- **Classes** from G/Gmax at ch06: top ≥ 0.85, slope 0.2–0.85, tail 0.05–0.2, off < 0.05.
  - `d_hw` is the distance from the peak in HWHM. HWHM is 0.2–0.5 mV for the peaks at 0.8–0.97 V and about 1 mV at 1.77 V.
  - `no peak`: the sweep shows nothing above its point-to-point noise. `outside`: ch06 lies outside the sweep range.
- **Normal working point:** `cs_experiment.sit_at_max_Isens` runs a `sens_sitpos` sweep and parks ch06 at max `I_sens`. This gives G/Gmax ≈ 0.45–0.7, about 0.8 HWHM from the peak.

**Mechanical-type traces** (`autocorr`, `backgautocorr`, `_demodtimetrace`, `ringupringdown`, `temp=`, `…Khzfilter…drive`): 3389 runs in 28 DBs. Slope 2289, top 451, tail 373, off 245, outside 24, no peak 7.

On the slope (examples):

| DB | Runs | Traces, T | G/Gmax | d (HWHM) | Reference sweep (Δt) |
|---|---|---|---|---|---|
| v3 | 380–391 | `autocorr_thermal_138MHz` + backgrounds, 33–34 mK | 0.59 | +0.8 | 379 (7–218 min) |
| v8 | 1808–1811 | `backgautocorr…nofilter`, line at +4.9 kHz, 135–138 mK | 0.60 | −0.8 | 1706 (56 min) |
| v23 | 55–155 | gate series, 7 steps, 174–176 mK | 0.55–0.62 | −0.8 | 44 … 140 (about 1 h) |
| v19–v25, v28, v30, v33, v34 | `_demodtimetrace` gate series, 168–205 mK | mostly slope (0.3–0.8); a few blocks top or tail | −1.2 … −0.5; v33/v34 right flank, +0.7 | 1–100 min |

Away from the peak (G/Gmax ≈ 0), coldest first. T is the daily min–max. No trace with G/Gmax ≈ 0 exists below 140 mK: v3, v6 and v8 have only slope traces.

| T (mK) | DB | Runs | Traces | ch06 vs peak | G/Gmax | Check |
|---|---|---|---|---|---|---|
| 139–141 | v9 | 772–781 | ring-up/down, 10 mV drive on g4 (driven, not thermal) | 0.894 V, 3.0 mV (10 HWHM) below | 0.000 | 771, 782 (1–4 min) |
| 183–191 | v26 | 43–62 | `_demodtimetrace`, osc1 = 120 MHz (off-mode) | 1.7647 V, 9 mV (7 HWHM) below | 0.003 | 63 (13 min) |
| 192–207 | v47 | 895–901 | `_demodtimetrace`, g1–g5 all at 1.5 V | no Coulomb peak in the sweep (0.8–0.9 V) | noise floor | 892 (10–14 min) |
| 200–207 | v40 | 86–103, pairs every 4th run (10) | `_demodtimetrace`, ladder end-steps, osc1 = 155.32 MHz, g2 = −2.922 | 0.9376–0.9377 V, 0.7–0.5 mV (3.1–2.3 HWHM) below | 0.002–0.005 | 81, 232; peak drift 16–46 µV |
| 202–501 | v45 | 270–410, every 7th run (21) | `_demodtimetrace`, osc1 = 137.472 MHz, g2 = 2.406. Before each trace are three `thermalV_gcs_=1577.68…1578.66 mV` spectrum pairs (runs 264–416; their metadata ch06 agrees). At run 420 ch06 is back at 1.7775 V. 2025-12-06 (the 501 mK maximum is the daily max) | 1.5777–1.5786 V: 199 mV below the working peak (1.777 V), in the valley between the peaks at 1.469 and 1.618 V | ≈ 0 (noise floor) | sweeps v45 261/417 cover only the 1.777 V peak; wide sweeps v26 36 and v42 401 (0.75–2 V) cover 1.578 V |

Tail, not zero:
- **v7 45–94** (35–37 mK, `backgautocorr…nofilter`, part of the Γ ≈ 427 Hz set): +1.55 mV (+3.8 HWHM), G/Gmax 0.03–0.05, `I_sens` 4 % of max. ch06 was left at the last step of the `driven_vs_sitpos` ladder (runs 14–44); refs 13 (3 h before) and 119 (4.5–6 h after).
- **v30 743–752** (180–191 mK): +4.8 HWHM, G/Gmax 0.01.
- **v31 251–270** (186–193 mK): +3.3 HWHM, G/Gmax 0.05.

- **Same gates, on and off the peak:** in v45, runs 39–164 are a ch06 ladder over the 1.777 V peak (G/Gmax 0.25–1, ±1.6 HWHM) and 428–805 are on the slope. Compare them with the valley runs 270–410: same osc1, with spectra at each step.
- **Sitpos ladders across the peak:** each step is a `thermalV_gcs_=…` spectrum pair plus 2–3 `_demodtimetrace` runs, in steps of about 40 µV (v45 39–164: about 100 µV).
  - v38 13–507 (g2 = 0.58, 0.276, −0.223); v39 18–749 (−0.644, −1.615, −2.055, −2.49, −0.427); v40 10–324 (−0.86, −2.922, −0.223); v41 128–412 (−2.74, −1.3); v42 29–332 (−4.09, −1.688); v45 39–164 (2.406).
  - G/Gmax goes from about 0.01 to 1; the ends reach ±2.3–4.6 HWHM. Example: v42 129–174 goes from +2.4 to +4.6 HWHM, G/Gmax 0.05 → 0.01.
- **Top of the peak (dG/dV ≈ 0):**
  - v37 464–594 (`temp=194mk_`, `142MHz120Khzfilter40mVSl7mVdrive`): G/Gmax 0.99, on a peak with two maxima.
  - v21 391–395 and 533–537, v24 859–878, v25 126–145, v26 104–133.
- **Readout-type traces** (`fidelity…`, `…decaytime…`, `LOOPSTART…`, `_bandwithtest…`; 5136 runs, v28–v47): the nearest same-gate sweep is usually hours to days away (median 17 h), and 331 runs have none. Their classes in the CSV are not reliable.
- **Names can carry a stale gcs.** v40 246–322 are named `thermalV_gcs_=882.093 mV`, but ch06 was 0.8764–0.8771 V; metadata and snapshot agree. Use the stored value, not the name.
