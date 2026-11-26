# Handoff: direct driven-response (foldover) cross-check of Kerr/Duffing K

## Context
Main analysis (`kerr_memo.pdf`, `dataprocessing/Stefan/squeezing/kerr_fit.py`) extracts the Duffing/Kerr
coefficient K from driven-satellite PSD spectra (background-subtracted power spectral density, sidebands
around a drive tone) across 9 datasets in databases v2/v4/v5/v8/v11 (`D:\databases CD12_B5_F4\`).

As a side cross-check, I found a **different measurement type** in database v7 that measures the
Duffing nonlinearity directly instead: a frequency-swept homodyne response at fixed drive amplitude,
showing the classic hardening-Duffing "foldover" (bent resonance, amplitude jump). This is a genuinely
independent method from the main PSD/satellite approach. Full writeup with plots:
`dataprocessing/Stefan/squeezing/step4_crosscheck_memo.pdf` (and `_v2.pdf` — same content, later version
adds a quantitative comparison section).

## What this dataset type looks like
- QCoDeS experiment name pattern: `..._simple_mech__XX.XmV on gate@inst,_YY.YmV on source@inst,
  g1=...,g2=...,g3=...,g4=...,g5=...,gcs=...` (found via SQL on `runs`/`experiments` tables,
  `e.name LIKE '%simple_mech%'`). Also seen: `driven_vs_sitpos_...FIXEDFREQ..._simple_mech...` (a
  different sub-experiment: fixed frequency, sweeps gate/sit-position instead — not directly useful
  for backbone extraction).
- Data parameters (via `qc.load_by_id(id).get_parameter_data()`): `I_rf`, `I_rf_avg`, `Phase`, `V_r`,
  all vs. `zurich_oscs0_freq`. This is a **direct amplitude/phase response**, not a PSD — no averaging
  over repeated bursts, no `avg_avg_psd_nodrive` parameter like the main 9 datasets use.
- "gate@inst" amplitude = the mechanical drive amplitude (mV in this naming, vs. µV/"...u" suffix in
  the main PSD-sweep datasets — units not independently verified as equivalent, flag this).
- "source@inst" amplitude = the fixed RF/charge-sensing probe amplitude (unrelated to the mechanical
  drive).

## The concrete example found (v7, runs 591–600)
Gate group ~`g1=-1.7,g2=-3.0,g3=g4=g5=0.6,gcs=0.964` (near main analysis's "group A"). Runs 591–595 are
a broad frequency survey (mode relocation after a gate change); runs 596–600 are the useful ones, a
narrow scan (136.4–137.0 MHz) at drive amplitudes 1, 5, 10, 20 mV (`I_rf_avg` vs `zurich_oscs0_freq`).
At 10–20 mV the lineshape visibly folds over (steep cliff on the high-frequency side, gradual rise on
the low side) — clear hardening Duffing signature. Observed shift ≈32 kHz between 1 mV and 20 mV.

**No absolute K was obtained from this data** — that's the actual task to hand off.

## Why calibration is the blocker (and what to do about it)
Turning a frequency shift into an absolute K needs a phonon-number calibration, i.e. relating the
detector's response units to physical oscillator energy. The main PSD analysis gets this for free from
each drive dataset's own **undriven thermal reference spectrum** (background-subtracted PSD with no
drive), via equipartition: `n_d = (P_tone/Area_th)·(n̄+½)`, `n̄ = 1/(exp(hf0/kBT)−1)` (full derivation in
`kerr_memo.pdf` §2, worked numeric example in §2's "Worked example" subsection). The `I_rf_avg`
current-response chain has no equivalent built-in reference.

**Your task, as I understand it**: for each `simple_mech`-type driven dataset, find an **undriven
spectrum** (ideally `avg_avg_psd_nodrive`-style PSD, "thermal"/"nodrive" in the experiment name) at the
*same or a closely matching gate configuration*, in the *same database* and reasonably close in time,
then use it to calibrate amplitude → phonon number for the `simple_mech` response, the same way the
main analysis's Stage 0 does. `kerr_fit.py`'s `fit_thermal_kerr()` (Kerr-broadened Lorentzian fit) and
`load_psd()` are directly reusable for that half of the job if you find a matching PSD-style thermal run.

Caution from my own attempt at something adjacent (pairing a v7 PSD drive-sweep with a background run
that turned out not to match well): a background/thermal reference must be genuinely close in time and
gate config to what it's calibrating, or contamination shows up as an unphysical negative dip in the
fitted lineshape — sanity-check any thermal fit visually before trusting it.

## Useful formulas (all derived/cited in `kerr_memo.pdf`, following Huber et al. PRX 10, 021066 (2020)
and Ochs et al. PRB 104, 155434 (2021))
- `K ≡ 3ħγ/(4mω0²)` (per-phonon frequency pull), `n_d ≡ mω0A²/2ħ` (drive phonon number).
- Backbone/foldover frequency pull `u ≡ 3γA²/8ωF = K·n_d`; for the satellite method,
  `ωsat² = (u−δω)(3u−δω)`, `δω ≡ ωF−ω0` — for a direct backbone measurement (what you'd get from
  `simple_mech`), the observed frequency shift **is** (approximately, at leading order) this same `u`,
  not `ωsat` — don't conflate the two if cross-referencing the main analysis's numbers.
- Classical equipartition (undriven): `⟨x²⟩ = kBT/ω0²`; quantum-corrected: `(n̄+½)ħω0`.

## Where to look for more matching dataset pairs
Databases: `D:\databases CD12_B5_F4\CD12_B5_F4{v2,v4,v5,v6,v7,v8,v9,v11}.db` (read-only; never
DROP/ALTER/TRUNCATE/VACUUM/remove_run/pandas-to_sql against them). Query pattern (read-only sqlite3,
`file:...?mode=ro`):
```sql
SELECT r.run_id, e.name FROM runs r JOIN experiments e ON r.exp_id=e.exp_id
WHERE e.name LIKE '%simple_mech%' ORDER BY r.run_id;
```
then similarly search nearby run-id ranges for `%thermal%`, `%nodrive%`, `%background%`,
`%Spectrum%` to find calibration candidates, and compare their `g1..g5,gcs` gate values (also embedded
in the experiment name string) to the `simple_mech` runs you're calibrating. I only checked v7 in
depth; other databases have not been searched for `simple_mech`-type runs yet.
