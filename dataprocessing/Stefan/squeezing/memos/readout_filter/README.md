# Readout-filter reanalysis of #1 (December 2026)

All memos of this work, in order. The paths quoted inside memos 3-5 still name the old folders
(`memos/finite_exc/`, `memos/sideband_A/`); all five are here now.

1. `readout_filter.pdf` (20 Dec): the readout gain h, tank x lock-in, fitted to background run 1187.
2. `readout_filter_v2.pdf` (20 Dec): h with the measured tank sweep (v43 run 1537).
3. `readout_filter_fits.pdf` (21 Dec): Block 1, every line-shape fit with h: stochastic v5, delta per slice, K2,
   noise level, Jacobi orbit fits V and B (plain and side peaks x10); slice figures for v5 only.
   `readout_filter_fits_v2.pdf` (21 Dec): the same plus a section and the slice figures for the Jacobi orbit fits.
4. `readout_filter_sidebands.pdf` (21 Dec): Block 2, sideband R, theta, K with h; thermal calibration within
   +-40 kHz, eta <= 15 (ends on the bound).
5. `readout_filter_calibration.pdf` (21 Dec): thermal calibration within +-15 kHz, eta free; window and floor
   systematics of the calibration-based K.

Restore point (analysis before the filter): `section summary memos/finite_exc_before_filter.pdf`, git tag
`before-filter-shape`.

## Switch
Environment variable `FE_FILTER`: unset = original analysis (the baseline, unchanged); `emp` = h divided out, thermal fit
of #1 within +-40 kHz (memos 3, 4); `empw15` = same with the thermal fit within +-15 kHz and eta free (memo 5). Any tag
ending in `w<kHz>` sets that window (`kerr_fit.THWIN`, at most 40).

## Running any fit with the new calibration
    python squeezing/with_filter.py emp    finite_exc/<fit script>.py <args>
    python squeezing/with_filter.py empw15 sideband_dk/<script>.py <args>
`with_filter.py` sets `FE_FILTER` for that run only (a variable left set in the shell would silently filter later
baseline runs) and creates the h file for a new window tag. The same command without `with_filter.py` gives the
baseline. Every script that reads #1 through the shared loaders (`fe_data`, `kerr_fit.cached`, `burst_view.load`,
`sb_dk_fit`) and writes to their output folders (`fe_data.OUT`/`JOUT`, `sb_dk_fit.HERE`, `burst_view.HERE`, kerr_fit's
`FIGS`) follows the switch, and its results land in `out_filter/<tag>/`. New scripts should do the same rather than
hard-code `out_v1` or a tag. Only the comparison scripts listed below are tied to `emp`/`empw15` by design.
Baseline and filtered outputs of the same script can be compared leaf by leaf with `sideband_dk/out_diff.py`.

## Code
- `finite_exc/`: `readout_filter.py`, `tank_sweep.py` (h), `fe_data.py` (h in the fits), `filter_table.py`,
  `filter_regions.py` (memo 3 tables), `jacobi_dfree.py` (orbit fits and their figures), `jacobi_regions.py` (memo 3 v2
  orbit-fit table)
- `with_filter.py`: run any script with the correction for that run only
- `kerr_fit.py`: h in the spectra of #1 (`cached`), the calibration (`THWIN`)
- `sideband_dk/`: `burst_view.py` (h in the bursts), `sb_dk_fit.py` (output folders), `filter_compare.py` (memo 4),
  `th_window_scan.py`, `th_floor_check.py`, `calib_compare.py`, `out_diff.py` (memo 5)

## Outputs (an `out_filter` subfolder next to the code; the earlier outputs are untouched)
- `finite_exc/out_filter/`: h and tank sweep; `emp/v1`, `emp/jacobi`: Block 1 fits
- `sideband_dk/out_filter/emp`: Block 2 at +-40 kHz; `empw15`: Block 2 at +-15 kHz and the memo 5 comparison;
  `empw10`, `empw20`: calibration and sideband fits only
- `kerr_v37/out_filter/emp`, `empw10`, `empw15`, `empw20`: the calibration of #1

Memos 1-2 were committed (1b6866c, old folder); memos 3-5, this folder and the code changes since are not.
