# Agent handoff: Kerr / squeezing analysis of CD12_B5_F4 (status 2026-11-13)

For a coding agent continuing the data analysis in `C:\Users\sforstner\csqcodes\`.

- **Physics, numbers and manuscript status:** see `C:\Users\sforstner\csqcodes\dataprocessing\Stefan\squeezing\memos\handoff_manuscript_2026-11-13.md`. This file covers how to work in the code.
- **Main reference document:** `C:\Users\sforstner\csqcodes\dataprocessing\Stefan\squeezing\memos\kerr_memo_short_v32.pdf`.
- `SQ` below stands for `C:\Users\sforstner\csqcodes\dataprocessing\Stefan\squeezing\`.

---

## 1. Hard constraints (from `C:\Users\sforstner\csqcodes\CLAUDE.md`, verbatim)
- Never read or write `C:\Users\sforstner\csqcodes-codex\` — another agent works there.
- Databases in `D:\databases CD12_B5_F4`: no DROP/ALTER/TRUNCATE, no VACUUM, no remove_run, no pandas to_sql against them.
- Set the db path explicitly per script (`initialise_or_create_database_at`); don't rely on the global qc.config default.
- Do not pip/conda install — shared env with a second running process.
- For database export use `dataprocessing/extract_fkts.py`; helpers are in `utils/CS_utils.py`.
- Put the temperature (from `minmaxtemp_triton2_CD12_B5_F4.txt`) in plot labels.

## 2. How the user wants you to work
- **Code:** as short as possible, minimal comments, matching the surrounding style.
- **Answers:** short; conceptual questions get 1–2 sentences. Give a time estimate for anything longer than a couple of minutes.
- **Scope:** fix the one thing that was asked. Avoid long pipeline chains and unrequested refactors.
- **Paths:** always give output files as **full Windows paths starting with `C:\`**, so the user can paste them into Explorer.
- **Where outputs go:**
  - `SQ\figs\` is an archive. Do not write new outputs there.
  - The `SQ` root is crowded. Put new outputs in a subfolder, e.g. `heatmaps\`, `thermal_spectra\`, `kerr_50mK\`, `slides\`.
  - Temporary scripts go in your scratchpad.
- **Presentation plots:** minimal. Square axes, one curve, no stamps or legends unless asked, and a visible colour (blue or black, not grey). Rasterise dense data in PDFs.
- **Memo versions:** create a new version (`kerr_memo_short_vNN`) only when asked. Never modify older versions.
- **Git:** commit only when asked; the branch is `analysis_2026`. Most scripts in `SQ` are untracked. Uncommitted at the moment: the `t50` change in `kerr_fit.py`, memo v32 and the new output folders.
- **Settled points, don't reopen:**
  - Γ ≈ 427 Hz from the v3/v7 quadrature autocorrelation is accepted; the user is firm on this.
  - The energy ACF is the raw ⟨E E⟩ with E = x² + y² and no mean subtraction.
- **Autonomy:** the user lets you work unattended. Stay inside the repo, your scratchpad and read-only DB access.

## 3. Environment
- **Python:** the `qcodes` conda env. Do **not** use `conda activate`, which hangs in this harness. Prepend the DLL directories, then call python directly.
  - bash:
    ```
    export PATH=/c/Users/sforstner/anaconda3/envs/qcodes:/c/Users/sforstner/anaconda3/envs/qcodes/Library/bin:/c/Users/sforstner/anaconda3/envs/qcodes/DLLs:$PATH
    /c/Users/sforstner/anaconda3/envs/qcodes/python.exe script.py
    ```
  - PowerShell: `$env:Path = "C:\Users\sforstner\anaconda3\envs\qcodes;C:\Users\sforstner\anaconda3\envs\qcodes\Library\bin;C:\Users\sforstner\anaconda3\envs\qcodes\DLLs;" + $env:Path`
  - Without these PATH entries, importing sqlite3 fails.
  - Do not run `python - <<EOF` heredocs: they hang. Write the script to a file and run it.
- **LaTeX:** `/c/Users/sforstner/AppData/Local/Programs/MiKTeX/miktex/bin/x64/` contains pdflatex, pdftoppm, pdftotext and pdfinfo.
  - Run pdflatex twice for cross-references, then check `grep -c undefined file.log`.
  - The MiKTeX "unsupported Windows" warnings are harmless.
- **Write `.tex` files with the Write/Edit tools.** Bash heredocs and `sed` mangle `\\` and backslash commands.
- **Locked files:** the user keeps PDFs open in a viewer, so files are often locked ("can't write on file", PermissionError). Don't fight the lock: write under a new name (`pdflatex -jobname=name_v2 ...`) and tell the user.
- **Checking figures:** render pages with `pdftoppm -r 50 -png` and read the PNG.

## 4. Data
- **Databases:** `D:\databases CD12_B5_F4\CD12_B5_F4{v2,v4_compacted,v5,v8,v11}.db` for the nine Kerr datasets; v39 holds the 200 mK softening series.
  - In these databases `freq_param` is the absolute frequency.
  - In v43 and later, the broadband surveys are mixed down: true frequency = param − 2.5 MHz.
  - `run_id` ≠ `exp_id`.
- **Temperature:** `kerr_fit.temp_range_K(unix_ts)` reads the min/max log for the date of the thermal run.
  - Group A is at a cryostat temperature of 34 mK, but its **mode temperature is taken as 50 mK** (see §6).
- **Datasets:** defined once, in `kerr_fit.DATASETS`. Each entry is `(label, db, bg run, drive run ids, thermal run, group, opts)`.

| label | group | db | drive runs | thermal | bg | notes |
|---|---|---|---|---|---|---|
| 1 v2 951 | A | v2 | 951–1025 (step 2) | 1185 | 1187 | thermal averaged about 32 h |
| 3 v4 29 | A | v4_compacted | 29–115 | 117 | 119 | shares thermal 117 with #4; fixed spurious lines excluded |
| 4 v4 152 | A | v4_compacted | 152–224 | 117 | 119 | thermal taken before the ladder, mode moved +4.8 kHz |
| 5 v5 4 | A | v5 | 4–64 | 154 | 156 | Γ fixed at 450 Hz |
| 6 v5 66 | A | v5 | 66–152 | 154 | 156 | Γ fixed at 450 Hz; f0/Γ/K_th from the drift-aligned low-drive average (`therm_avg.py` → `therm_avg.npz`, `thermal_override`) |
| 7 v8 1074 | B | v8 | 1074–1154 | 1156 | 1158 | also uses the low-drive thermal average (`USE_TAVG`) |
| 8 v8 1381 | C | v8 | 1381–1461 | 1463 | 1465 | legacy tracker, possible bistability |
| 9 v8 1708 | C | v8 | 1708–1788 | 1790 | 1792 | legacy tracker, Γ fixed at 2.699 kHz |
| 10 v11 2948 | D | v11 | 2948–3028 | 3030 | 3032 | legacy tracker; thermal run is only 69 s |

## 5. Code map (all in `SQ`)
- **`kerr_fit.py`** is the core pipeline. `python kerr_fit.py [labels…] [nogamma] [floor0] [t50]`.
  - Steps:
    1. `cached()` loads the PSDs into `.cache\*.npz`, so DB reads happen only once.
    2. `fit_thermal_kerr_cached` fits the thermal lineshape and gives K_th.
    3. `find_tone` finds the drive tone.
    4. `ridge_track` / `ridge_track_legacy` fit the satellites in every drive row.
    5. Route A inversion: `K = u/n_d`, with `n_d = area_tone/Area_th·(n̄+½)`.
    6. Plots: `plot_ridge`, `plot_row_fits`, and the 2×3 `kerr_<label>.png` panel.
  - Outputs, by default:
    - figures go to `figs\`, the archive;
    - per-row CSVs go to `rowdata\rows_<label>.csv`;
    - `kerr_summary.csv` is written **only when all datasets run** (no label arguments). Other scripts read it, e.g. `thermal_spectra_pdf.py` takes Γ from it.
  - `t50` (added 2026-11-13) sets `T_MIN = 0.05`, so T_mode = max(T_cryo, 50 mK). Its outputs go to `kerr_50mK\` and `kerr_50mK\rowdata\`. It also rescales the K1/K2 stamps, which come from `higher_params.json` computed at the cryostat T, by rT and rT².
  - Runtime: about 1.5 min per dataset from cache (`t50 1 3 4 5 6` took 7.5 min). Run it in the background or with a long timeout.
- **Higher-order thermal fits:** `higher_order.py` → `higher_order.csv` and the `higher_*.png` figures; `higher_params.py` → `higher_params.json`, which `kerr_fit` reads. Both compute K at the **cryostat** temperature.
- **`nonlin_origin.py`:** the numbers for the origins section (K_geom, tension, the deflection model). `k_vs_f0.py` imports it and makes Fig. 3 (`k_vs_f0.png`, `k_vs_f0_sat.png`).
  - **Group-A points in `k_vs_f0.py` are hardcoded in the `P` list.** They were updated to 50 mK: 1897, 164, 321, 401, 1063 Hz.
- **`thermal_spectra_pdf.py`** → `thermal_spectra\thermal_spectra.pdf`: one page per thermal run, running mean matched to equal noise, capped at Γ. **Its titles use the cryostat temperature** (`kf.temp_range_K`); group A still shows 34 mK.
- **`heatmap_raw.py <N>`** → `heatmaps\heatmap_<label>.png`: the raw driven heatmap with the same colour scale as `kf.plot_ridge` (plasma, vmin 0, vmax at the 99.5th percentile). Its title uses the cryostat temperature.
- **`therm_avg.py`:** builds the drift-aligned low-drive thermal averages (`therm_avg.npz` / `.json`). `kerr_fit.USE_TAVG` decides which datasets use them.
- **Other threads:** many more scripts exist (`soft_v39.py`, `foldover_*.py`, `sat_*.py`, `overview_soft.py`, `f0_vs_gate.py`, …), each tied to a section of the memo. `grep` the memo `.tex` for a figure name to find which script made it. The `q*.py`, `dbg*.py` and `tmp_*.py` files are throwaway.
- **Memo:**
  - The current version is `memos\kerr_memo_short_v32.tex`. Its figures are **copies** in `memos\figs_short_v23\`; a script output does not reach the memo until you copy it there.
  - Use new filenames (e.g. `_v32`, `_50mK`) so that older memo versions still compile with their own figures.
  - To edit, use the Edit tool, or a small replacement script that asserts each old string occurs exactly once.
  - Compile from `memos\`.
- **Slides material:**
  - `slides\K_50mK.pdf` compares 34 and 50 mK for #1.
  - `slides\geom_eqs_crop_v4.pdf` and `slides\geom_eqs_png\eq-01…10.png` have the stretching-nonlinearity equations, with x along the tube and z the displacement.
  - Older `geom_eqs*` files in that folder are outdated.

## 6. The 50 mK convention (most recent change)
- The user decided that every dataset below 50 mK, i.e. group A #1 and #3–#6, uses T_mode = 50 mK. The basis is not documented yet.
- **Scaling with temperature:**
  - satellite K⁺, K⁻ and the worst case go as 1/(n̄+½): ×0.678 for #1, ×0.685 for #3–#6;
  - K_th and K1 go as 1/T: ×0.677 and ×0.684;
  - K2 goes as 1/T²;
  - ℛ and the |B_j|α line-shape predictions do not change.
- **Already done:**
  - memo v32: every table and text value for group A, plus the dataset pages for #1, #4 and #6, which use `figs_short_v23\kerr_*_50mK.png` through an `\IfFileExists` in the `\dsfig` macro;
  - Fig. 3 and the satellites-only figure (`k_vs_f0_v32.png`, `k_vs_f0_sat_v32.png`);
  - the `kerr_50mK\` refit;
  - the `slides\K_50mK.pdf` comparison table.
- **Not yet at 50 mK:**
  - memo summary and §K_th text ("34–157 mK");
  - §(e) sensor bound ("49 kHz at 34 mK");
  - the v3/v7 group-A softening appendix (K_th values and figures);
  - "n̄+½ = 5 at 34 mK" in the time-trace section;
  - the T column of the linewidth table;
  - the titles in `thermal_spectra.pdf` and `heatmap_raw.py`;
  - `higher_order.py` / `higher_params.py` themselves (only the kerr_fit stamps are rescaled);
  - the default (non-`t50`) `kerr_summary.csv` and `figs\`.

## 7. Open tasks (ask before starting any that creates a new memo version)
1. **Finish 50 mK consistency.** About 15 min of edits plus a 1 min compile for the memo text items in §6. Each script with a T label needs a 50 mK floor, e.g. `T = max(T, 0.05)` (2–5 min each). Ask whether this goes into v32 in place or into a v33.
2. **Make 50 mK the default** instead of `t50`? This is the user's decision. It would change `kerr_summary.csv` and everything that reads it. A full rerun takes about 15 min.
3. **Softening appendix:** rescale the v3/v7 group-A K_th values and figures to 50 mK. These come from `softening_kerr.py` / `kth_vs_softening.py`; check which ones.
4. **Notation:** memo §Origin(a) uses x = displacement and z = position; the slides use the reverse. Unify only if asked.
5. **Cleanup:** the stale `SQ\thermal_spectra.pdf` in the root could not be deleted because it was open; delete it when it is free. The `slides\` folder has superseded `geom_eqs*` versions and LaTeX aux files.
6. **Physics follow-ups raised in the memo** (no code exists yet):
   - K⁺ at two bath temperatures in one gate configuration, to separate temperature-independent stretching/deflection from charge mechanisms;
   - why #1 and #6 lie 2.7–4.7× above the rigid-clamp K_geom.

## 8. Pitfalls already hit
- **K units:** ordinary Hz per phonon everywhere, with no 2π. Γ is a HWHM in Hz.
- **n_d** uses n̄+½, not n̄.
- **K_th** depends on T through hf0/k_BT. Γ from the thermal fit is 3.75–6.2× the satellite Γ in group A; use the satellite or ACF Γ.
- **#3 and #4** share thermal run 117, and **#5 and #6** share 154. A change for one changes the other.
- **The δω uncertainty**, not row scatter, dominates the error on K (memo table "dwerr").
- **`kerr_fit` cache keys** include the db name and run range. A new dataset has to read the DB once, which is slow for the large DBs.
- **Thermal-spectrum noise** differs by orders of magnitude between runs because of averaging time (32 h vs 69 s). Don't read it as a physical difference.
- **Spurious fixed lines** sit at about ±14.5–15.5 kHz and ±94.9 kHz from the tone in group A, and are excluded via `excl_kHz` / `notch_lines`. The trackers lock onto them if they are not excluded.

## 9. Further documentation
- **Memo series:**
  - `memos\kerr_memo_short_v26…v32` is the short memo, current at v32.
  - `memos\kerr_memo_v39…v42` is the long memo, older.
  - `memos\kerr_formulas.pdf` has the formulas.
- **Notes in `SQ`:**
  - `NOTES_satellite_shape.md`, `UNCERTAINTIES.md`;
  - `memos\handoff_driven_response_crosscheck.md` (v7 foldover cross-check).
- **Claude Code memory**, with more background on other threads (autocorrelation, driven sitpos, v39 softening, f0-vs-gate ladders, trace sitpos, gate-timeline tool): `C:\Users\sforstner\.claude\projects\c--Users-sforstner-csqcodes\memory\`. Read `MEMORY.md` there first.
