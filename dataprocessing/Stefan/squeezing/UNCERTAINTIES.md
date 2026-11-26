# Uncertainty budget — held out of the memo, reinstate if needed

Removed from the Kerr memo at v17 to reduce clutter. Nothing here is superseded; it is parked.
Regenerate with `python uncertainty_probe.py 3 7` (thermal fits are cached, so it is fast).

## Statistical vs systematic, per contribution

Statistical = from the fit covariance. Systematic = spread over the estimator's discretionary
choices: thermal fit half-window 20/40/80 FWHM and peak weighting 3 (default) / 1; for P_tone the
summation window scaled x0.5 and x2. Both datasets have Gamma from their satellites.

| quantity | #3 statistical | #3 fit choices | #7 statistical | #7 fit choices |
|---|---|---|---|---|
| Area_th | 0.10 % | 2.4 % | 1.4 % | 0.93 % |
| Gamma | 0.33 % | 10 % | 4.3 % | 18 % |
| beta | 0.79 % | 14 % | 13 % | 153 %, sign flips |
| P_tone | 0.002 % | 4.2 % | 0.0001 % | 0.05 % |
| **combined on K** | | **4.8 %** | | **0.93 %** |

## What this says

- Statistical errors are negligible and must not be quoted alone: 1e-4 % on P_tone is not a
  statement about how well it is known.
- The peak weighting is the dominant lever. Dropping it 3 -> 1 moves Gamma by 10-18 % and, on #7
  only, reverses the sign of beta.
- The calibration systematic on K itself is only 1-5 %. That is far too small to explain the
  factor-12 group-A spread, and must not be offered as an explanation for it.
- It is large enough on Gamma and beta to change conclusions rather than merely widen error bars.

## Raw scan output

### #3 (Area_th = 8.78718e-11 W)
```
n_fwhm=20  pw=3   Area=8.851e-11 W   Gamma=1502.0 Hz  beta= -850.7 Hz
n_fwhm=40  pw=3   Area=8.7872e-11 W  Gamma=1490.3 Hz  beta= -851.3 Hz
n_fwhm=80  pw=3   Area=8.7724e-11 W  Gamma=1487.3 Hz  beta= -851.7 Hz
n_fwhm=40  pw=1   Area=8.4383e-11 W  Gamma=1197.3 Hz  beta=-1095.1 Hz
P_tone over the 8 rows entering K: window x0.5..x2 -> 4.17 % median, 5.53 % max
```

### #7 (Area_th = 8.31152e-12 W)
```
n_fwhm=20  pw=3   Area=8.3564e-12 W  Gamma=384.1 Hz  beta= 164.0 Hz
n_fwhm=40  pw=3   Area=8.3115e-12 W  Gamma=379.7 Hz  beta= 166.6 Hz
n_fwhm=80  pw=3   Area=8.2882e-12 W  Gamma=377.5 Hz  beta= 167.8 Hz
n_fwhm=40  pw=1   Area=8.2023e-12 W  Gamma=249.3 Hz  beta=-339.6 Hz
P_tone over the 10 rows entering K: window x0.5..x2 -> -0.0115 % median, 0.0467 % max
```

## beta sign robustness across all datasets (`beta_sign.py`)

Weighting 3 -> 1. Only #7 flips, and it has the smallest |beta|/Gamma in the set.

| # | beta (w=3) Hz | beta (w=1) Hz | Gamma (w=3) | Gamma (w=1) | \|beta\|/Gamma | flips |
|---|---|---|---|---|---|---|
| 1 | +5542.6 | +6654.9 | 2399.7 | 2399.7 | 2.31 | no |
| 3 | -851.3 | -1095.1 | 1490.3 | 1197.3 | 0.57 | no |
| 4 | -851.3 | -1095.1 | 1490.3 | 1197.3 | 0.57 | no |
| 5 | +8025.4 | +8106.1 | 3041.8 | 3041.8 | 2.64 | no |
| 6 | +8025.4 | +8106.1 | 3041.8 | 3041.8 | 2.64 | no |
| 7 | +166.6 | -339.6 | 379.7 | 249.3 | 0.44 | YES |
| 9 | -1466.8 | -1668.8 | 2945.1 | 2444.1 | 0.50 | no |
| 10 | -1765.3 | -1629.5 | 774.9 | 804.0 | 2.28 | no |

## #10 conditioning-threshold scan (was in the memo's uncertainties section)

K over rows with wsat > f*|dw|:

| f | rows | K (Hz) | scatter (Hz) |
|---|---|---|---|
| 0 (no cut) | 11 | 55.1 | 29.8 |
| 2 | 5 | 83.4 | 11.9 |
| 3 (used) | 4 | 89.2 | 2.7 |
| 5 | 2 | 91.0 | 1.6 |

Scatter shrinks monotonically as the cut tightens: that measures how successfully rows were selected
for flatness, not how well K is determined. The quoted +-4.6 Hz takes the systematic as half the
spread over f=2..5; over the whole table it would be +-18 Hz.

## What the quoted errors in the memo do contain

Row-to-row scatter of accepted rows, the fridge-temperature range, and for #10 the conditioning
threshold sensitivity. They do not contain any of the above.

## The bounds that actually matter

Far larger than anything here, so these are what limit the result:

- #5 vs #6 (same gates, same thermal run): factor 2.9
- #3 vs #4 (same gates, same thermal run): factor 2.0
- group A as a whole (five sweeps, one gate configuration, one cooldown): factor 12
- satellite vs foldover route: factor 1.8 (#7), factor 1.9-3.8 (#1)
