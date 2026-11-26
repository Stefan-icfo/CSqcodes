# Why are the satellite peaks (nearly) Lorentzian when the thermal line is not?

Working notes, 2026-09-18. Kept so the reasoning survives conversation compaction.
Sources actually read: Huber/Weig PRX **10**, 021066 (2020) = `[H]`, Secs. V–VI;
Ochs/Weig PRB **104**, 155434 (2021) = `[O]`, Secs. I–IV; Gieseler/Quidant Nat. Phys. **9**, 806
(2013) = `[G]`.

## The question

Our undriven thermal line is strongly non-Lorentzian (Kerr-skewed, `R = K(n̄+½)/2Γ` = 1–15). `[H]`'s
model makes each satellite a *Lorentzian* of HWHM Γ. Intuitively the sidebands ought to inherit the
thermal lineshape, but they do not. Measured: mostly Lorentzian at higher T / weaker nonlinearity,
mildly skewed for the cold strongly-nonlinear sets — always far less skewed than the thermal line.

## The resolution

**The satellites are not the thermal line.** They are the fluctuation spectrum about the *driven
fixed point*, in the rotating frame; the thermal line is the fluctuation spectrum about the
*undriven* state. Different states, different statistics.

- Undriven: energy wanders over the full thermal distribution, `E ~ Exp(k_BT)` — **one-sided**, so
  the Gibbs-weighted superposition is strongly skewed. Controlling ratio `R = K(n̄+½)/2Γ`.
- Driven: `[H]` Eqs. (6)–(7) linearise about the fixed point ("keeping the lowest-order terms"),
  giving a damped harmonic oscillator at `ω_j` with decay Γ driven by white noise → Lorentzian **by
  construction**. `ω_j` is a constant coefficient there; the nonlinearity is already absorbed into it.

**The relevant small parameter is `n_th/n_d`, not `K(n̄+½)/Γ`.** A mode can be violently nonlinear in
the undriven sense and still show clean Lorentzian satellites, provided the drive dominates. This is
why the colleague's claim ("they should still be Lorentzian") is right — but for this reason, not
because the nonlinearity is weak.

### Why a little skew survives, quadratically suppressed

With `a = √n_d + δa`, `⟨|δa|²⟩ = n_th`:

    n = n_d + 2√n_d·Re(δa) + |δa|²

The first fluctuation term is **linear in a Gaussian → symmetric**. The exponentially distributed
(skewing) piece is `|δa|²`, entering at relative order `n_th/n_d`. Hence

    broadening beyond Γ  ~  √(n_th/n_d)      (first order)
    skew                 ~   n_th/n_d        (second order)

So satellite skew is quadratically suppressed relative to the thermal line's — exactly the observed
"skewed, but much less than the thermal".

### Dykman–Krivoglaz one level up

Cleanest framing: the satellite is the *thermal line of the rotating-frame oscillator* (frequency
`ω_j`, damping Γ, anharmonicity from expanding `h(x₁,x₂)` past quadratic about the extremum). Same
criterion, applied in the rotating frame:

    R_sat  ~  ω_j·(n_th/n_d) / 2Γ

Lorentzian when ≪1, skewed when ≳1.

**NB the prefactor is a scaling estimate only** — doing it properly needs `h(x₁,x₂)` expanded to
quartic order about the extremum. Not done.

## Numbers (state as of 2026-09-18)

| ds | n_th/n_d | ω_j (kHz) | Γ (Hz) | R_sat | measured wing ratio |
|----|---------:|----------:|-------:|------:|--------------------:|
| 1  | 3.15 | 7.7  | 470 | 26   | 2.94 |
| 6  | 1.21 | 5.7  | 450 | 7.7  | 1.02 |
| 4  | 0.59 | 7.5  | 402 | 5.5  | 2.12 |
| 5  | 0.70 | 4.4  | 450 | 3.4  | 2.67 |
| 10 | 0.20 | 23.0 | 775 | 3.0  | 0.52 |
| 3  | 0.26 | 8.2  | 377 | 2.8  | 0.85 |
| 7  | 0.036| 8.6  | 135 | 1.1  | 0.60 |

Trend holds at the ends: #1 most skewed and largest `R_sat`; #7/#3 least skewed and smallest.
**#6 is the outlier** — predicted 7.7, measured essentially symmetric (1.02). Unexplained.

A naive inhomogeneous-broadening estimate (treat δn as a quasi-static shift of `ω_j`,
`dω_j/dn = K(3u−2δω)/ω_j`, `σ_n = √(2 n_d n_th)`) gives `Δω_j/Γ` = 15–43 for nearly every dataset,
i.e. satellites broadened 15–43×. **Not observed** — `Γ_sat/Γ` is 0.94–1.14 throughout. So that
picture is wrong: the fluctuation is not a slow independent variable, it *is* the `ω_j` oscillation.
Kept here as a recorded dead end.

## Does it contradict `[H]`?

**No — it sits outside the stated approximation.** Two explicit caveats in the paper:

1. Eqs. (6)–(7) are the linearisation keeping lowest-order terms; the amplitude dependence of `ω_j`
   is exactly what is dropped.
2. Eq. (11) is claimed only **near** each satellite — written "for `|ω − ω_F ∓ S_jω_j| ≪ ω_j`". The
   Lorentzian is a statement about the *core*, not the wings.

Point 2 matches our measurements well: core HWHM tracks `Γ_sat` across the set (0.40/0.45 on #6,
0.12/0.135 on #7, 0.68/0.775 on #10 — within 10–25%), while the wings depart. Our group-A sets sit
at `n_th/n_d ≳ 0.6`, where `[H]`'s linearisation is marginal — and those are the skewed ones.

## The `[O]` PRB connection — and why the test FAILED

`[O]` is about the deterministic response (broken inversion symmetry, cubic `βq³` in the potential,
second harmonic at `2f_d`). **Nothing on fluctuation spectra or satellite shapes.** But:

- Its Eq. (5), `ω_eff ≈ ω₀ + (3γ/8ω₀)A²`, independently confirms our §I.2 backbone formula — a free
  citation for a formula the memo currently states bare.
- Its Eq. (6), `γ → γ_eff = γ − 10β²/9ω₀²`, is negative-definite, so `γ_eff` can be negative with
  `γ > 0`; and cubic vs quartic scale differently with amplitude, so `f(A²)` curves upward. That is a
  physical mechanism for `η₂ > 0` (found on every dataset but #7).

**Tempting hypothesis, now rejected**: that the `K` (large amplitude) vs `K_th` (small amplitude)
sign disagreements are this crossover. Both K's are *secant* slopes of `f(n)`, so for
`f(n) = f₀ + K₁n + K₂n²` the prediction is

    K_sat − K_th = K₂·(n_d − n_th)

Result: **sign correct in only 4 of 8 datasets.**

- #1 kills it: `n_d = 1.6 < n_th = 5.13`, so positive curvature predicts `K_sat < K_th`; measured is
  +1613 Hz the other way. Numerically `K₁ + K₂n_d` = 203 + 313 = 516 Hz vs measured `K_sat` = 2796 Hz
  (factor 5.4).
- #5 is the mirror failure: largest `K₂` (344), `n_d > n_th`, predicted the largest positive
  difference, measured the largest negative one (−724 Hz).
- #7 is the one clean success (η₂ < 0, `n_d ≫ n_th`, `K_sat < K_th`).

The naive "K_sat > K_th and η₂ > 0" scores 7/8 but is vacuous — most `K_th` are small or negative, so
the inequality is nearly automatic.

**Conclusion: the thermal lineshape's curvature does not extrapolate to the satellite amplitude.** A
single quadratic `f(n)` cannot describe both measurements on most datasets. `[O]`'s mechanism remains
a plausible reason for `f(n)` to curve at all, but does not reconcile the two routes.

## Open threads

1. **#6**: predicted strongly skewed, measured symmetric. No explanation.
2. **Prefactor** in `R_sat` — needs `h(x₁,x₂)` expanded to quartic order about the extremum.
3. **`n_d < n_th` on #1 (1.6 vs 5.13) and `n_d ≈ n_th` on #9.** The satellite route assumes the
   coherent amplitude dominates the fluctuations; on those two it does not. Same condition that
   governs the lineshape question. Worth flagging in the memo's validity section.
4. Whether the measured wing ratios are robust enough to test the `n_th/n_d` scaling quantitatively —
   they come from `sat_asym.py`, single-branch, and #10's rests on 3 rows.

## Where things live

- `sat_asym.py` — satellite stacking, wing ratios, `satpair_*.png` (memo panels),
  `satellite_asymmetry.png`, `satellite_branch.png`.
- `kerr_summary.csv` — K, K_th, Γ, δω, n_d range per dataset.
- `higher_params.json` — η₁, η₂, K₁, K₂ from the peak-weighted two-parameter fit.
- Memos: `memos/kerr_memo_v40.tex` (full), `memos/kerr_memo_short_v6.tex` (condensed, no #7).
