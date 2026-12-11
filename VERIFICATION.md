# Verification record

What was checked for this release, how, and what was not. Section and theorem numbers refer to `manuscript.pdf`. Every check listed here was run for this release on 11 December 2026 unless stated otherwise.

## Kinds of evidence

- **Proof.** Every proof was read in full by an AI reviewer and audited adversarially by a second AI model, one audit per group of claims, with a second round on the proofs that were added or rewritten during revision (Proposition 13.2, Corollary 13.3, and the revised passages of Sections 10, 12 and 14). Neither is peer review. No part of the paper is formalised in a proof assistant.
- **Certified.** Exact rational or integer arithmetic, or interval arithmetic with outward rounding, in the scripts of `checks/`. A certified number is rigorous given the formula it evaluates; the formula itself rests on the proof.
- **Independent recomputation.** Scripts in `checks/independent/`, written for this release from the definitions in the paper, without reusing the supplied scripts' code.
- **Diagnostic.** Floating-point integration or simulation that supports a value without proving it.

## Supplied checks

`checks/reproduce.py` runs 19 scripts and compares each output byte for byte with `checks/logs/`. Python standard library only.

| Run | Platform | Result | Time |
|---|---|---|---|
| Recorded with the supplied checks | Python 3.12.16, Linux x86_64 | all 19 identical (`checks/logs/replay.log`) | — |
| Clean copy of the input, this release | Python 3.11.14, macOS arm64 | all 19 identical | 75.4 s |
| Final package, this release | Python 3.11.14, macOS arm64 | all 19 identical | 79.0 s |

One script changed during revision: `mixed-rank-cap.py` now asserts the bound 0.331907 that Theorem 12.1 states, rather than only 0.332. Its output is unchanged.

`checks/calculator_test.py` runs the offline calculator's code under Node and compares 70 level and subset results with exact rational arithmetic; it passed after the calculator changes described in `REVIEW.md`.

## Independent recomputations

| Quantity | Script | Agreement |
|---|---|---|
| C(q) by the Borel recurrence; the log 2 threshold; q₂ = 0.826754877621; C(q) = (1 − q)(1 − e^{−q}) on (log 2, q₂] | `constants.py` | to 40 digits |
| Band curvatures from the Hessian of the Simes rejection polynomial equal the forced-count formula | `constants.py` | exact for m ≤ 7 |
| Positive-curvature threshold q < m(1 − 2^{−1/(m−2)}) | `constants.py` | 40-digit sign scan, m ≤ 40, 60, 100 |
| First-order optimum M_{m,B} and the Section 10 first-order excess 0.000117441 | `constants.py` | matches the table of Theorem 6.3 |
| C₁₀₀(0.05, 0.01) = 0.637042065727 and the upper end 0.0501576679 of the Section 10 bracket | `constants.py` | the supplied table entry 0.638 gives 0.050157905; exact evaluation tightens it |
| Rejection probability of the first three-stratum law, Q = (1, 5, 1994)/2000 | `production.py` (floating-point dynamic programme) | [0.050082464285281, 0.050082464285285], within 3 × 10⁻¹⁴ of the integer certificate [0.050082464285258, 0.050082464285259] |
| The same for the best law found, Q = (20, 108, 39872)/40000 | `production.py` | [0.050082475755376, 0.050082475755377], within 3.1 × 10⁻¹⁴ of the integer certificate 0.050082475755346 |
| The dynamic programme itself | `tiny_exact.py` | exact rational integration against the Dirichlet law on four small designs; largest difference 4.4 × 10⁻¹⁶ |
| Decomposition of Lim's factor 46.2 | `lim_decomposition.py` | matches Section 9.3 |
| Figures 1 and 2 | `figures.py` | data recomputed; `logs/figures-data.tex` is identical to the data typeset in the paper |

## Diagnostics

| Quantity | Script | Result |
|---|---|---|
| Size given one calibration sample (Section 2.3) | `independent/cond_spread.py`, 2,000 samples | standard deviation 0.0150 around a mean of 0.0503 (constant weight) and 0.0499 (worked law) |
| Envelope constants d₂, d₈, d₃₂ (Section 11) | `independent/gaussian_envelope_mc.py` | 0.2823, 0.5224, 0.5869, standard errors below 0.0006; d₂ is exactly 1/(2√π) = 0.28209 |
| Limit in Proposition 13.2 | `independent/fixedB_mc.py`, 8 × 10⁶ draws per case | within 1.2 standard errors of the formula at (q, γ₀) = (0.1, 0), (0.1, 0.5), (0.3, 0.25). This checks the limiting computation, not the convergence argument |
| Two-block coefficients by a second route | `mixed-diagnostic.py` (supplied) | agrees with `two-block.py` |

## Search over three-stratum laws (Section 10)

`checks/extension/family_search.py` evaluates the integer certificate for target laws with masses (A, D, L − A − D)/L. The 58 laws recorded in `family_search.log` cover L = 20,000 on a grid and L = 40,000 near the best point. The best value found, 0.050082475755346 at (20, 108)/40000, is the lower end of the bracket in Section 10. The search is restricted to three strata with weights (1, 2, 1); it does not show that the exact worst case lies in that family.

## What was not checked

- The asymptotic theorems (Theorems 3.1, 4.1, 6.3, 11.1, 12.1, 13.1, Proposition 13.2, Corollary 13.3) rest on proofs alone. Their error terms are not quantified, and no numerical check can confirm a limit.
- No part of the paper has been formalised, and no human expert has read it.
- Floating-point diagnostics can differ in the last digits across platforms; certified outputs are reproducible byte for byte on the two platforms above.
- The literature search is described in `evidence/SOURCES.md`. Work that is recent, not indexed or not public could be missing.
- The calculator was tested against exact arithmetic on the cases in `checks/calculator_test.py`, not on every input. It was rendered and exercised in a headless desktop Chrome only; other browsers were not tried.
