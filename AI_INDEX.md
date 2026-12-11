# AI_INDEX

Machine-oriented index of this package. Theorem and section numbers refer to [manuscript.pdf](manuscript.pdf); the source is [manuscript.tex](manuscript.tex).

- Title: Shared calibration in weighted conformal multiple testing: sharp first-order constants, finite bounds and batches with signals
- Author: Anonymous. Licences: text, figures and outputs CC0-1.0; code MIT ([LICENSE.md](LICENSE.md)).
- Status: AI-assisted; proofs read by an AI reviewer and audited adversarially by a second AI model; not peer reviewed; not formalised. Scripts check finite statements and evaluate constants only.
- Field: multiple testing, conformal inference under covariate shift, probability (Borel distributions, random-walk and Brownian maxima).
- Problem addressed: R. Lim, "Almost controlled: The FDR of Benjamini–Hochberg on weighted conformal p-values", arXiv:2611.21509v1 (November 2026), Section 7 and Conjecture 20; the weighted conformal selection setting of Jin and Candès, arXiv:2307.09291.
- Version 0.1.0-candidate. DOI [10.5281/zenodo.25107894](https://doi.org/10.5281/zenodo.25107894) (concept DOI [10.5281/zenodo.25107893](https://doi.org/10.5281/zenodo.25107893)). Repository https://github.com/ipitchford/weighted-conformal-shared-calibration. Page https://evidencepress.org/releases/weighted-conformal-shared-calibration/

## Setting

n calibration points from P, m test points from the target Q, density ratio w = dQ/dP with raw weights in [1, B]. Weighted conformal p-values with own weight and randomised ties (equation (1)). Simes global test and Benjamini–Hochberg (BH) at level q. Excess = size − q (global null) or FDR − q (signals). Regimes: m → ∞ with mB/n → 0 (first order), and finite n, m, B.

## Claims

| Id | Statement (short) | Location | Status | Evidence |
|---|---|---|---|---|
| S1 | Largest size over all score laws = q + (qmB/n)[(1 − 1/B)C(q) + o(1)]; C(q) from a Borel recurrence; C(q) = (1 − q)/2 for q ≤ log 2; strictly larger above; C(q) = (1 − q)(1 − e^{−q}) on (log 2, 0.826754877621]. | Theorem 3.1, Section 4 | Proved (first order) | Proof; [checks/independent/constants.py](checks/independent/constants.py) |
| S2 | Ties cannot raise the leading term. | Lemma 5.1 | Proved | Proof; [checks/enumerate.py](checks/enumerate.py) |
| S3 | Sign pattern of band curvatures; all positive iff q < m(1 − 2^{−1/(m−2)}). | Lemma 6.1, Remark 6.2 | Proved | Proof; [checks/enumerate.py](checks/enumerate.py), [checks/independent/constants.py](checks/independent/constants.py) |
| S4 | Exact first-order optimum at each m. | Theorem 6.3, Propositions 6.4, 6.5, 7.1 | Proved (first order) | Proof; [checks/profiles.py](checks/profiles.py), [checks/check-width.py](checks/check-width.py) |
| S5 | Finite-sample bound for all n, m, B with ties: FDR − q ≤ K(q) q mb/(n+1). | Theorem 8.1, Corollary 8.3 | Proved | Proof; [checks/checkconst.py](checks/checkconst.py), [checks/referee-check.py](checks/referee-check.py), [checks/referee-mixed-ties.py](checks/referee-mixed-ties.py), [checks/referee-heavy-tie.py](checks/referee-heavy-tie.py) |
| S6 | 100 tests, n = 19,999, B = 2, q = 0.05: worst size in [0.050082475755, 0.05015767]. Level 0.04984259 guarantees 5%. | Section 10 | Proved, computer-assisted | [checks/continuous.py](checks/continuous.py), [checks/interval-independent.py](checks/interval-independent.py), [checks/witness.py](checks/witness.py), [checks/independent/production.py](checks/independent/production.py), [checks/extension/family_search.log](checks/extension/family_search.log) |
| S7 | Lim's Theorem 17 with the same information gives 5.72924% there. | Section 9.3 | Certified | [checks/lim-comparison.py](checks/lim-comparison.py) |
| S8 | Signals present: the constant in Lim's envelope bound is d_∞ ∈ (0.6087401, 0.6087408) in independent sampling. | Theorem 11.1 | Proved (asymptotic) | Proof; [checks/gaussian-walk.py](checks/gaussian-walk.py), [checks/independent/gaussian_envelope_mc.py](checks/independent/gaussian_envelope_mc.py) |
| S9 | BH upper coefficients 0.4025573771 in general and 0.331907 for identically distributed reports. | Theorem 12.1 | Proved (asymptotic) | Proof; [checks/gaussian-bridge.py](checks/gaussian-bridge.py), [checks/mixed-rank-cap.py](checks/mixed-rank-cap.py) |
| S10 | Two-block lower coefficient 0.0556215747 at q = 0.10 as B grows (one block: 0.05407160); fixed-ratio version (1 − γ₀)/√(1 + γ₀) c(q). | Theorem 13.1, Section 13.2, Proposition 13.2, Corollary 13.3 | Proved (asymptotic) | Proof; [checks/two-block.py](checks/two-block.py), [checks/mixed-diagnostic.py](checks/mixed-diagnostic.py), [checks/independent/fixedB_mc.py](checks/independent/fixedB_mc.py) |
| S11 | Finite bound under bounded overlap. | Theorem 14.1 | Proved | Proof; [checks/mixed-overlap.py](checks/mixed-overlap.py) |
| S12 | Simultaneous bound on false discoveries in subsets chosen after testing; weight-error transform. | Section 15 | Proved | Proof; [checks/calculator_test.py](checks/calculator_test.py) |
| S13 | Rank-grid cost at constant weight: 0 ≤ q − R* ≤ m(m − 1)/(8N(N + 1)), attained for m = 2. | Theorem 16.1 | Proved | Proof; [checks/unweighted.py](checks/unweighted.py) |
| S14 | Corrected passage from Lim's Poisson model to independent sampling. | Appendix A | Proved | Proof; [checks/boundary.py](checks/boundary.py) |
| O1 | Exact worst size in the 100-test design. | Section 10 | Open | Bracket S6 |
| O2 | Sharp BH coefficient with signals at q = 0.10, as m, B → ∞. | Corollary 13.3 | Open | Between 0.0556 and 0.3320 |

## Key objects

- C(q): Borel recurrence (equation (2)); q₂ = 0.826754877621.
- Band curvatures K_k (equation (11)); forced count (equation (10)).
- Finite constant C_m(q, x) (equation (14)); refined with d companions (equation (15)).
- Envelope d_m^G = E max_k k^{−1} Σ_{i≤k} G_i for standard normals G_i.
- c(q) = (1 − q)e^{−1−2q}/(2√(2π)), the one-block coefficient.

## Files

- [README.md](README.md): overview, reproduction commands with times.
- [VERIFICATION.md](VERIFICATION.md): what was checked and what was not.
- [REVIEW.md](REVIEW.md): review findings and resolutions.
- [checks/reproduce.py](checks/reproduce.py): runs the 19 supplied checks against [checks/logs](checks/logs).
- [checks/independent](checks/independent): independent recomputations and simulations, with logs.
- [checks/extension](checks/extension): search over three-stratum laws.
- [tool/weighted-simes.html](tool/weighted-simes.html): offline calculator; notes in [evidence/app-notes.md](evidence/app-notes.md).
- [evidence/SOURCES.md](evidence/SOURCES.md): attribution and literature boundary; [evidence/search-queries.txt](evidence/search-queries.txt), [evidence/target.yaml](evidence/target.yaml).
- [licences](licences), [SHA256SUMS](SHA256SUMS).
- Release records: [CITATION.cff](CITATION.cff), [RESEARCH_GATES.json](RESEARCH_GATES.json), [REPLAY_RECEIPT.md](REPLAY_RECEIPT.md), [ENVIRONMENT.txt](ENVIRONMENT.txt), [.zenodo.json](.zenodo.json), [CI workflow](.github/workflows/verify.yml).

## Replay

From the package root with Python 3.10 or later (assertions enabled; no network):

- `sha256sum -c SHA256SUMS` checks every file.
- `python3 -B checks/reproduce.py` reruns the 19 supplied checks and compares each output byte for byte with [checks/logs](checks/logs); every line must end `same True`.
- `python3 -B checks/calculator_test.py` (needs Node.js) checks the offline calculator against exact rational arithmetic and prints `Passed 70 rational level and subset checks.`

At release these were replayed once from a fresh extraction with CPython 3.12 and one thread ([REPLAY_RECEIPT.md](REPLAY_RECEIPT.md), [ENVIRONMENT.txt](ENVIRONMENT.txt)). GitHub CI on Linux reruns them on every push. The independent checks are listed in [README.md](README.md).

## Scope and limits

All guarantees average over calibration samples: given one fixed calibration sample, the false-alarm probability in the 100-test design varies with a standard deviation of about 1.5 percentage points, far more than the worst-case excess. The first-order constants are limits, not finite-sample guarantees; only the finite theorems are guarantees. The exact worst size in the 100-test design and the sharp coefficient with signals remain open. Weights estimated from the calibration data, dependent test draws and unbounded weight ratios are not covered. Unrefereed candidate.

## Credit

The problem, the perturbation calculus and the one-block construction are Lim's (arXiv:2611.21509); on (log 2, q₂] the value of C(q) was implicit in Lim's construction and only the matching upper bound is new. The weighted p-values are those of Tibshirani et al. and of Jin and Candès; Simes, Dempster, Finner and Roters, Hommel, and Benjamini and Yekutieli supply classical tools. No priority claim is made.

## Assurance

AI-assisted, internally checked, not peer reviewed, not formalised. Every proof was read by an AI reviewer and audited adversarially by a second AI model, with a second round on new and rewritten proofs. Finite statements are certified in exact rational, integer or outward-rounded interval arithmetic by 19 standard-library scripts that replay byte for byte; key constants and the worked-design bracket were recomputed by separately written code; the offline calculator is cross-checked against exact rational arithmetic on 70 cases. These are AI-assisted checks, not peer review. See [VERIFICATION.md](VERIFICATION.md), [REVIEW.md](REVIEW.md) and [RESEARCH_GATES.json](RESEARCH_GATES.json).
