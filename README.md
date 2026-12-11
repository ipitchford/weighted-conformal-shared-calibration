# Shared calibration in weighted conformal multiple testing

**Sharp first-order constants, finite bounds and batches with signals**

Version 0.1.0-candidate. DOI [10.5281/zenodo.25107894](https://doi.org/10.5281/zenodo.25107894) (all versions: [10.5281/zenodo.25107893](https://doi.org/10.5281/zenodo.25107893)).

Start with **manuscript.pdf**.

Weighted conformal p-values adapt conformal inference to covariate shift: each calibration point is reweighted by a known density ratio between the test population and the calibration population. When many tests share one calibration sample, their p-values are dependent, and the Benjamini–Hochberg (BH) procedure and the Simes global test can exceed their nominal level q. Lim (arXiv:2611.21509, November 2026) bounded the excess and posed several questions about it. This paper answers the questions for the case where every null hypothesis is true and narrows those for batches with signals. Here n is the calibration sample size, m the number of tests and B the cap on the ratio of raw weights.

Main results:

- **Every null true (Part I).** As m grows and mB/n → 0, the largest false-alarm probability over all score laws is q + (qmB/n)[(1 − 1/B)C(q) + o(1)], with C(q) given by a short recurrence in Borel probabilities (Theorem 3.1). C(q) = (1 − q)/2 for q ≤ log 2, as Lim conjectured, and is strictly larger above. On (log 2, q₂], with q₂ = 0.826754877621…, the value was implicit in Lim's construction, so there the new part is the matching upper bound. The paper also proves the sign pattern of the band curvatures, which settles Lim's positive-curvature question (Lemma 6.1, Remark 6.2), and the exact first-order optimum at every m (Theorem 6.3).
- **A finite-sample bound** valid for every n, m and B, with arbitrary ties (Theorem 8.1). For 100 tests, 19,999 calibration points, weight ratio two and nominal level 5%, the worst false-alarm probability lies between 5.00824% and 5.01577% (Section 10). Lowering the level to 4.984% restores a guaranteed 5%.
- **Batches with signals (Part II).** The excess is then of order √(mB/(nq)). The paper finds the exact limiting constant 0.60874 of Lim's envelope bound, upper coefficients 0.4026 in general and 0.331907 for identically distributed reports, and, as the weight ratio grows, a two-block construction attaining 0.0556215747 at q = 0.10, above the one-block value 0.05407160. A factor of about six remains open. Also: a finite bound under bounded overlap, simultaneous bounds for subsets chosen after testing, the cost of the rank grid at constant weight, and a corrected passage from Lim's Poisson model to independent sampling (Appendix A).

**What is not claimed.** The first-order results are limits; at finite sizes they are approximations without guaranteed error, and only the finite theorems are guarantees. All guarantees average over the calibration sample: given one particular calibration sample the false-alarm probability varies far more than the worst-case excess (standard deviation about 1.5 percentage points in the 100-test design). The exact worst case in the 100-test design and the sharp coefficient with signals remain open. Weights estimated from the calibration data, dependent test draws and unbounded weight ratios are not covered.

The research, proofs, computations and drafting were carried out with AI assistance. Every proof was read by an AI reviewer and audited adversarially by a second AI model; neither is peer review. The paper has **not been peer reviewed**, and no part of it is formalised in a proof assistant. Author: Anonymous.

## The offline calculator

`tool/weighted-simes.html` runs in a browser without network access. It computes a corrected level for the global test from the finite bound (Theorem 8.1), falls back to the harmonic bound of Hommel and of Benjamini and Yekutieli when that is smaller or when the weighted bound does not apply, and implements the simultaneous subset guarantee of Section 15. Read `evidence/app-notes.md` before use. It does not compute a general mixed-batch false discovery rate, and every input weight needs an externally justified population cap.

## Reproduce the checks

From the top folder of the package, with Python 3.10 or later:

~~~sh
sha256sum -c SHA256SUMS
python3 -B checks/reproduce.py              # 19 supplied checks, byte-for-byte against checks/logs; about 75 s
node --version && python3 -B checks/calculator_test.py   # calculator against rational arithmetic; a few seconds
~~~

Use Python without optimisation (`reproduce.py` refuses `-O`). The first command uses only the standard library and stops at the first mismatch. Floating-point checks can be sensitive to platform; the recorded logs include the platform used.

The independent checks in `checks/independent/` were written separately from the supplied scripts. Run each from that folder; [uv](https://docs.astral.sh/uv/) supplies the packages:

| Command | Purpose | Time (one thread) |
|---|---|---|
| `uv run --with mpmath python3 -I constants.py` | C(q), q₂, the positive-curvature threshold, M_{m,B}, C_m(q,x), the upper end of the Section 10 bracket | 9 s |
| `uv run --with sympy --with numpy --with mpmath python3 -I tiny_exact.py` | exact rational validation of `three_stratum.py` on small designs | 2 s |
| `uv run --with numpy --with mpmath python3 -I production.py` | floating-point dynamic programme for both Section 10 laws | about 20 min per law, 0.6 GB |
| `uv run --with numpy --with mpmath python3 -I cond_spread.py` | conditional size given the calibration sample (Section 2.3) | 30 s |
| `uv run --with mpmath python3 -I lim_decomposition.py` | decomposition of the factor 46.2 (Section 9.3) | 1 s |
| `uv run --with numpy python3 -I gaussian_envelope_mc.py` | simulated envelope constants at m = 2, 8, 32 | 2 s |
| `uv run --with numpy python3 -I fixedB_mc.py` | simulated limit in Proposition 13.2 | 25 s |
| `uv run --with mpmath python3 -I figures.py logs` | data for Figures 1 and 2 | 1 s |

Outputs are recorded in `checks/independent/logs/`. The search over three-stratum laws in Section 10 is in `checks/extension/family_search.py` (commands in its header; about 6 s per law, 58 laws recorded in `family_search.log`).

To rebuild the PDF: `latexmk -pdf -halt-on-error manuscript.tex` (pdfLaTeX with lmodern, amsmath, mathtools, tikz, tabularx, enumitem, framed, microtype, hyperref). The bibliography is inside the source.

## Package contents

| Path | Contents |
|---|---|
| `manuscript.tex`, `manuscript.pdf` | the paper (single source file) |
| `checks/*.py`, `checks/logs/` | supplied certificates and diagnostics with recorded outputs; `reproduce.py` runs them |
| `checks/independent/` | independent recomputations and simulations, with logs |
| `checks/extension/` | the search over three-stratum laws for the worked design |
| `tool/weighted-simes.html` | offline calculator |
| `evidence/` | calculator notes, sources and attribution, search record, problem target file |
| `VERIFICATION.md` | what was checked, how, and what was not |
| `REVIEW.md` | review findings and how each was resolved |
| `AI_INDEX.md` | machine-oriented index of claims and files |
| `LICENSE.md`, `licences/` | CC0 1.0 for text and outputs, MIT for code, font licence |
| `SHA256SUMS` | checksums of every other file |
