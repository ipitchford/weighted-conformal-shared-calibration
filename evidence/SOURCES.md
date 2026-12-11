# Problem, attribution and literature boundary

11 December 2026. Section and theorem numbers refer to `manuscript.pdf`.

## Problem and reason for studying it

Jin and Candès apply weighted conformal ranks to selection under covariate shift. Section 6.3 of their preprint includes a bank marketing benchmark with 41,188 records. The present work concerns mathematical guarantees for that class of methods; those observations were not reanalysed. Lim (arXiv:2611.21509v1) gives examples in which ordinary Benjamini–Hochberg exceeds the nominal false discovery rate. Section 7 of that preprint asks about the constants, the passage to independent finite samples and the global-null questions.

A single oracle test is exactly uniform, but the other tests use the same calibration data. Under the global null the linear term therefore cancels. The obstacle is control of the quadratic term for arbitrary intervals of tied scores and thresholds approaching zero. With signals, a rejection count can respond to calibration fluctuations in the same draw, so a first-order effect survives. The discontinuity of the count also matters when approximating the experiment by a Poisson model.

## How to locate the closest results

| Source | What it supplies | How the paper uses it |
|---|---|---|
| Tibshirani, Foygel Barber, Candès and Ramdas (2019) | Weighted conformal prediction under covariate shift | Background (Section 1). |
| Jin and Candès, Sections 2–3 of the preprint | Self-weighted randomised ranks, target tilt and selection | Formula (1) uses this convention. Changing the rank formula changes the problem. |
| Bates, Candès, Lei, Romano and Sesia (2023) | PRDS of unweighted conformal p-values; calibration-conditional p-values | Section 1 (why weights matter) and Section 2.3 (what the guarantees mean). |
| Lim, Sections 5–7 and Appendix D | Problem, perturbation calculus, first bands, cancellation and decay, a conditional result for heavy cells, Conjecture 20 | Sections 3–6. Lim's band curvature is m(m−1) times K. Lim's Lemma 44, Theorem 46 and Lemmas 50–52 already imply that Conjecture 20 fails above log 2, and on (log 2, q₂] (q₂ ≈ 0.82675) the value of C(q) is implicit there (Section 3). The upper bound over all score laws, the exact optimum and the tie argument are the substantive additions. |
| Lim, Lemma 51, Theorem 53(1), Appendix D.6 | The positive-curvature condition fails above the stated threshold | Remark 6.2 proves that it holds everywhere below. |
| Lim, Theorems 17 and 78, Remark 79 | Tuned global bound, auxiliary sum, suggestion of exponential tail control | Section 9 proves a boundedness criterion and optimises the cited expression using the same raw cap in both inequalities. |
| Pournaderi (2026), Theorem 4.1 (proof) and Section 5.2 | Weighted Bahadur–Kiefer control on a grid of levels | Lemma 4.2 is a pointwise moment result with uniform constants, including atoms and the test weight. The exponent itself is familiar. |
| Finner and Roters (2001, 2002); Finner, Kern and Scheer, preprint equation (1.2) | BH under Dirac–uniform configurations; a count distribution with Borel summands | Section 6.1 uses these counts and limits. |
| Simes (1986); Dempster (1959) | The no-crossing identity; the line-crossing formula | Section 6.1. |
| Hommel (1983); Benjamini and Yekutieli (2001) | The harmonic bound under arbitrary dependence | Remark 8.2 and the offline calculator's fallback. |
| Lim, Proposition 3, Theorem 6, Proposition 7 and Remark 33 | Envelope reduction, finite upper bound, the (1 − 1/m)/√(2π) obstruction, and a random-walk interpretation of stacked cells with numerical values | Sections 11–12 find the envelope constant in independent sampling and use restrictions on actual rejection counts to bound BH more tightly. |
| Lim, Section 4, Theorems 11, 15, 35 and 37, Lemmas 39–40 and 66, Appendix C | One-block construction, its Poisson interpretation, a numerical search, the leave-one-out identity | Section 13 works in independent sampling and a joint limit. The two-block improvement concerns a limiting coefficient and does not dispute the values reported for Lim's finite searches. Appendix A answers a separate fixed-ratio question in the one-cell experiment and leaves Lim's iterated-limit coefficient unchanged. |
| Lim, Corollary 77 and Theorem 78 | Bounds under marginal anti-concentration and under conditional sub-uniformity with an exceptional-event term | Section 14 gives a bound under pair domination without an exceptional-event term. |
| Blanchard, Neuvial and Roquain (2020); Mary and Roquain (2022); Gazin, Blanchard and Roquain (2024); Deng and Fu (2026) | Reference-family post hoc bounds; rank-grid results | Sections 15 and 16. |
| Spitzer; Abramson and Pitman; Janssen and van Leeuwaarden | Random-walk maxima, Poisson representation, Gaussian walk probabilities | Sections 11–12 use these identities. Their discovery is not claimed here. |
| Song, Jin and Candès (2026); Goeman and Solari (2011); Goeman et al. (2019); Magnani, Sesia and Solari (2026) | Simultaneous FDP bounds and closed testing | Context in Section 17.2. |

## Scope of the search

The search record in `search-queries.txt` covers the initiating query set and revision checks. `target.yaml` records the global-null problem, normalisation and small exact instances. The literature check used indexed public web and arXiv material, journal records and accessible full texts, including Lim's 55-page version 1 and the relevant sections of Pournaderi. The search was repeated for mixed selection, switching blocks and conditional envelope constants. The Evidence Press release feed was checked on 11 December 2026; no earlier release concerns weighted conformal p-values or the Simes test. No competing exact all-law solution appeared in the results inspected. That cannot establish priority, and none is claimed. Recently submitted work, items without full-text indexing and unpublished proofs could be missing. No theorem depends on an unverified claim from a closed-access article.

## References

All references, with DOIs or stable links, are listed at the end of `manuscript.pdf`.
