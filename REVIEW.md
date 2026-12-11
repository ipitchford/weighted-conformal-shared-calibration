# Review record

This file summarises the internal review of this release and how each finding was resolved. Section and theorem numbers refer to `manuscript.pdf`. The review was AI-assisted throughout: a five-role review (editor, methodology, domain, cross-disciplinary perspective and a devil's advocate), adversarial proof audits by a second AI model (one prompt per claim, then a targeted second round on new material), and independently written code. None of this is peer review.

## Input

The source consisted of two manuscripts sharing one sampling model: a paper on the global null and a companion on batches with signals. The companion imported a lemma, displays, a tilt construction and the deletion argument from the first paper by number, and the first paper's closing decision used a section of the companion. The two were merged into one paper with two signposted parts. One reviewer argued for keeping them separate so that the mixed-batch results would not be overlooked; the merged title, abstract and claims table carry the Part II results to address that concern.

## Correctness findings

No reviewer or audit found an error in a stated result. The findings below were gaps or imprecisions.

| Finding | Resolution |
|---|---|
| The fixed-ratio lower bound for batches with signals (one block, bounded B) was only sketched, yet the corollary on the remaining gap relied on it. | Written out in full as Proposition 13.2, audited in the second round, and its limiting computation checked by an independent simulation (`checks/independent/fixedB_mc.py`). |
| The finite-bound corollary did not display the explicit form of the excess. | Corollary 8.3 now states FDR − q ≤ K(q) q mb/(n+1). |
| A normalising constant μ was used before definition in the envelope section; a remark of Lim was described as a "Gaussian" random walk. | μ = E_P w is recalled before use; Remark 33 is described as a random-walk interpretation, as written by Lim. |
| In the rejection-count proof it was not explicit that all ranks and the forced count are recomputed after replacing a calibration point, nor that thresholds are BH thresholds in [τ, q]. | Both stated (Section 12.1). The Chebyshev bad event is now displayed with its size O(x/ε²). |
| The rank-cap certificate asserted only a bound below 0.332 while the theorem states 0.331907. | `checks/mixed-rank-cap.py` now asserts the stronger bound; its output is unchanged. |
| The expression bounding the capped programme lets every positive excess take its full cap at once. | Stated precisely in Section 12.2; the capped value itself is smaller but not computed rigorously. |
| The Gaussian comparison in Section 12 was too brief. | Expanded: central limit theorem on fixed segments, covariance domination, Jensen's inequality for the convex maximum, uniform integrability. |
| Lim's Corollary 77 and Theorem 78 were described by their conclusions rather than their assumptions; Proposition 7's finite-m factor was omitted; the leave-one-out identity was cited to Lim's Lemma 2, which uses it, rather than to Lemma 66, which states it. | Corrected in Sections 1, 11, 13 and 14. |
| A theorem-numbered pointer to Pournaderi (Lemma E.3, condition (28)) could not be verified in the preprint. | Replaced by the verified pointers (Theorem 4.1 and Section 5.2). |

## Second audit round

The new and rewritten material was audited again: Proposition 13.2 and Corollary 13.3 in full, and the revised passages of Sections 1, 10, 12, 14, 17 and the Part II introduction. Proposition 13.2 was confirmed, including an independent recomputation of its limit (0.0220746372766 at q = 0.1, γ₀ = 0.5). The second-law enclosure in Section 10 and the necessary-to-sufficient ratio were replayed. The remaining findings were repairable and have been repaired:

| Finding | Resolution |
|---|---|
| The Gaussian comparison in Section 12.1 assumed one limiting covariance, but the covariances may oscillate along the design sequence. | The argument now passes to covariance-convergent subsequences and concludes for the limsup over the whole sequence. |
| A new sentence in Section 14 inferred that outliers under bounded overlap are rarely rejected. This is false: the BH threshold grows with the rejection count, and with 99 outliers at Λ = 19 each is rejected with probability above 0.5. | Replaced by an accurate statement of what the overlap condition limits (concentration of a single report near zero), with the example. |
| The practical reading in Section 17.1 applied the two-block coefficient 0.0556, which needs a growing weight ratio, to B = 2. | Uses the fixed-ratio coefficient 0.0221 of Proposition 13.2 instead; the naive range becomes 0.7%–10.5%. The open-problem bracket now states the regime. |
| Lim's Theorem 6 requires B ≤ n; the endpoint 0.8268 rounded q₂ upwards; ρ = 1 was called a boundary value; a percentage and a level were rounded inconsistently; the description of the capped relaxation was imprecise; the calculator's fallback rule was described loosely. | Each corrected in place. |

## Scope and attribution findings

| Finding | Resolution |
|---|---|
| "Sharp" was used for statements that are sharp only to first order. | The title and text now say "first-order" throughout; Section 10 reports that the worked law's own first-order excess (0.000117) overstates its certified excess (0.0000825) by about 40%, and Section 10.2 shows a law where the leading term is eight times too large. |
| On (log 2, q₂], q₂ ≈ 0.82675, C(q) coincides with a value implicit in Lim's construction. | Stated in the abstract, Section 1.3 and Section 3: there the new part is the matching upper bound. |
| Lim already showed that the positive-curvature condition fails above its threshold. | Remark 6.2 credits this and states that the new part is that it holds everywhere below. |
| The comparison with Lim's Theorem 17 replaced B̄ by the raw cap without saying so. | Section 9.3 and the abstract say "using the same information (the raw weight cap alone)"; B̄ is defined as Lim defines it. |
| Missing context and references: weighted conformal prediction, PRDS of conformal p-values, the harmonic bound under arbitrary dependence, Simes under positive dependence, Dirac–uniform configurations, closed testing. | Added (Sections 1, 6.1, 8, 17.2) with verified DOIs. |
| Gendered pronouns for a cited author. | Removed. |

## Interpretation findings

| Finding | Resolution |
|---|---|
| All guarantees are marginal over the calibration sample, which a practitioner can misread. | Stated in the abstract, the plain-language box, Section 2.3 and the discussion, with a simulation of the size given the calibration sample (standard deviation about 0.015 in the 100-test design). |
| Readers need context, signposting, a claims table, notation and figures. | Added: plain-language box, contents, "what was known / what this paper adds / how to read", claims table, notation table, three figures, signposts for each part, a discussion section. |
| Part II coefficients needed translation to a concrete scale, and the meaning of the overlap condition needed stating. | Section 17.1 translates them at q = 0.10; Section 14 explains what the overlap condition limits and what it does not. |
| The 1.98% weight-error adjustment is sufficient, not necessary. | Stated in Sections 15.2 and 17.1. |

## Calculator findings

The calculator switched abruptly to the harmonic bound at level 0.25. The switch now follows the actual validity condition of the finite bound (mB/(n+1) ≤ 1/2, and for m ≥ 82 the condition (82α + 21x)/60 < 1), shows the reason whenever the harmonic bound is used, credits Hommel and Benjamini–Yekutieli, adds a qualifier that the level is a worst-case guarantee averaged over calibration samples, and fixes singular/plural wording. The rational test now covers 70 level and subset cases, including both sides of the new switch. The page makes no network requests.

## Extension

The review asked for the exact worst size in the 100-test design. The upper end of the bracket was tightened from 5.0157905% to 5.0157668% by evaluating the finite-bound series exactly, and a search over three-stratum laws raised the lower end from 0.050082464285 to 0.050082475755. The exact worst case remains open. A sharp mixed-batch coefficient at q = 0.10 was also considered and not pursued: the relaxation behind the upper coefficient is exhausted at K = 13, a sharper value of the capped programme could only be estimated by simulation (roughly 0.30–0.32, not certified), and the two-block family is optimised.
