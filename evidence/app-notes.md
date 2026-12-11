# Using the calculator

Open tool/weighted-simes.html locally with JavaScript enabled. No network calls are made. The fields initially contain the worked 100-test design of the manuscript. Input probabilities as decimals. A target of 5% is 0.05.

## What can be claimed

Select the score, batch, weight bound and error level before looking at the p-values. Use the full number of candidates as m. Let q′ be the displayed level. Reject the joint null when at least k reports are no greater than q′k/m for some k. This controls the probability of a false alarm when every null is true, averaged over repeated calibration and test samples. It is a guaranteed upper bound over all populations meeting the cap, not an estimate of the error rate in a particular study. Given one particular calibration sample the conditional error can be higher or lower: in the default design a simulation in the manuscript gives a standard deviation of about 0.015 around the 0.05 average.

For a selected set J, the calculator displays the largest of zero and r_k−k+1 across k, where r_k counts selected reports at or below q′k/m. This is a simultaneous lower bound on true discoveries in J. Its complement in J bounds the number of false discoveries. The manuscript's section on subsets chosen after testing gives the oracle conditions, which permit arbitrary selection of J after seeing the data. Selection of the original family or the score by trying different answers would require further justification. The subset guarantee is a statement about simultaneous coverage, separate from control of an expected proportion.

Known raw sampling ratios are required unless a simultaneous multiplicative guarantee is supplied. A relative error ε on all weights multiplies the thresholds by (1−ε)/(1+ε). If that guarantee can fail with probability γ then the error budget is α+γ. For a required total error α₀, enter α₀−γ if positive. The cap B must still bound the true ratio. A sample maximum does not certify it.

## Why the displayed number can differ from the paper

At the default inputs the rounded table gives 0.04984259210985786 before downward rounding. The calculator obtains 0.049842827709 using the finite argument with more terms and a sharper bound. Both permit 0.04984. The specimen failing at 0.049918 supplies an upper limit on any uniformly safe level for this particular design.

The calculator substitutes x=mB/(n+1), Δ≤B−1. For x≤1/2 it evaluates the minimum in the proof of the corollary to the finite-sample theorem on the subset d=0,h,⌊h/2⌋,⌊h/4⌋ through h=min(79,m−2). Restricting the minimum increases the bound. When m≤81 that is every term. For m≥82 and h≥80 take d=⌊h/4⌋. Each factor in the falling factorial is at least 3h/4. A term is at most r^⌊h/4⌋ for r=(α+x/4+(2α+x)/80)/(3/4)=(82α+21x)/60. When r<1, summing by groups of four gives 4r²⁰/(1−r). When r≥1 (and m≥82) the calculator uses the harmonic bound and says so. The correction is evaluated at α so it dominates the correction at a smaller testing level.

The general harmonic alternative is the bound of Hommel (1983) for the global test, which Benjamini and Yekutieli (2001) extended to the false discovery rate under arbitrary dependence. It follows from oracle uniformity. On the kth p-value band a rejected observation contributes at most 1/k to the rejection indicator when split equally among rejections. Each band has probability q/m for each test. Summing gives q H_m, regardless of dependence. After 10,000 terms each doubling block contributes at most one. The smaller valid inflation factor wins. Constant weights and single tests require no inflation adjustment. At large x or α the harmonic bound can be conservative.

Integer arithmetic rounds contributions up in units of 10⁻¹⁵ and the displayed level down in units of 10⁻¹². The subset routine uses that displayed level. For rank i of the selected reports it finds the first threshold k containing the value by integer ceiling division, with k at least one. It takes the maximum of i−k+1 over eligible i and zero. Use exact or upward-rounded reports. The first cutoff shown is rounded down to 27 decimal places.

The JavaScript arithmetic was exercised with Node and stub form fields against exact rational arithmetic (`checks/calculator_test.py`). The page was also loaded in a headless desktop Chrome: it rendered, showed the default level above, and updated the level and the subset result after input events. Other browsers and mobile layouts were not tested.
