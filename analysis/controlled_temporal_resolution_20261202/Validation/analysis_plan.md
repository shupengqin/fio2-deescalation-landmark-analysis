# Controlled temporal-resolution experiment

Plan recorded 2026-12-02 before running new analyses. This is a post hoc extension, not a preregistration.

## Purpose and scope
Separate loss of observations from changes to the summary operator. No mortality models, informative-recording simulations, or rule optimization are added.

## Inputs and cleaning
Use the previously decoded SICdb minute arrays, with zero-coded absent values and out-of-range values removed exactly as in the existing audit. Exclude previously flagged source rows. Preserve all original data. Candidate-universe analyses are conditional on the existing 185,612 adult, support-documented candidate hours (ICU hours 2 to <168 and valid source-hour FiO2); they are not a new census of all SICdb admissions. Main fixed-population analyses use original selected cases with >=48 observed FiO2 minutes in each baseline/exposure hour and >=288 saturation minutes over the six-hour outcome window. Also report the unrestricted original cohort for sensitivity.

## Two controlled experiments
1. **Thinning**: retain minute positions p, p+k, ... within each fixed source hour, k=1,5,15,30,60 and every p=0,...,k-1. Summarize retained FiO2 and saturation separately by mean, median or last valid value. Do not interpolate or carry values forward. This preserves hourly boundaries and distinguishes summary operators at a common observation schedule.
2. **Trailing aggregation**: keep decision boundaries fixed; replace each hour's endpoint value by the mean, median or last valid value over the k-minute trailing block ending p minutes before the hour ends. Blocks can extend into the preceding hour, never into the future. Require >=80% observed minutes in each block. Exposure compares adjacent hourly endpoint summaries. For hypoxemia, aggregate complete k-minute non-overlapping blocks inside the fixed six-hour follow-up window, starting at p; discard partial edge blocks. Require >=80% observed minutes per block. No preceding classification values enter follow-up outcomes.

All offsets are enumerated; they are not independent patients or repeated Monte Carlo simulations. Thinning uses any available retained sample and reports missing summaries explicitly. Trailing aggregation uses a stricter block coverage rule; comparisons across experiments must acknowledge this difference.

## Reference, outcomes and selection
At k=1, thinning references are operator-specific full-minute hourly summaries; trailing aggregation references use the exact last minute of each hour. These are operational references, not clinical gold standards. Four exposure categories: reduction <=-10 percentage points; stable [-5,+5]; other; unavailable. Report agreement, reduction retention, missing classifications and full transition counts. For outcome, report six-hour prevalence of any available summary <88% and <90%, paired differences and valid denominators. A sparse low reading does not establish a sustained episode.

Reapply eligibility (summary FiO2>=40%, saturation>=96%), original landmark survival, and first classifiable candidate per case, before retaining reduction/stable. Do not substitute later binary opportunities. Report candidate flow, cohort size, patient count, reduction share, age, starting FiO2, ICU hour, overlap with corresponding k=1 cohort and selected-hour displacement. Compare operator-specific references to avoid confounding operator differences with frequency.

## Uncertainty and presentation
For each case and resolution, average its estimable paired indicator or difference over all offsets, with each case weighted equally. Report phase-level denominators separately; do not code missing phases as disagreement or event absence. Use 1,000 patient-cluster percentile bootstrap resamples of these case-level phase averages (seed 20261202), reusing draws across specifications. Intervals condition on observed trajectories and coverage selection. Report min/max across offsets separately as phase variation, not confidence intervals. No p values or treatment-effect claims. No choice of a favorable phase or operator.

## Integrity checks
Reproduce the original 2,462-case/501-reduction cohort and 237/494 last-valid class retention. Verify k=1 self-agreement, finite denominator handling, no future observations, patient clustering, original-file hashes, and source-to-figure traceability. Retain restricted patient-level intermediates locally and share only aggregate results and code.
