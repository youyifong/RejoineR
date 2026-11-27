# RejoineR

This package is an extension of the original joineR package by Hickey Graeme: https://github.com/graemeleehickey/joineR/ (GPL-3 license). 
This fork is maintained by Youyi Fong and Ying Huang and adds support for two-phase sampling.

What it adds: when the longitudinal marker is measured only in a phase-two sample, such as a
case-control or case-cohort sample from a trial, `joint()` takes the sampling weights
(`wt.sampling`) and maximizes the weighted joint likelihood, and `jointSE()` gives bootstrap
standard errors that account for both sampling phases.

Possible future work, not implemented:

- A three-phase design: a case-control sample with a peak marker measurement, and a further
  subsample with longitudinal measurements.
- A calendar time scale for the Cox model, as in Huang and Follmann (2024). joineR and
  RejoineR use time from randomization.


## Implementation

Sampling weights are used throughout a weighted fit:

- Starting values: a weighted Cox model for the survival submodel and a weighted mixed
  model, fitted with WeMix, for the longitudinal submodel. Without weights the starting
  values come from `coxph` and `lme`, as in joineR.
- EM updates.
- Log-likelihood: the value reported by `joint()` and `summary()` is the weighted
  log-likelihood, in which each participant's contribution is multiplied by its
  weight. Setting every weight to 2 doubles it. The log-likelihood of the separately
  fitted survival model (`sep.loglik`) is exact only when no event times are tied, as
  in joineR.

Two things to know when comparing log-likelihoods across fits:

- Survival covariates are centered at their unweighted mean in the phase-two sample,
  also in a weighted fit. The baseline hazard therefore refers to that mean, not to the
  weighted (cohort) mean. This does not affect the regression estimates.
- In competing-risks models the event term of the log-likelihood, inherited from
  joineR, uses the linear predictors of both causes, so its value depends on where the
  covariates are centered. A weighted fit and an unweighted fit to the same data with
  participants copied according to their weights give the same estimates but
  log-likelihoods that differ by a constant (0.42 out of -1616 in a test on 120
  `epileptic` participants). Single-event models do not have this dependence.


## Notes

### Weighted Cox fits inside the package need `model = TRUE`

`survst()` and `survstCR()` fit a starting-value Cox model with
`coxph(surv.formula, data = survdat2, weights = wt.sampling, ...)` and then call
`survfit()` or `basehaz()` on the fit.

When the `coxph()` call has a `weights` argument, `survfit.coxph()` rebuilds the model
frame to recover the weights (it tests `!is.null(object$call$weights)`). Rebuilding
looks up `survdat2` by name in the environment where the formula was created. The
formula is the user's `surv.formula`, created outside the package, and `survdat2`
exists only inside the function, so the lookup fails with
`object 'survdat2' not found`.

Why the original joineR is not affected: its `coxph()` call has no weights, so
`survfit.coxph()` reuses what is stored in the fit and never rebuilds the frame.
RejoineR always passes weights (all ones when none are supplied), so every
competing-risks fit failed, weighted or not, until `model = TRUE` was added to
`survstCR()` in Nov 2026. `survst()` already had it.

`model = TRUE` stores the model frame in the fit, so nothing is looked up. Keep it on
any weighted `coxph()` call in the package whose fit is passed to `survfit()` or
`basehaz()`. Checked against survival 3.7.0.

### Bootstrap standard errors for two-phase samples: `jointSE(strata = )`

An estimate from a two-phase sample is uncertain for two reasons:

1. Phase one: we enrolled one particular cohort. Another cohort from the same
   population would have a different makeup, e.g. 585 cases instead of 600.
2. Phase two: from that cohort we measured only a subsample.

For a weighted mean, N times the variance splits into two matching pieces. For each
stratum write its share of the cohort as ν, its sampling fraction as p, its
within-stratum variance as V, and the distance of its mean from the overall mean as d.

- Within-stratum piece: sum of ν·V/p. Noise from which subjects were drawn inside
  each stratum.
- Between-stratum piece: sum of ν·d². Noise from the stratum shares being random.

Three ways to bootstrap the phase-two sample, and what each reproduces:

| Bootstrap | Within piece | Between piece |
|---|---|---|
| A: resample all subjects, weights fixed | ν·V/p, correct | ν·d²/p, too big by 1/p |
| B: resample within strata, weights fixed | ν·V/p, correct | 0, missing |
| C: B, plus redraw the cohort stratum totals (what `jointSE()` does) | ν·V/p, correct | ν·d², correct |

A lets the number of sampled subjects per stratum vary, and each subject counts for
1/p people, so the stratum-share noise is inflated. B fixes the stratum sizes and the
weights, so the stratum shares never move. C fixes the phase-two stratum sizes, as the
design does, and puts the stratum-share noise back at the cohort level.

What C does in each bootstrap replicate, with a cohort of 5,000 containing 600 cases,
all cases sampled (weight 1) and 352 controls sampled (weight 12.5):

1. Resample within strata: 600 cases from the 600, 352 controls from the 352.
2. Redraw the cohort stratum totals from a multinomial with 5,000 trials and
   probabilities 600/5,000 and 4,400/5,000, giving e.g. 585 and 4,415. The totals come
   from the sums of the weights within strata.
3. Rescale each stratum's weights to its new total: cases 1 × 585/600, controls
   12.5 × 4,415/4,400. A weight is the number of cohort members a subject stands for,
   so it scales with the stratum total. Then refit.

Simulation, Nov 2026 (ratio of mean bootstrap SE to Monte Carlo SD):

| Design | Estimand | A | B | C |
|---|---|---|---|---|
| Strata on a covariate (x ≤ 0, x > 0), sampling fractions 0.5 and 0.25, N = 3,000 | weighted mean of x | 1.27 | 0.77 | 0.96 |
| Same | weighted mean of y | 1.04 | 0.97 | 0.99 |
| Same | weighted regression slope | 1.04 | 1.04 | 1.04 |
| Case-cohort, all cases plus a 10% subcohort, N = 3,000 | weighted mean of x | 0.96 | 0.96 | 0.96 |
| Same | weighted Cox log hazard ratio | 1.06 | 1.06 | 1.06 |

For the first row the formulas give standard errors of 0.0316 (A), 0.0191 (B) and
0.0240 (C and the truth), against simulated 0.0315, 0.0190, 0.0239 and 0.0248.

The gap matters when the strata differ strongly in what is being estimated and the
sampling fractions are large. In a case-cohort design with a small subcohort the
within piece from the heavily weighted controls dominates and all three agree.

Usage: `jointSE(fit, n.boot = 200, strata = stratum)`, with one stratum value per
subject in the same order as the weights given to `joint()`. `strata` is required
whenever the fit has weights, so C is the only bootstrap `jointSE()` runs on a weighted
fit; A was its behavior before `strata` was added. For a phase-two sample that was not
stratified, give every subject the same stratum value.

Limits:

- The strata must be the actual sampling strata and the weights inverse sampling
  fractions, because the cohort totals are taken from the sums of the weights.
- Weighted fits only.
- The simulations used a weighted mean, a weighted Cox model and a weighted
  regression. The method has not been validated by simulation on the joint model
  itself; on `heart.valve` only the mechanics were checked.