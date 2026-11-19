# RejoineR

This package is an extension of the original joineR package by Hickey Graeme: https://github.com/graemeleehickey/joineR/ (GPL-3 license). 
This fork is maintained by Youyi Fong and Ying Huang and adds support for two-phase sampling and calendar time.

Some extensions:

1) Suppose we have a case/control data from the trial and people in the case/control set have longitudinal marker measure, how to maximize a joint likelihood based on the longitudinal data if we know weights for cases and controls 

Further (TBD), we might have a case/control sample with peak, and then a further subsample with longitudinal measure

2) joineR uses time from randomization as scale for Cox model. Can we do extension to allow calendar time scale (as in Huang and Follmann 2024)


## Implementation

Currently weights are used when computing Cox model init but not longitudinal model init.

Checklist:
- need to fix loglik calculation with wts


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