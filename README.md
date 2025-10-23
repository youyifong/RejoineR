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