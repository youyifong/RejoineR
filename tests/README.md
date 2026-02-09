# RejoineR Development


## Setup

```{bash}
ml R/4.4.2-gfbf-2024a
# ml NLopt/2.7.1-GCCcore-13.3.0 # required for glmmTMB to run
# ml ICU/75.1-GCCcore-13.3.0 # only needed for installation
```

To run test code, enter the tests dir in the RejoineR repo. Update the RejoineR package if needed:

```{R}
Sys.setenv(GITHUB_PAT = "xxx")
renv::install("youyifong/RejoineR")
```

Batch run jobs.
```{bash}
bash test_run.sh
```
