# RejoineR Development


## Setup

```{bash}
ml fhR/4.4.1-foss-2023b # this loads additional modules needed for lme4
```

To run test code, enter the tests dir in the RejoineR repo. Update the RejoineR package if needed:

```{R}
Sys.setenv(GITHUB_PAT = "xxx")
renv::install("youyifong/RejoineR")
```

Batch run jobs. (Don't make test_run.sh executable - it messes up git.)
```{bash}
bash test_run.sh
```
