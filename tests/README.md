# RejoineR Development

Testing code is embedded in the tests folder in the R package repo. 


## Run simulations

```On Rhino
ml fhR/4.4.1-foss-2023b     # this loads additional modules needed for lme4
cdf; cd RejoineR/tests
```

Enter RejoineR/tests and update the RejoineR package if needed:
```{R}
Sys.setenv(GITHUB_PAT = "xxx")
renv::install("youyifong/RejoineR")
```

Run sbatch. (Don't make test_run.sh executable - it messes up git.)
```{bash}
rm logs/*.out
bash test_run.sh
```
