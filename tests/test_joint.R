library(kyotil)
library(glue)

library(argparse)
parser <- ArgumentParser()
parser$add_argument("--seed", type="integer", required=TRUE, help="rng seed")
parser$add_argument("--sepassoc", action="store_true", default=FALSE, help="separate association")
parser$add_argument("--cohort", action="store_true", default=FALSE, help="fit ph1 data")
args <- parser$parse_args()
# args <- parser$parse_args(c("--seed", "1", "--cohort")) # testing

set.seed(args$seed)

save_dir = glue("output/test_joint{ifelse(args$cohort, '_ph1', '')}{ifelse(args$sepassoc, '_sep', '')}")
myprint(save_dir)
dir.create(save_dir, showWarnings = FALSE, recursive=TRUE)

# library(glmmTMB) # for fitting weighted lme
library(WeMix) # for fitting weighted lme, slower than glmmTMB
library(pbapply)

library(RejoineR)
source("../R/joint.R")
source("../R/prepLongData.R")
source("../R/prepSurvData.R")
source("../R/longst.R")
source("../R/survst.R")
source("../R/utils.R")
source("../R/emUpdate.R")

source("simTPS.R")

out=simTPS(n=5000,dWb=0,dWc=2,
           mu.RE=c(2.55,-1.46),
           beta=-1,
           gammal=c(0,0),gammas=c(0,0), # additional covariates in long and surv models, respectively
           sigma2_eps=0.145^2,
           Sigma.RE=matrix(c(0.29^2,0,0,0.5475^2),byrow=T,nrow=2),
           lambda0=0.74,
           m=400,Tc=1,lambdaC=1,mu_visits=3, seed=args$seed
           ,fixm=F # same number of markers observations for each subject
           )

joint_df = out$cohort
joint_df_ph2 = out$ph2
weights = out$data.weight$weight

if (args$cohort) {
  data=joint_df
  wt.sampling = NULL
} else {
  data = joint_df_ph2
  wt.sampling = weights
}

fit.ph2.wt = joint(
  data = data,
  wt.sampling = wt.sampling,
  long.formula = Z ~ 1 + t,
  surv.formula = Surv(U, delta) ~ 1,
  model = "intslope",
  tol=1e-3,
  sepassoc=args$sepassoc,
  verbose=T)

param = c(   unlist(fit.ph2.wt$coefficients$fixed), 
             unlist(fit.ph2.wt$coefficients$latent), 
          sigma.z = fit.ph2.wt$sigma.z, 
          sigma.u = fit.ph2.wt$sigma.u)

save(param, file=glue("{save_dir}/seed{args$seed}.RData"))


# analyze simulation results
if(F) 
{
  # load .Rdata files from the output folder and combine into a single vector
  library(kyotil)
  
  load_simulation_results <- function(output_folder) {
    # List all .Rdata files in the output folder
    rdata_files <- list.files(output_folder, pattern = "^seed.*\\.RData$", full.names = TRUE)
    
    # Loop through each file and load the data
    sapply (rdata_files, function(file) {
      load(file)  # This will load the data into the environment
      # Assuming each .Rdata file contains a variable named 'result'
      param
    })
  }
  
  res=load_simulation_results("output/test_joint_ph1_sep")
  str(res)
  
  gt=c(2.55,-1.46,        -1, -1,    0.145^2,          0.29^2,0,0,0.5475^2) # sepasso
  est=rowMeans(res); est
  print(formatDouble (cbind(gt, est, rel.bias=(est-gt)/abs(gt)), digits=3))
  
  # apply(res, 1, sd)
  # apply(res, 1, quantile, c(0.025,0.975))
}
