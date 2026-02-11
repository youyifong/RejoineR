args <- commandArgs(trailingOnly = TRUE)
print(args)
if(length(args)==0) i=1 else i=as.integer(args[1])

set.seed(i)

dir.create("output/test_joint", showWarnings = FALSE, recursive=TRUE)

library(kyotil)
library(glue)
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
           gammal=c(0,0),gammas=c(0,0), # additional covariates in longi and surv models, respectively
           sigma2_eps=0.145^2,
           Sigma.RE=matrix(c(0.29^2,0,0,0.5475^2),byrow=T,nrow=2),
           lambda0=0.74,
           m=400,Tc=1,lambdaC=1,mu_visits=3, seed=i
           ,fixm=T # same number of markers observations for each subject
           )

joint_df = out$cohort
joint_df_ph2 = out$ph2
weights = out$data.weight$weight

fit.ph2.wt = joint(
  data = joint_df_ph2,
  long.formula = Z ~ 1 + t,
  surv.formula = Surv(U, delta) ~ 1,
  model = "intslope",
  # wt.sampling = weights,
  tol=1e-3,
  verbose=T)

param = c(unlist(fit.ph2.wt$coefficients$fixed), 
          unlist(fit.ph2.wt$coefficients$latent), 
          sigma.z = fit.ph2.wt$sigma.z, 
          sigma.u = fit.ph2.wt$sigma.u)

save(param, file=glue("output/test_joint/seed{i}.RData"))


# analyze simulation results
if(F) 
{
  # load .Rdata files from the output folder and combine into a single vector
  load_simulation_results <- function(output_folder="output/test_joint") {
    # List all .Rdata files in the output folder
    rdata_files <- list.files(output_folder, pattern = "^seed.*\\.RData$", full.names = TRUE)
    
    # Loop through each file and load the data
    sapply (rdata_files, function(file) {
      load(file)  # This will load the data into the environment
      # Assuming each .Rdata file contains a variable named 'result'
      param
    })
  }
  
  res=load_simulation_results()
  str(res)
  
  gt=c(2.55,-1.46, -1, 0.145^2, 0.29^2,0,0,0.5475^2)
  est=rowMeans(res)
  print(formatDouble (cbind(gt, est, rel.bias=(est-gt)/abs(gt)), digits=3))
  
  # apply(res, 1, sd)
  # apply(res, 1, quantile, c(0.025,0.975))
}
