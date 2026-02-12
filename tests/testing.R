# working dir is the folder containing this file
{
library(pbapply)

library(kyotil)
library(glue)
# library(glmmTMB) # for fitting weighted lme
library(WeMix) # for fitting weighted lme, slower than glmmTMB

source("simTPS.R")
}

library(RejoineR)


seed=2
out=simTPS(n=5000,dWb=0,dWc=2,
           mu.RE=c(2.55,-1.46),
           beta=-1,
           gammal=c(0,0),gammas=c(0,0),
           sigma2_eps=0.145^2, # 0.0210
           Sigma.RE=matrix(c(0.29^2,0,0,0.5475^2), # 0.0841 0.300
                           byrow=T,nrow=2),
           lambda0=0.74,
           m=400,Tc=1,lambdaC=1,mu_visits=3, seed=seed
           ,fixm=F)

joint_df = out$cohort
joint_df_ph2 = out$ph2
weights = out$data.weight$weight

# mytable(joint_df_ph2$survival$delta, weights)

# code from joint.R before calling emUpdate.R
{

{
  source("../R/joint.R")
  source("../R/prepLongData.R")
  source("../R/prepSurvData.R")
  source("../R/longst.R")
  source("../R/survst.R")
  source("../R/utils.R")
  source("../R/emUpdate.R")
  
  gpt <- 3
  lgpt <- 10
  max.it <- 200
  tol <- 0.001
  loglik=F
  verbose=T
  
  sepassoc=T
  data = joint_df_ph2
  wt.sampling = weights
  
  long.formula = Z ~ 1 + t + X1 # marker model
  surv.formula = Surv(U, delta) ~ 1 
  model = "intslope"
}


{
  id <- data$subj.col
  time.long <- data$time.col
  
  #**********************************************************
  # Control parameters
  #**********************************************************
  
  if (missing(gpt)) {
    gpt <- 3
  }
  if (missing(lgpt)) {
    lgpt <- 10
  }
  if (missing(max.it)) {
    max.it <- 200
  }
  if (missing(tol)) {
    tol <- 0.001
  }
  
  Call <- match.call()
  
  if (any(sapply(data$baseline, "class") == "factor")) {
    data$baseline <- droplevels(data$baseline)
  }
}

# Data
{
  # Longitudinal data
  ldatList <- prepLongData(long.formula, data, id, time.long)
  longdat <- ldatList$longdat
  long.data <- ldatList$long.data
  
  # Survival data
  sdatList <- prepSurvData(surv.formula, data, id, time.long)
  survdat <- sdatList$survdat
  survdat2 <- sdatList$survdat2
  p2 <- sdatList$p2
  compRisk <- sdatList$compRisk
  
  # weights
  if (is.null(wt.sampling)) { 
    wt.sampling <- rep(1, nrow(survdat))
  } 
  
  # Sort the data
  sort.dat <- function(longdat, survdat) {
    # 1. Identify IDs and Observation Counts
    longid <- longdat[, 1]
    nn <- diff(match(unique(longid), longid))
    nn[length(nn) + 1] <- length(longid) - sum(nn)
    
    # 2. Map Survival Times to Longitudinal Rows
    svec <- rep(survdat[, 2], nn)
    
    # 3. Sorting all three Datasets
    sort.long <- longdat[order(svec), ]
    os <- order(survdat[, 2])
    sort.surv <- survdat[os, ]
    sort.wt = wt.sampling[os]
    
    # 4. Return Values
    list(long.s = data.frame(sort.long),
         surv.s = data.frame(sort.surv),
         wt.sampling = sort.wt,
         nn = nn)
  }
  
  sort <- sort.dat(longdat, survdat, wt.sampling)
  longdat <- sort$long.s
  survdat <- sort$surv.s
  wt.sampling = sort$wt.sampling
  nn <- sort$nn
  wt.sampling.N = rep(wt.sampling, nn)
  
}

# Model structure
{
  if ((model == "int" || model == "quad") && compRisk) {
    warning("Competing risks models are only fitted with model = 'intslope'")
    model <- "intslope"
  }
  if (model != "intslope" && model != "int" && model != "quad") {
    stop(paste("Unknown model:", model))
  }
  ran <- 2
  if (model == "int") {
    ran <- 1
  }
  if (model == "quad") {
    ran <- 3
  }
  lat <- ran
  if (sepassoc && compRisk) {
    warning("Competing risks models are only fitted with sepassoc = FALSE")
    sepassoc <- FALSE
  }
  if (!sepassoc) {
    lat <- 1
  }
}

# Inits

# Longitudinal submodel
ldaests <- longst(longdat,
                  long.formula,
                  model,
                  longdat2 = long.data,
                  wt.sampling.N)

survests <- survst(survdat,
                   surv.formula,
                   survdat2, wt.sampling)

paraests <- c(ldaests, survests)

# single event time
sep.ll <- ldaests$log.like + survests$log.like[2]
sep.loglik <- list(seplhood = sep.ll,
                   sepy = ldaests$log.like,
                   sepn = survests$log.like[2])    

loglik = FALSE

}
# ready to step into emUpdate.R


# fit cohort data
fit = joint(
  data = joint_df,
  long.formula = Z ~ 1 + t,
  surv.formula = Surv(U, delta) ~ 1,
  model = "intslope",
  sepassoc = T,
  verbose=T)

# fit ph2 data with sampling weights 
fit.ph2.wt = joint(
  data = joint_df_ph2,
  long.formula = Z ~ 1 + t,
  surv.formula = Surv(U, delta) ~ 1,
  model = "intslope",
  wt.sampling = weights,
  tol=1e-4,
  sepassoc = T,
  verbose=T)

# fit ph2 data with weights 1
fit.ph2.no.wt = joint(
  data = joint_df_ph2,
  long.formula = Z ~ 1 + t,
  surv.formula = Surv(U, delta) ~ 1,
  model = "intslope",
  verbose=T)

summary(fit)
summary(fit.ph2.no.wt)
summary(fit.ph2.wt)

{
  fit$convergence
  fit$coefficients$fixed$longitudinal; mu.RE
  fit$coefficients$fixed$survival; gamma
  fit$coefficients$latent; beta
  fit$sigma.u; Sigma.RE
  fit$sigma.z; sigma2_eps # <- Don't know why they call it "sigma.z", rather than "sigma2.z"
}




