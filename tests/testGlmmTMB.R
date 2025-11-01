seed<-as.integer(commandArgs(trailingOnly=T)[1])

library(pbapply)
library(RejoineR)

library(kyotil)
library(glue)
library(glmmTMB) # for fitting weighted lme
# library(WeMix) # for fitting weighted lme, slower than glmmTMB

source("simTPS.R")


out=simTPS(n=5000,dWb=0,dWc=2,
           mu.RE=c(2.55,-1.46),
           Sigma.RE=matrix(c(0.29^2,0,0,0.5475^2),byrow=T,nrow=2),
           sigma2_eps=0.145^2,gammal=c(0,0),gammas=c(0,0),
           lambda0=0.74,
           beta=-1,
           m=400,Tc=1,lambdaC=1,mu_visits=3)

joint_df = out$cohort
joint_df_ph2 = out$ph2
weights = out$weight$weight


#' @keywords internal
prepLongData <- function(long.formula, data, id, time.long) {
  
  long.data <- merge(data$longitudinal, data$baseline, by = id, sort = FALSE)
  long.frame <- model.frame(long.formula, data = long.data)
  long.cov <- model.matrix(long.formula, long.frame)
  long.terms <- terms(long.formula, data = long.data)
  long.names <- colnames(long.cov)
  rll <- !is.na(data$longitudinal[[names(long.frame[1])]])
  longdat <- data.frame(data$longitudinal[[id]][rll],
                        long.frame[, 1],
                        data$longitudinal[[time.long]][rll],
                        long.cov,
                        stringsAsFactors = FALSE)
  names(longdat) <- c(id,
                      names(long.frame)[1],
                      time.long,
                      long.names)
  
  out <- list(longdat = longdat,
              long.data = long.data)
  return(out)
  
}

ldatList <- prepLongData(long.formula, data, id, time.long)
longdat <- ldatList$longdat
long.data <- ldatList$long.data

ldaests <- longst(longdat,
                  long.formula = Z ~ 1 + t,
                  model = "intslope",
                  longdat2 = long.data,
                  wt.sampling.N = weights)



