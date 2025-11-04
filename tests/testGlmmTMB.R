args <- commandArgs(trailingOnly = TRUE)
print(args)
i=as.integer(args[1])

set.seed(i)

dir.create("output", showWarnings = FALSE, recursive=TRUE)

library(kyotil)
library(glue)
library(glmmTMB) # for fitting weighted lme
library(WeMix) # for fitting weighted lme, slower than glmmTMB

library(pbapply)
library(RejoineR)
source("simTPS.R")


out=simTPS(n=5000,dWb=0,dWc=2,
           mu.RE=c(2.55,-1.46),
           Sigma.RE=matrix(c(0.29^2,0,0,0.5475^2),byrow=T,nrow=2),
           sigma2_eps=0.145^2,gammal=c(0,0),gammas=c(0,0),
           lambda0=0.74,
           beta=-1,
           m=400,Tc=1,lambdaC=1,mu_visits=3, seed=i)

joint_df = out$cohort
joint_df_ph2 = out$ph2
weights = out$data.weight$weight

longid <- joint_df_ph2$longitudinal$ID
nn <- diff(match(unique(longid), longid))
nn[length(nn) + 1] <- length(longid) - sum(nn)
wt.sampling.N = rep(weights, nn)

# WeMix slower
joint_df_ph2$longitudinal$W1 = 1
joint_df_ph2$longitudinal$W2 = wt.sampling.N


m3 <- mix(Z ~ 1 + t + (t | ID), data=joint_df_ph2$longitudinal, weights=c("W1", "W2"),cWeights=T)
b1 = m3$coef


# m1 <- glmmTMB(Z ~ 1 + t + (t | ID), family=gaussian, data=joint_df_ph2$longitudinal, 
#               weights=wt.sampling.N)
# b1 = fixef(m1)$cond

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

#' @keywords internal
prepSurvData <- function(surv.formula, data, id, time.long) {
  
  # Test for compRisk
  event <- data$survival[, as.character(surv.formula[[2]][[3]])]
  ctest <- length(unique(event))
  if (ctest > 3) {
    stop("More than 3 event types detected; joineR can only model 2 competing risks")
  } else if (ctest == 3) {
    compRisk <- TRUE
    message("Competing risks detected")
  } else if (ctest == 2 | ctest == 1) {
    compRisk <- FALSE
  }
  
  if (!compRisk) {
    # single event time
    surv.frame <- model.frame(surv.formula,
                              data = cbind(data$survival, data$baseline))
    srv <- model.extract(surv.frame, "response")
    surv.terms <- terms(surv.formula,
                        data = cbind(data$survival, data$baseline))
    attr(surv.terms, "intercept") <- 1
    surv.cov <- model.matrix(surv.terms,
                             data = cbind(data$survival, data$baseline))
    surv.cov <- surv.cov[, -1, drop = FALSE]
    rss <- as.integer(row.names(surv.cov))
    survdat <- data.frame(data$survival[[id]][rss],
                          srv[rss, 1],
                          srv[rss, 2],
                          surv.cov[rss, ],
                          stringsAsFactors = FALSE)
    survdat <- as.data.frame(survdat)
    names(survdat) <- c(id,
                        surv.formula[2][[1]][[2]],
                        surv.formula[2][[1]][[3]],
                        colnames(surv.cov))
    p2 <- dim(survdat)[2] - 3
    if (p2 > 0) {
      survdat[, 4:dim(survdat)[2]] <- scale(survdat[, 4:dim(survdat)[2]],
                                            scale = FALSE)
    }
    survdat2 <- data.frame(data$survival[[id]][rss],
                           srv[rss, 1],
                           srv[rss, 2],
                           surv.frame[, -1],
                           stringsAsFactors = FALSE)
    names(survdat2) <- c(id,
                         surv.formula[2][[1]][[2]],
                         surv.formula[2][[1]][[3]],
                         attr(surv.terms, "term.labels"))
  } else {
    # competing risks
    event <- data$survival[, as.character(surv.formula[[2]][[3]])]
    if (!all(unique(event) %in% 0:2)) {
      stop("Competing risks data must be coded as 0 (censored), 1 and 2 (causes)")
    }
    surv.formula1 <- surv.formula
    surv.formula1[[2]][[3]] <- as.symbol("event1")
    event1 <- as.numeric(event == 1)
    event2 <- as.numeric(event == 2)
    survdat <- cbind(
      data$survival[, c(id, as.character(surv.formula[[2]][[2]])), ],
      event1,
      event2)
    surv.terms <- terms(surv.formula1,
                        data = cbind(survdat, data$baseline))
    attr(surv.terms, "intercept") <- 1
    surv.frame <- model.frame(surv.formula1,
                              data = cbind(survdat, data$baseline))
    surv.cov <- model.matrix(surv.terms,
                             data = cbind(survdat, data$baseline))
    surv.cov <- as.data.frame(surv.cov[, -1, drop = FALSE])
    rss <- as.integer(row.names(surv.cov))
    survdat <- survdat[rss, ]
    survdat2 <- survdat
    survdat <- cbind(survdat, surv.cov[rss, ])
    p2 <- dim(survdat)[2] - 4
    if (p2 > 0) {
      survdat[, 5:dim(survdat)[2]] <- scale(survdat[, 5:dim(survdat)[2]],
                                            scale = FALSE)
    }
    survdat2 <- cbind(survdat2, surv.frame[rss, ])
    #if (p2 > 0) {
    #  names(survdat2)[(ncol(survdat) + 1):ncol(survdat2)] <- attr(surv.terms, "term.labels")
    #}
  }  
  
  out <- list(p2 = p2,
              survdat = survdat,
              survdat2 = survdat2,
              compRisk = compRisk)
  
  return(out)
  
}

#' @keywords internal
#' @import nlme
longst <- function(longdat, long.formula, model, longdat2, wt.sampling.N=NULL) {
  # longdat is only used to extract column names to make formula fo random effect
  
  if (model == "int") {
    rf <- as.formula(
      paste("~1", colnames(longdat)[1], sep = "|"))
  } else if (model == "intslope") {
    rf <- as.formula(
      paste(paste0("~", colnames(longdat)[3]), colnames(longdat)[1], sep = "|"))
  } else {
    tsq <- paste0(paste0("I(", paste(colnames(longdat)[3], "^2", sep = "")), ")")
    rf <- as.formula(
      paste(paste0("~", paste(colnames(longdat)[3], tsq, sep = "+")),
            colnames(longdat)[1], sep = "|"))
  }
  
  if (is.null(wt.sampling.N)) {
    long.start <- nlme::lme(long.formula,
                            random = rf,
                            method = "ML", 
                            data = data.frame(longdat2),
                            na.action = na.omit,
                            control = nlme::lmeControl(maxIter = 1000, 
                                                       msMaxIter = 1000,
                                                       opt = "optim",
                                                       tolerance = 1e-05,
                                                       msTol = 1e-06))
    
    q <- dim(nlme::VarCorr(long.start))[1] - 1
    sigma.u <- as.matrix(nlme::getVarCov(long.start))
    rownames(sigma.u) <- paste("U_", 0:(q - 1), sep = "")
    colnames(sigma.u) <- paste("U_", 0:(q - 1), sep = "")
    if (model == "intslope") {
      corr <- as.numeric(nlme::VarCorr(long.start)[2, 3])
    } else if (model == "int") {
      corr <- NA
    } else if (model == "quad") {
      corr <- as.numeric(nlme::VarCorr(long.start)[2:3, 3])
    }
    sigma.z <- long.start$sigma^2
    ll <- long.start$logLik
    b1 <- nlme::fixef(long.start)
    
  } else {
    
    f1 = as.formula(paste(deparse(long.formula), "+ (", sub("^~\\s*", "", deparse(rf)), ")"))

    # WeMix slower
    joint_df_ph2$longitudinal$W1 = wt.sampling.N
    joint_df_ph2$longitudinal$W2 = 1
    m3 <- mix(f1, data=joint_df_ph2$longitudinal, weights=c("W1", "W2"))
    b1 <- m3$coef

  
  #   m1 <- glmmTMB(f1, family=gaussian, data=data.frame(longdat2), weights=wt.sampling.N)
  #   
  #   getVarCov_glmmTMB <- function(model, group = NULL) {
  #     vc <- VarCorr(model)$cond
  #     if (!is.null(group)) {
  #       return(as.matrix(vc[[group]]))
  #     }
  #     lapply(vc, as.matrix)
  #   }
  #   
  #   q <- dim(vcov(m1)$cond)[1]
  #   sigma.u <- getVarCov_glmmTMB(m1, 1)
  #   rownames(sigma.u) <- paste("U_", 0:(q - 1), sep = "")
  #   colnames(sigma.u) <- paste("U_", 0:(q - 1), sep = "")
  #   if (model == "intslope") {
  #     corr <- attr(VarCorr(m1)$cond[[1]], "correlation")[1,2]
  #   } else if (model == "int") {
  #     corr <- NA
  #   } else if (model == "quad") {
  #     stop("Not implemented yet")
  #     corr <- attr(VarCorr(m1)$cond[[1]], "correlation")[1,2]
  #   }
  #   sigma.z <- sigma(m1)^2
  #   ll <- as.numeric(logLik(m1))
  #   b1 <- fixef(m1)$cond

  }
  
  list("b1" = data.frame(b1),
       "sigma.z" = sigma.z, # variance, not SD
       "sigma.u" = sigma.u,
       "corr" = corr,
       "log.like" = ll)
  
}

# long.formula = Z ~ 1 + t
# surv.formula = Surv(U, delta) ~ 1
# data=joint_df_ph2
# id=joint_df_ph2$subj.col
# time.long=joint_df_ph2$time.col
# 
# 
# {  
#   # Longitudinal data
#   ldatList <- prepLongData(long.formula, data, id, time.long)
#   longdat <- ldatList$longdat
#   long.data <- ldatList$long.data
#   
#   # Survival data
#   sdatList <- prepSurvData(surv.formula, data, id, time.long)
#   survdat <- sdatList$survdat
#   survdat2 <- sdatList$survdat2
#   p2 <- sdatList$p2
#   compRisk <- sdatList$compRisk
#   
#   # Sort the data
#   sort.dat <- function(longdat, survdat) {
#     longid <- longdat[, 1]
#     nn <- diff(match(unique(longid), longid))
#     nn[length(nn) + 1] <- length(longid) - sum(nn)
#     svec <- rep(survdat[, 2], nn)
#     sort.long <- longdat[order(svec), ]
#     os <- order(survdat[, 2])
#     sort.surv <- survdat[os, ]
#     list(long.s = data.frame(sort.long),
#          surv.s = data.frame(sort.surv),
#          nn = nn)
#   }
#   sort <- sort.dat(longdat, survdat)
#   longdat <- sort$long.s
#   survdat <- sort$surv.s
#   nn <- sort$nn
# }
# 
# wt.sampling.N = rep(weights, nn)
# 
# ldaests <- longst(longdat,
#                   long.formula,
#                   model = "intslope",
#                   longdat2 = long.data,
#                   wt.sampling.N = wt.sampling.N)
# 
# 
# b1 <- ldaests$b1[, 1]

save(b1, file=glue("output/testGlmmTMB_seed{i}.RData"))



if(F) 
{
  # load .Rdata files from the output folder and combine into a single vector
  load_simulation_results <- function(output_folder="output") {
    # List all .Rdata files in the output folder
    rdata_files <- list.files(output_folder, pattern = "\\.RData$", full.names = TRUE)
    
    # Loop through each file and load the data
    sapply (rdata_files, function(file) {
      load(file)  # This will load the data into the environment
      # Assuming each .Rdata file contains a variable named 'result'
      b1
    })
  }
  
  res=load_simulation_results()
  str(res)
  
  # compare with 2.55,-1.46
  rowMeans(res)
  apply(res, 1, sd)
  apply(res, 1, quantile, c(0.025,0.975))
}
