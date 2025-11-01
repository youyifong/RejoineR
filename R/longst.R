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
    
  } else {
    
    f1 = as.formula(
      paste(
        deparse(long.formula),
        "+ (", sub("^~\\s*", "", deparse(rf)), ")"
      )
    )
    m1 <- glmmTMB(f1, family=gaussian, data=data.frame(longdat2))#, weights=wt.sampling.N)

    getVarCov_glmmTMB <- function(model, group = NULL) {
      vc <- VarCorr(model)$cond
      if (!is.null(group)) {
        return(as.matrix(vc[[group]]))
      }
      lapply(vc, as.matrix)
    }
    
    
    
    
    # # pseudo likelihood method to trick it into using weights
    # wt.sampling.sqrt = sqrt(wt.sampling.N)
    # # add weights to both sides of the equation
    # for (v in all.vars(long.formula)) {
    #   longdat2[[v]] <- longdat2[[v]] * wt.sampling.sqrt
    # }
    # long.start <- nlme::lme(long.formula,
    #                         random = rf,
    #                         method = "ML", 
    #                         data = data.frame(longdat2),
    #                         na.action = na.omit,
    #                         control = nlme::lmeControl(maxIter = 1000, 
    #                                                    msMaxIter = 1000,
    #                                                    opt = "optim",
    #                                                    tolerance = 1e-05,
    #                                                    msTol = 1e-06))
  }
  
  
  q <- dim(vcov(m1)$cond)[1]
  sigma.u <- getVarCov_glmmTMB(m1, 1)
  rownames(sigma.u) <- paste("U_", 0:(q - 1), sep = "")
  colnames(sigma.u) <- paste("U_", 0:(q - 1), sep = "")
  if (model == "intslope") {
    corr <- attr(VarCorr(m1)$cond[[1]], "correlation")[1,2]
  } else if (model == "int") {
    corr <- NA
  } else if (model == "quad") {
    stop("Not implemented yet")
    corr <- attr(VarCorr(m1)$cond[[1]], "correlation")[1,2]
  }
  sigma.z <- sigma(m1)^2
  ll <- as.numeric(logLik(m1))
  b1 <- fixef(m1)$cond

  # q <- dim(nlme::VarCorr(long.start))[1] - 1
  # sigma.u <- as.matrix(nlme::getVarCov(long.start))
  # rownames(sigma.u) <- paste("U_", 0:(q - 1), sep = "")
  # colnames(sigma.u) <- paste("U_", 0:(q - 1), sep = "")
  # if (model == "intslope") {
  #   corr <- as.numeric(nlme::VarCorr(long.start)[2, 3])
  # } else if (model == "int") {
  #   corr <- NA
  # } else if (model == "quad") {
  #   corr <- as.numeric(nlme::VarCorr(long.start)[2:3, 3])
  # }
  # sigma.z <- long.start$sigma^2
  # ll <- long.start$logLik
  # b1 <- nlme::fixef(long.start)
  
  list("b1" = data.frame(b1),
       "sigma.z" = sigma.z, # variance, not SD
       "sigma.u" = sigma.u,
       "corr" = corr,
       "log.like" = ll)
  
}
