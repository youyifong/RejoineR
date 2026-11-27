#' @keywords internal
survst <- function(survdat, surv.formula, survdat2, wt.sampling) {
  
  survdat2 <- survdat2[order(survdat2[, 2]), ]
  
  # add wt.sampling to survdat2 after sorting. survdat is already sorted
  survdat2$wt.sampling <- wt.sampling
  
  n <- length(survdat[, 2])
  s <- survdat[, 2]
  cen <- survdat[, 3]
  
  # seems to be forcing the first record to an event
  cen[1] <- 1
  survdat[1, 3] <- 1
  survdat2[1, 3] <- 1
  
  # number of covariates
  p2 <- dim(survdat)[2] - 3
  
  surv.start <- survival::coxph(surv.formula, data = survdat2, x = TRUE, weights = wt.sampling, model=TRUE)
  
  surv.start.f <- survival::survfit(surv.start)
  
  # vector of unique event times  
  sf <- surv.start.f$time[surv.start.f$n.event != 0]
  # number of unique event times
  nf <- length(sf)
  # number of events at each unique event time
  nev <- surv.start.f$n.event[surv.start.f$n.event != 0]
  
  # a mapping from observation/time index → preceding event index
  rs <- rep(1:nf, c(diff(match(sf, s)), n + 1 - match(sf, s)[nf]))
  
  if (p2 > 0) {
    haz <- survival::coxph.detail(surv.start)$hazard
  } else {
    haz <- (surv.start.f$n.event) / (surv.start.f$n.risk)
    haz <- haz[surv.start.f$n.event > 0]
  }
  
  # plot(surv.start.f$time[surv.start.f$n.event>0], haz)
  
  b2 <- coef(surv.start)

  # Full log-likelihood from the (weighted) partial log-likelihood, with the
  # baseline hazard at its Breslow estimate. Without tied event times it is
  #   partial loglik + sum(w * cen * log(w)) - sum(w * cen),
  # which reduces to joineR's "loglik - sum(cen)" when all weights are 1.
  ll <- surv.start$loglik + wloglik.const(cen, wt.sampling)
  
  out <- list(
    "b2" = b2,
    "haz" = haz,
    "rs" = rs,
    "sf" = sf,
    "nev" = nev,
    "log.like" = ll)
  
  return(out)
  
}


#' @keywords internal
survstCR <- function(survdat, surv.formula, survdat2, event, wt.sampling) {
  
  survdat2 <- survdat2[order(survdat2[, 2]), ]
  
  # add wt.sampling to survdat2 after sorting
  survdat2$wt.sampling <- wt.sampling
  
  n <- length(survdat[, 2])
  s <- survdat[, 2]
  cen <- survdat[, ifelse(event == 1, 3, 4)]
  #if (cen[1] == 0) {
  #  cen[1] <- 1
  #  survdat[1, ifelse(event == 1, 3, 4)] <- 1
  #  survdat2[1, ifelse(event == 1, 3, 4)] <- 1
  #}
  surv.formula[[2]][[3]] <- as.symbol(paste0("event", event))
  p2 <- dim(survdat)[2] - 4
  if (p2 == 0) {
    surv.start <- survival::coxph(Surv(s, cen) ~ 0, weights = wt.sampling, model = TRUE)
  } else {
    # model = TRUE keeps the model frame, so basehaz() below does not have to
    # look up survdat2 again from outside this function
    surv.start <- survival::coxph(surv.formula, data = survdat2, x = TRUE, weights = wt.sampling, model = TRUE)
  }
  alpha.0 <- survival::basehaz(surv.start, centered = FALSE)
  l <- length(alpha.0[, 2])
  haz <- vector("numeric", l)
  s.dist <- vector("numeric", l)
  haz[1] <- alpha.0[1, 1]
  haz[2:l] <- diff(alpha.0[, 1])
  s.dist <- alpha.0[, 2]
  id.1 <- match(s[1:n], s.dist)
  dummy <- match(s.dist[1:l], s)
  d.dummy <- diff(dummy)
  id.2 <- rep(id.1[dummy[1:(l-1)]], d.dummy[1:(l-1)])
  id.3 <- rep(id.1[dummy[l]], (n - dummy[l] + 1))
  id.4 <- vector("numeric", n)
  id.4 <- c(id.2, id.3)
  id.5 <- c(rep(0, match(1, id.1) - 1), id.4)
  # full log-likelihood from the weighted partial log-likelihood, see survst()
  ll <- surv.start$loglik + wloglik.const(cen, wt.sampling)
  
  out <- list(
    "b2" = coef(surv.start),
    "haz" = haz,
    "id" = data.frame(id.5),
    "s.dist" = data.frame(s.dist),
    "log.like" = ll)
  
  names(out) <- paste0(c("b2", "haz", "id", "s.dist", "log.like"),
                       ifelse(event == 1, ".a", ".b"))
  return(out)

}


# Constant that turns a weighted Cox partial log-likelihood into the full
# log-likelihood with the baseline hazard at its Breslow estimate (no tied
# event times): sum(w * cen * log(w)) - sum(w * cen). With all weights equal
# to 1 this is -sum(cen), as in joineR.
#' @keywords internal
wloglik.const <- function(cen, wt.sampling) {
  wlogw <- ifelse(wt.sampling > 0, wt.sampling * log(wt.sampling), 0)
  sum(cen * wlogw) - sum(cen * wt.sampling)
}
