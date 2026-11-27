#' @keywords internal
#' @importFrom statmod gauss.quad.prob

emUpdate <- function(longdat, survdat, model, ran, lat, sepassoc, wt.sampling,
                   paraests, gpt, max.it, tol, loglik, verbose) 
{

  {
  id <- longdat[, 1]
  # Y is the observed marker, called X in Ying's latex
  Y <- longdat[, 2] # colname Z
  tt <- longdat[, 3]
  # X1 is the design matrix of the marker model: intercept, t, demographical variables
  X1 <- as.matrix(longdat[, 4:dim(longdat)[2]])
  n <- length(survdat[, 2])
  s <- survdat[, 2]
  cen <- survdat[, 3]
  p1 <- dim(longdat)[2] - 3
  p2 <- dim(survdat)[2] - 3
  
  # covariate matrix of hazard model
  X2 <- 0
  if (p2 > 0) {
    X2 <- as.matrix(survdat[, 4:dim(survdat)[2]])
  } else {
    b2x <- matrix(0, n, 1)
  }
  
  b1 <- paraests$b1[, 1]
  
  # V, vcov matrix of random effects, 2x2 for intslope model
  sigma.u <- paraests$sigma.u
  tsigu <- t(sigma.u)
  
  # sigma.z, residual variance of marker model
  sigma.z <- paraests$sigma.z
  
  # hr
  if (loglik) {
    b2 <- paraests$b2[, 1]
  } else {
    b2 <- c(paraests$b2, rep(0, lat))
  }
  
  # baseline hazard function
  haz <- paraests$haz
  # failure times
  sf <- paraests$sf
  # risk set mapping, mapping each observation to the last event interval before or at its time
  rs <- paraests$rs
  # Number of (weighted) events at each failure time
  nev <- paraests$nev
  
  # computes number of measurements per subject
  nn <- diff(match(unique(id), id))
  nn <- c(nn, length(id) - sum(nn))
  
  N <- sum(nn)
  
  wt.sampling.N = rep(wt.sampling, nn)
  wt.sampling.sqrt = sqrt(wt.sampling.N)
  
  # Gaussian quadrature nodes and weights
  g <- statmod::gauss.quad.prob(gpt, "normal", sigma = sqrt(0.5))
  ab <- g$nodes
  w <- g$weights * sqrt(pi)
  gmat <- matrix(0, gpt^ran, ran)   # ran is the number of random effects
  gmat[, 1] <- rep(ab, each = gpt^(ran - 1))
  if (model != "int") {
    gmat[, 2] <- rep(ab, gpt)
    w <- as.vector(w %x% w)
  }
  if (model == "quad") {
    gmat[, 3] <- rep(ab, each = gpt)
    w <- as.vector(w %x% g$weights * sqrt(pi))
  }
  
  # U is n x ran random effect matrix, each row contains theta_i^01
  EU <- matrix(0, n, ran)
  # each row of EUU is: u1^2, u2^2, u1u2
  EUU <- matrix(0, n, sum(1:ran))

  EexpU <- matrix(0, n, length(haz))
  EUexpU <- matrix(0, n, ran)
  EUUexpU <- matrix(0, n, sum(1:ran))
  
  r <- Y - X1 %*% b1
  
  Dtt <- getD(ran, tt) # 2xN matrix, first row is 1, second row is time in the longdat
  Dtt2 <- t(Dtt) # Nx2 matrix, first col is 1, second col is time in the longdat
  if (model != "int") {
    Dttc <- t(getD(sum(1:ran) - ran, tt)) * tt # for intslope, this is same as N x 1 matrix with tt
  }
  
  Ds <- getD(ran, s) # matrix of 2 rows, first row is 1, second row is time in survdat
  Dst <- t(Ds)       # matrix of 2 cols, first col is 1, second col is time in survdat
  Dsf <- getD(ran, sf) # matrix of 2 rows, first row is 1, second row is failure times
  Dsf2 <- Dsf^2
  Dsfc <- t(t(Dsf) * sf) # matrix of 2 rows, first row is failure times, second row is failure times squared
  Dnsf <- matrix(1, ran, length(sf)) # matrix of 2xnf (number of failure times), all 1s
  
  s1 <- rep(1:(ran - 1), (ran - 1):1) # 1
  s2 <- sequence((ran - 1):1) + rep(1:(ran - 1), (ran - 1):1) # 2
  cnn <- c(0, cumsum(nn)) # cumulative number of measurements per subject
  Inn <- diag(max(nn)) # a identity matrix of size max number of measurements per subject
  conv <- FALSE
  if (loglik) {
    l1 <- 0
    l2 <- 0
  }
  }
  
  it=0 # starting value
  if (verbose) {
    # printed with base R, as in joineR: b1, b2, sigma.z, sigma.u
    print(paste("Iter:", it))
    print(as.numeric(c(b1, b2, sigma.z, sigma.u)))
  }
  
  
  # main loop over EM iterations begins here
  for (it in 1:max.it) {
    
    {
    # X2 is covariate of hazard model, which is omitted in Wuflson
    # b2x is linear combination
    # eb2x is exp(b2x)
    if (p2 > 0) {
      b2x <- X2 %*% b2[1:p2]
    }
    eb2x <- exp(b2x)
    
    # sigma.z is residual variance
    sigma.zi <- sigma.z * Inn
    
    # sigma.u is W22, the variance-covariance of intercept and slope random effects
    cov <- sigma.u %*% Dtt
    tcov <- Dtt2 %*% sigma.u
    
    DH <- Dnsf * rep(haz, each = ran) # matrix of 2 x nf, each row is haz
    }
    
    
    #### E-step, one big loop over subjects
    for (i in 1:n) { 
      
      markers_i <- (cnn[i] + 1):cnn[i + 1]
      
      # r is residue of marker model
      rv <- r[markers_i] # k vector, residue for subject i
      ttv <- Dtt2[markers_i, ] # kx2 matrix, first col is 1, second col is marker time
      
      # W = [W11, W12, W21, W22] is the vcov matrix of {Z_i, theta_i}
      W21 <-  cov[, markers_i]
      W12 <- tcov[markers_i, ]
      if (model == "int") {
        W11 <- tcrossprod(ttv, W21) + sigma.zi[1:nn[i], 1:nn[i]]
      } else {
        W11 <- ttv %*% W21 + sigma.zi[1:nn[i], 1:nn[i]]
      }
      # W22 is sigma.u
      
      if (nn[i] == 1) {
        W3 <- W12 / as.vector(W11)
        if (model == "int") {
          cvch <- sqrt((sigma.u - tcrossprod(W21, W3)) * 2)
        } else {
          cvch <- chol((sigma.u - tcrossprod(W21, W3)) * 2)
        }
        cm <- matrix(W3 * rv, gpt^ran, ran, byrow = TRUE)
      } else {
        # W3 = W11^{-1} W12, used in conditional mean and variance 
        W3 <- solve(W11, W12) 
        # cm is conditional mean
        cm <- matrix(rv %*% W3, gpt^ran, ran, byrow = TRUE)
        # cvch is W_Zi, conditional variance square rooted (Cholesky)
        if (model == "int") {
          cvch <- sqrt((sigma.u - W21 %*% W3) * 2)
        } else {
          cvch <- chol((sigma.u - W21 %*% W3) * 2)
        }
      }
      
      # newu is theta' (dim 9x2), the transformed version of theta in Gaussian quadrature
      newu <- gmat %*% cvch + cm
      newu2 <- newu^2
      if (model != "int") {
        newu2 <- cbind(newu2, newu[, s1] * newu[, s2])
      }
      
      # egDUs is the second term in the last equation of Wulfson (b2x is omitted in Wulfson)
      egDUs <- 1
      if (cen[i] == 1) {
        egDUs <- exp(newu %*% (Dst[i, ] * b2[(p2 + 1):(p2 + lat)]) + b2x[i, ]) * haz[rs[i]] 
        # b2[(p2 + 1):(p2 + lat)] is \beta in Wulfson
      }
      
      # exp(\beta (\theta_0' + \theta_1' u))
      egDUsf <- exp(newu %*% (Dsf[, 1:rs[i]] * b2[(p2 + 1):(p2 + lat)])) 
      
      # ess corresponds to the third term in the last equation of Wulfson with b2x added
      ess <- exp(-(eb2x[i, ] * egDUsf) %*% haz[1:rs[i]])
      
      # f is the E_i density with Gaussian quad: f(T,Delta,theta_i|newY,t,\hat{Omiga})      
      f <- egDUs * ess * w
      
      # den is f(T,Delta|newY,t,\hat{Omiga})
      den <- sum(f)
      
      # cond mean of random effects
      EU[i, 1:ran] <- f[, 1] %*% newu / den
      
      # cond mean of random effects squared
      EUU[i, 1:sum(1:ran)] <- f[, 1] %*% newu2 / den
      
      C <- egDUsf[, 1:rs[i]]
      
      EexpU[i, 1:rs[i]] <- f[, 1] %*% C / den
      
      if (model == "int") {
        
        EUexpU[i, 1] <- sum(f[, 1] %*% (newu[, 1] * C) * haz[1:rs[i]]) / den
        EUUexpU[i, 1] <- sum(f[, 1] %*% (newu[, 1]^2 * C) * haz[1:rs[i]]) / den
        
      } else { # model is intslope
        
        EUexpU[i, 1:ran] <- rowSums(crossprod(newu * f[, 1], C) *
                                      Dsf[, 1:rs[i]] * DH[, 1:rs[i]]) / den
        EUUexpU[i, 1:ran] <- rowSums(crossprod(newu2[, 1:ran] * f[, 1], C) *
                                       Dsf2[, 1:rs[i]] * DH[, 1:rs[i]]) / den
        if (model == "intslope") {
          EUUexpU[i, ran + 1] <- 2 * sum(f[, 1] %*% (newu2[, ran + 1] * C) *
                                           haz[1:rs[i]] * sf[1:rs[i]]) / den
        } else {
          EUUexpU[i, (ran + 1):sum(1:ran)] <- 2 *
            rowSums(crossprod(newu2[, (ran + 1):sum(1:ran)] * f[, 1], C) *
                      Dsfc[, 1:rs[i]] * DH[, 1:rs[i]]) / den
        }
      
      }

      # calculate the log-likelihood. Each subject's contribution is
      # multiplied by its sampling weight, giving the weighted log-likelihood
      # that the EM algorithm maximizes
      if (loglik) {
        # l2 is (2.2), the survival time likelihood
        if (den > 0) {
          l2 <- l2 + wt.sampling[i] * log(den)
        }
        # l1 is likelihood of Z_i conditional on \theta_i
        l1 <- l1 - wt.sampling[i] * nn[i] * 0.5 * log(2 * pi) -
          wt.sampling[i] * 0.5 * log(det(W11)) -
          wt.sampling[i] * 0.5 * sum(rv * solve(W11, rv))
      }

    } # end loop over subjects

    
    #### M-step
    
    parac <- (c(
      b1, # marker model coefficient. WT (3.1) (WT stands for Woflson & Tsiatis)
      b2, # hazard model coefficient. Newton Raphson
      sigma.z, # marker model error variance. WT (3.3)
      sigma.u  # random effects variance-covariance matrix. WT (3.2)
    ))
    
    {
    EexpUi <- colSums(t(EexpU) * haz)
    EUmat <- apply(EU, 2, rep, nn)
    EUUmat <- apply(EUU, 2, rep, nn)
    Ut <- rowSums(EUmat * Dtt2) # \theta_{0i} + \theta_{1i} * t_{ij}
    UUt <- rowSums(EUUmat[, 1:ran] * Dtt2^2)
    UUt2 <- 0
    if (model != "int") UUt2 <- rowSums(EUUmat[, (ran + 1):sum(1:ran)] * Dttc)
    }
    
    
    # \hat{b1}
    # this step differs from Wulfson (3.1) because Wulfson has no other covariates
    b1 <- solve(crossprod(wt.sampling.sqrt * X1), crossprod(wt.sampling.sqrt * X1, wt.sampling.sqrt * (Y - Ut)))
    
    # \hat{sigma.z}: noise variance
    r <- Y - X1 %*% b1
    sigma.z <- sum(wt.sampling.N*(r^2 - 2 * r * Ut + UUt + 2 * UUt2)) / sum(wt.sampling.N)
    
    # \hat{sigma.u}: random effects covariance
    diag(sigma.u) <- colSums(EUU * wt.sampling)[1:ran] / sum(wt.sampling)
    if (model != "int") {
      sigma.u[lower.tri(sigma.u)] <- colSums(EUU * wt.sampling)[-(1:ran)] / sum(wt.sampling)
      # copy lower triangle to upper triangle
      sigma.u[upper.tri(sigma.u)] <- t(sigma.u)[upper.tri(sigma.u)]
    }
    
    # \hat{\lambda_0(u)}
    # nev is from survst, and takes wt.sampling into account
    haz <- nev / colSums(EexpU * eb2x[, 1] * wt.sampling)
    
    
    # \hat{b2}
    
    # fd is score 
    fd <- vector("numeric", p2 + ran)
    fd[(p2 + 1):(p2 + ran)] <- colSums(cen * (EU * t(Ds)) * wt.sampling) - 
                               colSums(eb2x[, 1] * EUexpU * wt.sampling)
    
    # sd is information matrix
    sd <- matrix(0, p2 + ran, p2 + ran)
    if (model != "int") {
      inds1 <- (p2 + 1):(p2 + ran)
      inds2 <- upper.tri(sd[(p2 + 1):(p2 + ran), inds1])
      sd[inds1, inds1][inds2] <- -colSums(eb2x[, 1] * 0.5 * EUUexpU * wt.sampling)[(ran + 1):sum(1:ran)]
    }
    
    # further processing if there are covariates
    if (p2 > 0) {
      fd[1:p2] <- c(colSums(((cen * X2) - (X2 * eb2x[, 1] * EexpUi)) * wt.sampling))
      
      sd[(1:p2), (p2 + 1):(p2 + ran)] <- (-t(X2 * wt.sampling)) %*% (eb2x[, 1] * EUexpU)
      sd <- sd + t(sd)
      for (i in 1:p2) {
        for (j in 1:p2) {
          sd[i, j] <- -sum(X2[, i] * X2[, j] * eb2x[, 1] * EexpUi * wt.sampling)
        }
      }
    }
    
    if (model == "int") {
      sd[(p2 + 1), (p2 + 1)] <- -colSums(eb2x[, 1] * EUUexpU * wt.sampling)[1:ran]
    } else {
      diag(sd[(p2 + 1):(p2 + ran), (p2 + 1):(p2 + ran)]) <- -colSums(eb2x[, 1] * EUUexpU * wt.sampling)[1:ran]
    }
    
    # separate association, default is False
    if (!sepassoc) {
      if (model == "int") {
        fd <- fd
        sd <- sd
      } else {
        fd[p2 + 1] <- sum(fd[(p2 + 1):(p2 + ran)])
        fd <- fd[1:(p2 + 1)]
        if (p2 > 1) {
          sd[1:p2, p2 + 1] <- rowSums(sd[(1:p2), (p2 + 1):(p2 + ran)])
        } else {
          sd[1:p2, p2 + 1] <- sum(sd[(1:p2), (p2 + 1):(p2 + ran)])
        }
        sd[p2 + 1, 1:p2] <- sd[1:p2, p2 + 1]
        sd[p2 + 1, p2 + 1] <- sum(sd[(p2 + 1):(p2 + ran), (p2 + 1):(p2 + ran)])
        sd <- sd[1:(p2 + 1), 1:(p2 + 1)]
      }
    }
    b2 <- b2 - solve(sd, fd)
    # myprint(fd)
    # myprint(sd)
    
    if (verbose) {
      print(paste("Iter:", it))
      print(as.numeric(c(b1, b2, sigma.z, sigma.u)))
    }
    
    # stopping criterion, as in joineR: largest absolute change over all parameters
    para <- (c(b1, b2, sigma.z, sigma.u))
    if (max(abs(parac - para)) < tol) {
      conv <- TRUE
      break
    }

  } # EM loop

  if ((conv != TRUE) & !loglik) {
    print("Not converged")
  }

  if (loglik) {
    # the constant is per subject, so it is weighted too (sum of weights = n
    # when there are no sampling weights)
    ll <- l1 + l2 - 0.5 * ran * sum(wt.sampling) * log(pi)
    list("log.like" = ll,
         "longlog.like" = l1,
         "survlog.like" = ll - l1)
  } else {
    list("b1" = data.frame(b1),
         "b2" = data.frame(b2),
         "sigma.z" = sigma.z,
         "sigma.u" = sigma.u,
         "haz" = haz,
         "random" = EU,
         "conv" = conv,
         "iters" = it)
  }

}
