source(file="YingFunctionCall.R")
library(kyotil)
library(glue)
library(glmmTMB) # for fitting weighted lme
# library(WeMix) # for fitting weighted lme, slower than glmmTMB

seed<-as.integer(commandArgs(trailingOnly=T)[1])
# seed=1

# ----------------------------------------------------------------------------
# Simulate Data under a Joint Model
# ----------------------------------------------------------------------------

#rm(list = ls())
#set.seed(436547)

library(pbapply)
library(RejoineR)


#dat=simjoint(n=1000,ntms=3,b1=c(1,0,0,1),b2=c(0,0),theta1=0,gamma=1)
{
# Sample Size
n = 1000

# Time-varying covariate effect on hazard
beta = 1

# Baseline covariate effects on hazard
#gamma = c(0.2, 0.3)
gamma = c(0,0)

# Baseline hazard
#lambda0 = 1
lambda0= exp(-3)

# Censoring parameter
lambdaC = exp(-3)

# Mean and Covariance matrix for random effect
mu.RE = c(1, 1) # <- fixed effects in linear mixed model
Sigma.RE = matrix(c(1,0,0,1), nrow = 2, ncol = 2)

# Specify the measurement error variance
sigma2_eps = 0.01

# Specify the mean number of observations for each subject: m_i
mu_visits = 3
}


# ---------------------------------------------------------------------------
#           TABLE OF CONTENTS
#
# (0) Define Functions
#
#   (0.1) Time to Event Function
#
#   (0.2) Longitudinal Covariate
#
# (1) Generate Data
#
# (2) Fit Joint Model
# ---------------------------------------------------------------------------


# ---------------------------------------------------------------------------
# (0.1) Time to Event Function
# ---------------------------------------------------------------------------

# Generate event times under the hazard function
# lambda(t; Z(t), X) = lambda_0 exp(beta * (alpha_{i0} + alpha_{i1} t) + gamma*X)

# ------
# INPUT:
#
# lambda0: Baseline hazard rate (Scalar)
# beta: Effect of time-varying covariate on hazard (Scalar)
# X: Baseline covariates (Vector)
# Z.RE: Random effects (Vector)
# gamma: Effect of baseline covariates on hazard (Vector)
# Delta.t = 0.01: Time increment (Scalar)
#
# ------
# OUTPUT:
# T_i: Event Time (Scalar)


### 2a change max.t to 1000
Time_to_Event_func = function(lambda0,
                              beta,
                              X,
                              Z.RE,
                              gamma,
                              Delta.t = 0.01,
                              max.t = 1000){
  time = Delta.t # Initialize event time
  
  # Compute the hazard that remains constant over time.
  haz1 = lambda0 * exp(as.numeric(X %*% gamma))
  
  repeat{
    
    # Compute the time-varying covariate
    Z.t = Z.RE[1] + Z.RE[2] * time
    
    # Compute probability of event time occurring
    Prob = haz1 * exp(beta * Z.t) * Delta.t
    
    # Generate event occurrence
    Y = rbinom(n = 1, size = 1, prob = Prob)
    
    if (Y == 1 | time > max.t) break
    
    # Update time
    time = time + Delta.t
  }
  
  return(time)
}


# ---------------------------------------------------------------------------
# (0.2) Longituinal Covariate
# ---------------------------------------------------------------------------

# Generate the longituinal covariate
# Z_{ij} = theta_{i0} + theta_{i1} * t_{ij} + epsilon_{ij}
# for j =1,...,m_i

# ------
# INPUT:
#
# i: Subject ID (Scalar)
# sigma2: Variance of measurement error (epsilon_{ij}) (Scalar)
# mu_visits: Mean number of visits (Scalar)
# Z.RE: Random effects (Vector)
# T.i: Event time (Scalar)
#
# ------
# OUTPUT: Dataframe containing
# i: Subject ID
# t_{ij}: Observation times 
# Z_{ij}: Observed Covariate at t_{ij} 


Longitudinal_Covariate_func = function(i,
                                       sigma,
                                       mu_visits,
                                       Z.RE,
                                       T.i){
  
  # Generate m.i
  m.i = 1 + rpois(1, lambda = mu_visits)
  
  # Generate observations as Uniform(0, T.i)
  times_vec = runif(n = m.i,
                    min = 0,
                    max = T.i)
  
  times_vec = times_vec[order(times_vec)]
  
  # Generate epsilon_{ij}
  epsilon_vec = rnorm(n = m.i, mean = 0, sd = sigma)
  
  # Generate Z_{ij} = theta_{i0} + theta_{i1} * t_{ij} + epsilon_{ij}
  Z_vec = Z.RE[1] + Z.RE[2] * times_vec + epsilon_vec
  
  val = data.frame(ID = i,
                   t = times_vec,
                   Z = Z_vec)
  return(val)
}



# ---------------------------------------------------------------------------
# (1) Generate Data
# ---------------------------------------------------------------------------
{
set.seed(seed)

# Generate baseline covariates
X_mat = MASS::mvrnorm(n = n,
                      mu = rep(0, length(gamma)),
                      Sigma = diag(length(gamma)))
#summary(X); var(X)

# Generate random effects
RE_vec = MASS::mvrnorm(n = n,
                       mu = mu.RE,
                       Sigma = Sigma.RE)
#summary(RE_vec); var(RE_vec)

# Simulate event times
T_vec = pbsapply(1:n,
                 function(i){
                   val = Time_to_Event_func(lambda0 = lambda0,
                                            beta = beta,
                                            X = X_mat[i,],
                                            Z.RE = RE_vec[i,],
                                            gamma = gamma,
                                            Delta.t = 0.001,
                                            max.t = 1000)
                   return(val)
                 })

# Simulate censoring times
CensoringTime_vec = rexp(n, 
                         rate = lambdaC)

# Generate right censored event times 
U_vec = pmin(T_vec, CensoringTime_vec) 
delta_vec = I(T_vec <= CensoringTime_vec)*1
# summary(U_vec); table(delta_vec)

# Generate longitudinal data
Longitudinal_Data_list = pblapply(1:n,
                                  function(i){
                                    Longitudinal_Covariate_func(i = i,
                                                                sigma = sqrt(sigma2_eps),
                                                                mu_visits = mu_visits,
                                                                Z.RE = RE_vec[i,],
                                                                T.i = U_vec[i]) 
                                  })


# Get the longitudinal dataset
Longitudinal_Data_df = do.call(rbind,
                               Longitudinal_Data_list)

# Get the survival dataset
Surv_df = data.frame(ID = 1:n,
                     U = U_vec,
                     delta = delta_vec)

# Get a dataset for the baseline covariates
Baseline_df = data.frame(ID = 1:n,
                         X1 = X_mat[,1],
                         X2 = X_mat[,2])

# Create a "jointdata" dataframe
joint_df = jointdata(longitudinal = Longitudinal_Data_df,
                     baseline = Baseline_df,
                     survival = Surv_df,
                     id.col = "ID",
                     time.col = "t")


### apply two-phase sampling ###

p.case<-1  ## sampling prob for case
p.ctrl<-0.5  ## sampling prob for control

ID.case<-Surv_df[Surv_df$delta==1,]$ID
ID.ctrl<-Surv_df[Surv_df$delta==0,]$ID

oo.case<-rbinom(1:length(ID.case),1,p.case)
oo.ctrl<-rbinom(1:length(ID.ctrl),1,p.ctrl)


ID.case.s<-ID.case[oo.case==1]
ID.ctrl.s<-ID.ctrl[oo.ctrl==1]

weight<-c(rep(1/p.case,length(ID.case.s)),rep(1/p.ctrl,length(ID.ctrl.s)))
ID.s<-c(ID.case.s,ID.ctrl.s)

data.weight<-data.frame(ID=ID.s,weight=weight)

oo<-order(ID.s)

data.weight<-data.weight[oo,]

Surv_df_ph2<-Surv_df[Surv_df$ID%in%data.weight$ID,]
Longitudinal_Data_df_ph2<-Longitudinal_Data_df[Longitudinal_Data_df$ID%in%data.weight$ID,]
Baseline_df_ph2<-Baseline_df[Baseline_df$ID%in%data.weight$ID,]

joint_df_ph2 = jointdata(longitudinal = Longitudinal_Data_df_ph2,
                         baseline = Baseline_df_ph2,
                         survival = Surv_df_ph2,
                         id.col = "ID",
                         time.col = "t")


}


# ---------------------------------------------------------------------------
# (2) Fit Joint Model
# ---------------------------------------------------------------------------

# Fit the joint model with the EM algorithm; see Wulfsohn and Tsiatis (1997)
fit = joint(data = joint_df,
            long.formula = Z ~ 1 + t,
            #surv.formula = Surv(U, delta) ~ X1 + X2,
            surv.formula = Surv(U, delta) ~ 1,
            model = "intslope")

# fit ph2 data with weights 1
fit.ph2.no.wt = joint(data = joint_df_ph2,
            long.formula = Z ~ 1 + t,
            #surv.formula = Surv(U, delta) ~ X1 + X2,
            surv.formula = Surv(U, delta) ~ 1,
            model = "intslope"
            )

# with sampling weights 
fit.ph2.wt = joint(data = joint_df_ph2,
                      long.formula = Z ~ 1 + t,
                      #surv.formula = Surv(U, delta) ~ X1 + X2,
                      surv.formula = Surv(U, delta) ~ 1,
                      model = "intslope",
                      wt.sampling = data.weight$weight
)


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



# debugging
{
  source("../R/prepLongData.R")
  source("../R/prepSurvData.R")
  source("../R/longst.R")
  source("../R/survst.R")
  source("../R/utils.R")
  source("../R/joint.R")
  source("../R/emUpdate.R")
  
  gpt <- 3
  lgpt <- 10
  max.it <- 200
  tol <- 0.001
  loglik=F
  sepassoc=F
  
}



# study bias of lme without weights

res = sapply(1:1000, function(i) {
  set.seed(i)
  
  {
    p.case<-1  ## sampling prob for case
    p.ctrl<-0.5  ## sampling prob for control
    
    ID.case<-Surv_df[Surv_df$delta==1,]$ID
    ID.ctrl<-Surv_df[Surv_df$delta==0,]$ID
    
    oo.case<-rbinom(1:length(ID.case),1,p.case)
    oo.ctrl<-rbinom(1:length(ID.ctrl),1,p.ctrl)
    
    ID.case.s<-ID.case[oo.case==1]
    ID.ctrl.s<-ID.ctrl[oo.ctrl==1]
    
    weight<-c(rep(1/p.case,length(ID.case.s)),rep(1/p.ctrl,length(ID.ctrl.s)))
    ID.s<-c(ID.case.s,ID.ctrl.s)
    
    data.weight<-data.frame(ID=ID.s,weight=weight)
    
    oo<-order(ID.s)
    
    data.weight<-data.weight[oo,]
    
    Surv_df_ph2<-Surv_df[Surv_df$ID%in%data.weight$ID,]
    Longitudinal_Data_df_ph2<-Longitudinal_Data_df[Longitudinal_Data_df$ID%in%data.weight$ID,]
    Baseline_df_ph2<-Baseline_df[Baseline_df$ID%in%data.weight$ID,]
    
    joint_df_ph2 = jointdata(longitudinal = Longitudinal_Data_df_ph2,
                             baseline = Baseline_df_ph2,
                             survival = Surv_df_ph2,
                             id.col = "ID",
                             time.col = "t")
    
  }
  
  {
  longid <- Longitudinal_Data_df_ph2$ID
  nn <- diff(match(unique(longid), longid))
  nn[length(nn) + 1] <- length(longid) - sum(nn)
  
  wt.sampling = data.weight$weight
  wt.sampling.N = rep(wt.sampling, nn)
  wt.sampling.sqrt = sqrt(wt.sampling.N)
  }
  
  # unweighted models
  
  long.start <- nlme::lme(Z ~ 1 + t,
                          random = ~t | ID,
                          method = "ML",
                          data = joint_df_ph2$longitudinal,
                          na.action = na.omit,
                          control = nlme::lmeControl(maxIter = 1000,
                                                     msMaxIter = 1000,
                                                     opt = "optim",
                                                     tolerance = 1e-05,
                                                     msTol = 1e-06))
  long.start$coefficients$fixed
  
  # m2 <- glmmTMB(Z ~ 1 + t + (t | ID), family=gaussian, data=joint_df_ph2$longitudinal)
  # fixef(m2)$cond
  # 
  # weighted models
  
  m1 <- glmmTMB(Z ~ 1 + t + (t | ID), family=gaussian, data=joint_df_ph2$longitudinal, weights=wt.sampling.N)
  fixef(m1)$cond
  
  # # WeMix slower
  # joint_df_ph2$longitudinal$W1 = wt.sampling.N
  # joint_df_ph2$longitudinal$W2 = 1
  # m3 <- mix(Z ~ 1 + t + (t | ID), data=joint_df_ph2$longitudinal, weights=c("W1", "W2"))
  # m3$coef 
  
  # # the following method suggested by chatgpt leads to different estimates
  # # pseudo likelihood method to trick it into using weights
  # for (v in c("Z","t")) {
  #   joint_df_ph2$longitudinal[[v]] <- joint_df_ph2$longitudinal[[v]] * wt.sampling.sqrt
  # }
  # long.start.w <- nlme::lme(Z ~ 1 + t,
  #                         random = ~t | ID,
  #                         method = "ML",
  #                         data = joint_df_ph2$longitudinal,
  #                         na.action = na.omit,
  #                         control = nlme::lmeControl(maxIter = 1000,
  #                                                    msMaxIter = 1000,
  #                                                    opt = "optim",
  #                                                    tolerance = 1e-05,
  #                                                    msTol = 1e-06))
  # long.start.w$coefficients$fixed
  
})
rowMeans(res)


save(fit, file=paste("~/TND/Result2025/outT2a_",seed,".Rdata",sep=''))
