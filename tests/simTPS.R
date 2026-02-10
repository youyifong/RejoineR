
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
# X: Baseline covariates (Vector)
# gamma: Effect of baseline covariates on biomarker (vector)
# ------
# OUTPUT: Dataframe containing
# i: Subject ID
# t_{ij}: Observation times 
# Z_{ij}: Observed Covariate at t_{ij} 


Longitudinal_Covariate_func <- function(i, sigma, mu_visits, X, Z.RE, gamma, T.i, arg) {
  
  # Generate number of visits (m.i)
  if (arg == 0) {
    m.i <- 1 + rpois(1, lambda = mu_visits)
  } else {
    m.i <- 1 + mu_visits
  }
  
  # Generate observation times as Uniform(0, T.i) and sort them
  times_vec <- runif(n = m.i, min = 0, max = T.i)
  times_vec <- sort(times_vec)
  
  # Generate error term (epsilon_ij)
  epsilon_vec <- rnorm(n = m.i, mean = 0, sd = sigma)
  
  # Generate covariate: Z_ij = theta_i0 + theta_i1 * t_ij + X_i * gamma + epsilon_ij
  # Using as.numeric to ensure scalar addition to the vector
  Z_vec <- Z.RE[1] + Z.RE[2] * times_vec + as.numeric(X %*% gamma) + epsilon_vec
  
  # Construct result data frame
  val <- data.frame(
    ID = i,
    t  = times_vec,
    Z  = Z_vec
  )
  
  return(val)
}
  


####
simTPS<-function(n,dWb,dWc,mu.RE,Sigma.RE,sigma2_eps,gammal,gammas,lambda0,beta,m,Tc,lambdaC,mu_visits,seed,fixm=FALSE){

##### Function to simulate time to event outcome and case-cohort longitudinal data ####
##### 
## Input #########
##### n: sample size for phase-one cohort
##### dWb: dimension of binary covariates
##### dWc: dimension of continuous covariates
##### mu.RE: fixed effect for intercept and time in longitudinal marker model
##### Sigma.RE: Covariance matrix for random intercept and slope
##### sigma2_eps: measurement error variance of the biomarker
##### gammal: coefficients for covariates in the longitudinal model
##### gammas: coefficients for covariates in the Cox model
##### lambda0: baseline hazard for event (Scalar)
##### beta: Effect of time-varying biomarker on hazard (scalar)
##### m: sample size for the random-subcohort
##### Tc: time of administrate censoring
##### lambdaC: rate of random censoring from exponential distribution (Scalar)
##### mu_visits: mean number of observations for each subject
## Output ############
## Phase I ###
### Surv_dat: survival data
### Longi_dat (not observable): longitudinal data
### Baseline_dat: baseline covariate
## Phase II ###
### Surv_dat.tps: survival data
### Longi_dat.tps: longitudinal data
### Baseline_dat.tps: baseline covariate
### data.weight: data for sampling weights

set.seed(seed)

# Generate baseline covariates
X_mat = MASS::mvrnorm(n = n,
                      mu = rep(0, length(gammal)),
                      Sigma = diag(length(gammal)))

### create binary covariates
if (dWb>=1) X_mat[,1:dWb]<-Xmat[,1:dWb]>0

# Generate random effects
RE_vec = MASS::mvrnorm(n = n,
                       mu = mu.RE,
                       Sigma = Sigma.RE)
# Simulate event times                       
T_vec = pbsapply(1:n,
                 function(i){
                   val = Time_to_Event_func(lambda0 = lambda0,
                                            beta = beta,
                                            X = X_mat[i,],
                                            Z.RE = RE_vec[i,],
                                            gamma = gammas,
                                            Delta.t = 0.001,
                                            max.t = 1000)
                   return(val)
                 })

# Simulate censoring times
CensoringTime_vec = rexp(n, 
                         rate = lambdaC)

CensoringTime_vec<-ifelse(CensoringTime_vec<Tc,CensoringTime_vec,Tc)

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
                                                                X = X_mat[i,],
                                                                Z.RE = RE_vec[i,],
                                                                gamma=gammal,
                                                                T.i = U_vec[i],
                                                                arg=ifelse(fixm,1,0)) 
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
                         
### apply case-cohort sampling ###

ID.tps<-sample(Surv_df$ID,m,replace=F)

ID.case<-Surv_df[Surv_df$delta==1,]$ID
ID.ctrl<-Surv_df[Surv_df$delta==0,]$ID

ID.case.s<-ID.case
ID.ctrl.s<-ID.tps[ID.tps%in%ID.ctrl]

weight<-c(rep(1,length(ID.case.s)),rep(n/m,length(ID.ctrl.s)))
ID.s<-c(ID.case.s,ID.ctrl.s)

data.weight<-data.frame(ID=ID.s,weight=weight)

oo<-order(ID.s)

data.weight<-data.weight[oo,]

Surv_df.tps<-Surv_df[Surv_df$ID%in%data.weight$ID,]
Longitudinal_Data_df.tps<-Longitudinal_Data_df[Longitudinal_Data_df$ID%in%data.weight$ID,]
Baseline_df.tps<-Baseline_df[Baseline_df$ID%in%data.weight$ID,]



# Create a "jointdata" dataframe
joint_df = jointdata(longitudinal = Longitudinal_Data_df,
                     baseline = Baseline_df,
                     survival = Surv_df,
                     id.col = "ID",
                     time.col = "t")

joint_df.tps = jointdata(longitudinal = Longitudinal_Data_df.tps,
                         baseline = Baseline_df.tps,
                         survival = Surv_df.tps,
                         id.col = "ID",
                         time.col = "t")


return(list(Surv_dat=Surv_df,Longi_dat=Longitudinal_Data_df,Baseline_dat=Baseline_df,
            Surv_dat.tps=Surv_df.tps,Longi_dat.tps=Longitudinal_Data_df.tps,Baseline_dat.tps=Baseline_df.tps,data.weight=data.weight,
            cohort=joint_df, ph2=joint_df.tps
))



}


# out=simTPS(n=5000,dWb=0,dWc=2,mu.RE=c(2.55,-1.46),Sigma.RE=matrix(c(0.29^2,0,0,0.5475^2),byrow=T,nrow=2),sigma2_eps=0.145^2,gammal=c(0,0),gammas=c(0,0),lambda0=0.74,beta=-1,m=200,Tc=1,lambdaC=1,mu_visits=3)
