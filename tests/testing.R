library(pbapply)
library(RejoineR)

library(kyotil)
library(glue)
library(glmmTMB) # for fitting weighted lme
# library(WeMix) # for fitting weighted lme, slower than glmmTMB

source("simTPS.R")


out=simTPS(n=5000,dWb=0,dWc=2,mu.RE=c(2.55,-1.46),Sigma.RE=matrix(c(0.29^2,0,0,0.5475^2),byrow=T,nrow=2),
           sigma2_eps=0.145^2,gammal=c(0,0),gammas=c(0,0),lambda0=0.74,beta=-1,m=200,Tc=1,lambdaC=1,mu_visits=3)

joint_df = out$cohort

joint_df_ph2 = out$ph2


# Fit the joint model with the EM algorithm; see Wulfsohn and Tsiatis (1997)
fit = joint(data = joint_df,
            long.formula = Z ~ 1 + t,
            #surv.formula = Surv(U, delta) ~ X1 + X2,
            surv.formula = Surv(U, delta) ~ 1,
            model = "intslope")

# with sampling weights 
fit.ph2.wt = joint(data = joint_df_ph2,
                   long.formula = Z ~ 1 + t,
                   #surv.formula = Surv(U, delta) ~ X1 + X2,
                   surv.formula = Surv(U, delta) ~ 1,
                   model = "intslope",
                   wt.sampling = out$weight$weight)



# fit ph2 data with weights 1
fit.ph2.no.wt = joint(data = joint_df_ph2,
                      long.formula = Z ~ 1 + t,
                      #surv.formula = Surv(U, delta) ~ X1 + X2,
                      surv.formula = Surv(U, delta) ~ 1,
                      model = "intslope")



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




{
# library(RejoineR)
data(heart.valve)
heart.surv <- UniqueVariables(heart.valve,
                              var.col = c("fuyrs", "status"),
                              id.col = "num")
heart.long <- heart.valve[, c("num", "time", "log.lvmi")]
heart.cov <- UniqueVariables(heart.valve, 
                             c("age", "hs", "sex"), 
                             id.col = "num")
heart.valve.jd <- jointdata(longitudinal = heart.long, 
                            baseline = heart.cov, 
                            survival = heart.surv, 
                            id.col = "num", 
                            time.col = "time")


data = heart.valve.jd
long.formula = log.lvmi ~ 1 + time + hs 
surv.formula = Surv(fuyrs, status) ~ hs
model = "intslope"
sepassoc = FALSE; longsep = FALSE; survsep = FALSE; verbose = FALSE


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

# ready to step into joint.R and then emUpdate.R

fit <- joint(data = heart.valve.jd,
             long.formula = log.lvmi ~ 1 + time + hs,
             surv.formula = Surv(fuyrs, status) ~ hs,
             model = "intslope",
             verbose=T)
summary(fit)


