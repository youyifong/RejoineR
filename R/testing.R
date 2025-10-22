{
library(joineR)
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

source("prepLongData.R")
source("prepSurvData.R")
source("longst.R")
source("survst.R")
source("utils.R")
source("joint.R")
source("emUpdate.R")

gpt <- 3
lgpt <- 10
max.it <- 200
tol <- 0.001
loglik=F
} 

# step into joint.R and then emUpdate.R

fit <- joint(data = heart.valve.jd,
             long.formula = log.lvmi ~ 1 + time + hs,
             surv.formula = Surv(fuyrs, status) ~ hs,
             model = "intslope",
             verbose=T)
summary(fit)


# need to change the total sample size with wts
# need to change survst to use weights in init