# Low birth weight: SINASC 2024, Rio Grande do Sul
# Run from the PopInd project root in a clean R session.

#------------------------------------------------------------------------------#
# 1. Packages and statistical functions
#------------------------------------------------------------------------------#
library(MASS)
library(matrixStats)
library(survey)

source("R/methods.R")
source("R/importance_sampling.R")
source("R/lbw_data.R")
source("R/lbw_analysis.R")
source("R/reproducibility_io.R")

n1 <- 250L                         # Sampled cases
n0 <- 250L                         # Sampled controls
s <- 10000                         # Accepted tables per importance sample

root <- getwd()
original.sampler <- paper1.original.application.sampler("R/functions_01.R")

#------------------------------------------------------------------------------#
# 2. SINASC population and covariates
#------------------------------------------------------------------------------#
raw_zip <- paper1.acquire.sinasc(root)
Sys.setenv(SINASC_2024_ZIP=raw_zip)
dn <- read_population()

weight <- as_number(dn$PESO)
valid_weight <- !is.na(weight) & weight>0 & weight<9999 & weight==floor(weight)
singleton <- !is.na(dn$GRAVIDEZ) & dn$GRAVIDEZ=="1"
d <- make_categories(dn[singleton & valid_weight, ])

variables <- c("educ_3","age_cat","parity_cat")
complete <- rowSums(sapply(d[,variables,drop=FALSE],
                          function(x) x=="Unknown/missing"))==0
d <- droplevels(d[complete, ])
d$Y <- as.integer(as_number(d$PESO)<2500)
d <- d[,c("Y",variables)]

# References: secondary education, age 20-34, no previous live births.
model_formula <- Y ~ educ_3 + age_cat + parity_cat
model_contrasts <- lapply(d[,variables,drop=FALSE],
                          function(v) contr.treatment(levels(v),base=1))
stopifnot(nrow(d)==108733L,sum(d$Y)==9187L)
RNGkind("Mersenne-Twister","Inversion","Rejection")

#------------------------------------------------------------------------------#
# 3. Complete-population model and population margins
#------------------------------------------------------------------------------#
population_fit <- glm(model_formula,data=d,family=binomial(),
  contrasts=model_contrasts,na.action=na.fail,control=glm.control(maxit=50))
beta_N <- coef(population_fit)
SE_N <- sqrt(diag(vcov(population_fit)))

Ny <- as.numeric(table(factor(d$Y,levels=0:1)))
names(Ny) <- c("noncases","cases")
Nx <- as.numeric(table(d[,variables,drop=FALSE]))
profile_grid <- expand.grid(lapply(d[,variables,drop=FALSE],levels),
                            KEEP.OUT.ATTRS=FALSE,stringsAsFactors=FALSE)
for(v in variables)
  profile_grid[[v]] <- factor(profile_grid[[v]],levels=levels(d[[v]]))
x <- model.matrix(~ educ_3 + age_cat + parity_cat,data=profile_grid,
                   contrasts.arg=model_contrasts)[,-1,drop=FALSE]

#------------------------------------------------------------------------------#
# 4. Case-control sample, preserving the original record order
#------------------------------------------------------------------------------#
set.seed(20260916L)
case_pool <- which(d$Y==1)
control_pool <- which(d$Y==0)
take <- c(case_pool[sample.int(length(case_pool),n1,replace=FALSE)],
          control_pool[sample.int(length(control_pool),n0,replace=FALSE)])
sample_data <- d[take, ,drop=FALSE]
nyx <- cbind(
  noncases=as.numeric(table(sample_data[sample_data$Y==0,variables,drop=FALSE])),
  cases=as.numeric(table(sample_data[sample_data$Y==1,variables,drop=FALSE])))

#------------------------------------------------------------------------------#
# 5. Case-control logistic regression
#------------------------------------------------------------------------------#
sample_fit <- glm(model_formula,data=sample_data,family=binomial(),
  contrasts=model_contrasts,na.action=na.fail,control=glm.control(maxit=50))
cc <- cbind(Coef=coef(sample_fit),SE=sqrt(diag(vcov(sample_fit))))

# Exclude only population profiles whose totals are zero; their cells are fixed.
active <- Nx>0
Nx <- Nx[active]
x <- x[active, ,drop=FALSE]
nyx <- nyx[active, ,drop=FALSE]
J <- length(Nx)
y <- 0:1
parp <- beta_N
param <- as.numeric(coef(sample_fit))
param[1] <- param[1]-log(Ny[1]/Ny[2])
RNGkind("Mersenne-Twister","Inversion","Rejection")

#------------------------------------------------------------------------------#
# 6. Proposed estimators
#------------------------------------------------------------------------------#

# eMLE_b: unchanged original binomial sampler from R/functions_01.R.
set.seed(2026091801L)
ISb <- original.sampler$fun(s=s,N1_=Ny[2],N_jk=Nx,nij=nyx,
                            p1.j=p1gx.logis(param,x),distr="binomial")
wtb <- (1/ISb$di)/sum(1/ISb$di)
eMLE_b <- eMLE(param,x,Ny,Nx,nyx,ISb$N1j,s,wt=wtb)

# eMLE_m: the distinct sampler loaded from R/importance_sampling.R.
set.seed(2026091802L)
ISm <- N1j.IS(s=s,N1_=Ny[2],N_jk=Nx,nij=nyx,
             p1.j=p1gx.logis(param,x),distr="multinomial",max.zero.rounds=3)
wtm <- (1/ISm$di)/sum(1/ISm$di)
eMLE_m <- eMLE(param,x,Ny,Nx,nyx,ISm$N1j,s,wt=wtm)
# eMLE() retains its implemented Monte Carlo covariance correction.

# Wakefield's binomial approximation.
Wake_b <- ATRUE2JK(param=param,x=x,Ni=Ny,nijk=nyx,Nj=Nx,apprx="binom")

# Weighted MCEM: the same binomial tables and weights, initialised at Wake_b.
MCEM <- MCEM2way_cc(param=Wake_b[,"Coef"],x=x,Ny=Ny,
                    Nx=ISb$N_jk,N1x=ISb$N1j,wt=wtb,nyx=nyx,s=s)
info <- tryCatch(
  paper1.mcem.information(MCEM$estimate,x,Ny,ISb$N_jk,nyx,ISb$N1j,wtb),
  error=function(e) {
    warning("MCEM inference failed: ",conditionMessage(e))
    NULL
  })
se <- if(is.null(info)) rep(NA_real_,length(MCEM$estimate)) else
  sqrt(diag(info$covariance))
if(!MCEM$code %in% c(1L,2L) || !is.finite(MCEM$tolerance) || MCEM$tolerance>1e-4) {
  warning("MCEM convergence check failed; standard errors withheld")
  se[] <- NA_real_
} else if(!is.null(info) && anyNA(se))
  warning("MCEM observed information is not numerically invertible")
wMCEM <- cbind(Coef=MCEM$estimate,SE=se,
  Cover=parp>=MCEM$estimate-1.96*se & parp<=MCEM$estimate+1.96*se)
attr(wMCEM,"inference") <- c(
  info[c("information","score","reciprocal_condition","ESS")],
  MCEM[c("code","number.iterations","tolerance")])
# These SEs use Louis' information, without an added Monte Carlo correction.

# Weighted likelihood using the known covariate margin: existing sandwich SEs.
data_svy <- data.to.units(y=y,x=x,Ny=Ny,nyx=nyx)
aux <- nlm(minuslw,p=param,x=x,Ny=Ny,Nx=Nx,nyx=nyx,
           data_svy=data_svy,deriv=TRUE,hessian=TRUE)
covUw <- lw(param=aux$estimate,x=x,Ny=Ny,Nx=Nx,nyx=nyx,
             data_svy=data_svy,deriv=TRUE)$covU
invinfo <- solve(aux$hessian)
sandcov <- invinfo %*% covUw %*% invinfo
se <- sqrt(diag(sandcov))
wMLE_Nx <- cbind(Coef=aux$estimate,SE=se,
  Cover=parp>=aux$estimate-1.96*se & parp<=aux$estimate+1.96*se)

# IS-assisted calibration is unavailable for the fixed LBW sample.
empty <- which(rowSums(nyx)==0 & Nx>0)
unsupported <- data.frame(profile=which(active)[empty],
  profile_grid[active, ,drop=FALSE][empty, ,drop=FALSE],Population=Nx[empty])
MCrake_wMLE <- matrix(NA_real_,length(parp),2,
                      dimnames=list(NULL,c("Coef","SE")))
calibration_status <- if(length(empty))
  "Infeasible: positive population totals in empty sample profiles" else
  "Not fitted: no validated multi-category application wrapper"

# Ordinary survey weighting and the two existing calibration specifications.
# svy2JK() returns all three fits; compute them once.
survey_fits <- svy2JK(x,Ny,nyx,Nx)
svy <- survey_fits[,1:3,drop=FALSE]
svy_X <- survey_fits[,4:6,drop=FALSE]
svy_YX <- survey_fits[,7:9,drop=FALSE]
colnames(svy) <- colnames(svy_X) <- colnames(svy_YX) <- c("Coef","SE","Cover")

#------------------------------------------------------------------------------#
# 7. Estimates, standard errors and 95% Wald confidence intervals
#------------------------------------------------------------------------------#
fits <- list(Population=cbind(Coef=beta_N,SE=SE_N),cc=cc,
  eMLE_b=eMLE_b,eMLE_m=eMLE_m,Wake_b=Wake_b,wMCEM=wMCEM,
  wMLE_Nx=wMLE_Nx,MCrake_wMLE=MCrake_wMLE,svy=svy,svy_X=svy_X,svy_YX=svy_YX)
comparison <- do.call(rbind,lapply(names(fits),function(method) {
  fit <- fits[[method]]
  data.frame(method=method,term=names(beta_N),beta_N=as.numeric(beta_N),
             estimate=fit[,"Coef"],SE=fit[,"SE"],row.names=NULL)
}))
comparison$CI_low <- comparison$estimate-1.96*comparison$SE
comparison$CI_high <- comparison$estimate+1.96*comparison$SE
comparison$OR <- exp(comparison$estimate)
comparison$OR_low <- exp(comparison$CI_low)
comparison$OR_high <- exp(comparison$CI_high)
comparison$status <- ifelse(comparison$method=="MCrake_wMLE",calibration_status,"")
rownames(comparison) <- NULL

# The ordinary case-control intercept is on the sample, not population, scale.
print(comparison,row.names=FALSE,digits=6)
print(unsupported,row.names=FALSE)

# Existing LaTeX and CSV table generation from a saved full-workflow result:
# paper1.verify.application(results.file="generated/paper1/application_run/application_results.rds",
#   output.dir="generated/LBW_tables",refit.sample=FALSE)
# This uses the same coefficient/SE matrices and does not refit the models.
