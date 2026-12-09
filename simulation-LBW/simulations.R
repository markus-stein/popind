# Simulation studies: run from the PopInd project root.
source("simulation-LBW/methods_paper.R")
root <- getwd()
paper1.setup(root)

# Experimental design and Monte Carlo settings
N <- 10000
s <- 10000
nsim <- getOption("paper1.nsim",1000)
master.seed <- 1234
# Population RNG: Mersenne-Twister / Inversion / Rejection.
# Resumable designs retain the existing L'Ecuyer-CMRG attempt streams.
# Each sample contains the stated number of cases AND controls.

scenarios.4 <- list(
  list(order=1,tag="b02_n25",beta=c(-4.5,0.2),ny=c(25,25)),
  list(order=2,tag="b02_n50",beta=c(-4.5,0.2),ny=c(50,50)),
  list(order=3,tag="b12_n25",beta=c(-7.8,1.2),ny=c(25,25)),
  list(order=4,tag="b12_n50",beta=c(-7.8,1.2),ny=c(50,50)))
scenarios.10 <- list(
  list(order=1,tag="b02_n50", beta=c(-4.4,.2), ny=c(50,50)),
  list(order=2,tag="b02_n100",beta=c(-4.4,.2), ny=c(100,100)),
  list(order=3,tag="b12_n50", beta=c(-13,1.2), ny=c(50,50)),
  list(order=4,tag="b12_n100",beta=c(-13,1.2), ny=c(100,100)))
betas <- list(
  b1=c(qlogis(.02),log(1.25),log(1.05)),
  b2=c(qlogis(.02),log(1.5),log(1.25)))
rhos <- c(0,.5,.75,.9)
# Binary covariates: latent normal mean c(0,0), variances c(1,2).
# Px and Pz are drawn once from N(.5,.1^2); empirical Px/Pz quantiles
# dichotomise each latent sample. Case/control sample sizes are 25/25 and 50/50.

# Each replication calls cc2JK(), N1j.IS() and eMLE() (binomial and
# multinomial), ATRUE2JK(...,apprx="binom"), fit.wMCEM(), fit.wMLE.Nx(),
# fit.MCrake(), and fit.svy.calibrated(). These reusable calculations,
# acceptance rules and checkpoint procedures remain in R/.
output.dir <- file.path(root,"generated","simulations")
if(!requireNamespace("gmp",quietly=TRUE)) stop("Install gmp before running simulations")
if(length(nsim)!=1L || !is.numeric(nsim) || !is.finite(nsim) ||
   nsim<1 || nsim>.Machine$integer.max || nsim!=floor(nsim))
  stop("nsim must be a positive integer")
if(dir.exists(output.dir)) stop("Use a new output directory, or paper1.run.full(...,resume=TRUE) to resume")
dir.create(output.dir,recursive=TRUE,showWarnings=FALSE)
previous.options <- options(paper1.authorized.output=normalizePath(output.dir,winslash="/"),
        paper1.nsim=as.numeric(nsim))

# 4 x 2 tables: X=1,...,4; uniform and decreasing (4:1) population margins.
run.paper1.2x4.uniform(N=N,s=s,master.seed=master.seed,scenarios=scenarios.4)
run.paper1.2x4.nonuniform(N=N,s=s,master.seed=master.seed,scenarios=scenarios.4)

# 10 x 2 tables: X=1,...,10; uniform and decreasing (20:11) margins.
run.paper1.2x10.uniform(N=N,s=s,master.seed=master.seed,scenarios=scenarios.10)
run.paper1.2x10.nonuniform(N=N,s=s,master.seed=master.seed,scenarios=scenarios.10)

# 2 x 2 x 2 tables: two regression configurations and four latent correlations.
run.paper1.2x2x2(N=N,s=s,master.seed=master.seed,betas=betas,rhos=rhos)

options(previous.options)

# Bias, empirical SD, RMSE, SE and coverage use finite-population coefficients.
saveRDS(sessionInfo(),file.path(output.dir,"sessionInfo.rds"))
paper1.simulation.outputs(output.dir,file.path(root,"generated","simulation_results"))
stage2_align_paper1_tables(root,file.path(root,"generated","simulation_results","tables"))
