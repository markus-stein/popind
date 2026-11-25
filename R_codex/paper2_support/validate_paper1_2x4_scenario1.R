#------------------------------------------------------------------------------#
# Paper 1 validation: fixed 2 x 4 population, repeated case-control samples
# beta = (-4.5, 0.2), n0 = n1 = 25
#------------------------------------------------------------------------------#

driver.file <- tryCatch(sys.frame(1)$ofile, error=function(e) NULL)
if(is.null(driver.file)){
  code.path <- normalizePath(getwd(), winslash="/", mustWork=TRUE)
} else{
  code.path <- normalizePath(dirname(driver.file), winslash="/", mustWork=TRUE)
}

source(file.path(code.path, "load_paper1.R"))
load.paper1("core", table.loglik=TRUE)

if(!requireNamespace("survey", quietly=TRUE))
  stop("Package 'survey' is required for svy_X and svy_YX.")
library(survey)


method.result <- function(replication, method, parp, fit, elapsed,
                          status="ok", error_message="", warnings=""){
  if(is.null(fit)){
    estimate <- se <- coverage <- rep(NA_real_, length(parp))
  } else{
    estimate <- fit[,"Coef"]
    se.name <- if("SE" %in% colnames(fit)) "SE" else "SEu"
    se <- fit[,se.name]
    coverage <- fit[,"Cover"]
  }

  data.frame(replication=replication,
             method=method,
             beta_index=seq_along(parp)-1,
             beta_true=parp,
             estimate=as.numeric(estimate),
             SE=as.numeric(se),
             coverage=as.numeric(coverage),
             elapsed_time=elapsed,
             status=status,
             error_message=error_message,
             warnings=warnings,
             stringsAsFactors=FALSE)
}


run.method <- function(expr){
  warnings <- character(0)
  error_message <- ""
  value <- NULL

  tt <- system.time({
    value <- tryCatch(
      withCallingHandlers(expr,
        warning=function(w){
          warnings <<- c(warnings, conditionMessage(w))
          invokeRestart("muffleWarning")
        }),
      error=function(e){
        error_message <<- conditionMessage(e)
        NULL
      })
  })

  list(value=value,
       elapsed=unname(tt["elapsed"]),
       status=if(length(error_message)==0 || error_message=="") "ok" else "error",
       error_message=error_message,
       warnings=paste(unique(warnings), collapse=" | "))
}


fit.wMCEM <- function(param, parp, x, Ny, nyx, ISb, wtb, s, wake){
  aux <- MCEM2way_cc(param=wake[,"Coef"], x=x, Ny=Ny,
                     Nx=ISb$N_jk, N1x=ISb$N1j, wt=wtb,
                     nyx=nyx, s=s)
  invinfo <- solve(aux$hessian)
  covUw <- cov(ell.table(param=aux$estimate, x=x, Nx=ISb$N_jk,
                         N1x=ISb$N1j, deriv=TRUE)$dfn)
  sandcov <- invinfo %*% covUw %*% invinfo + invinfo
  se <- sqrt(diag(sandcov))
  cover <- parp >= aux$estimate - 1.96*se &
           parp <= aux$estimate + 1.96*se
  cbind(Coef=aux$estimate, SE=se, Cover=cover)
}


fit.wMLE.Nx <- function(param, parp, x, y, Ny, Nx, nyx){
  data_svy <- data.to.units(y=y, x=x, Ny=Ny, nyx=nyx)
  aux <- nlm(minuslw, p=param, x=x, Ny=Ny, Nx=Nx, nyx=nyx,
             data_svy=data_svy, deriv=TRUE, hessian=TRUE)
  covUw <- lw(param=aux$estimate, x=x, Ny=Ny, Nx=Nx, nyx=nyx,
              data_svy=data_svy, deriv=TRUE)$covU
  invinfo <- solve(aux$hessian)
  sandcov <- invinfo %*% covUw %*% invinfo
  se <- sqrt(diag(sandcov))
  cover <- parp >= aux$estimate - 1.96*se &
           parp <= aux$estimate + 1.96*se
  cbind(Coef=aux$estimate, SE=se, Cover=cover)
}


fit.MCrake <- function(param, parp, x, y, Ny, nyx, ISb, wtb){
  J <- length(x)
  data_svy <- data.to.units(y=y, x=x, Ny=Ny, nyx=nyx)
  data_svy_count <- data.to.counts(x=x, y=y, Ny=Ny, nyx=nyx)
  xy <- paste(data_svy_count$x, data_svy_count$y, sep="")
  data_svy_count$xy <- xy

  n_counts <- length(xy)
  n <- nrow(data_svy_count)
  Ixy <- vec.to.binmatrix(data_svy_count$xy, xy)
  Nxyest <- colSums(Ixy * data_svy_count$w * data_svy_count$counts)
  IxyIxyT <- ALLcombsPROD(Ixy, 2)
  NxyMC <- colSums(cbind(ISb$N1j, ISb$N_jk-ISb$N1j) * wtb)

  lambdaxy <- (NxyMC-Nxyest) %*%
    chol2inv(matrix(colSums(data_svy_count$w * IxyIxyT *
                              data_svy_count$count),
                    ncol=n_counts, nrow=n_counts, byrow=TRUE))
  cw <- data_svy_count$w *
    (1+rowSums(matrix(lambdaxy, nrow=n, ncol=n_counts, byrow=TRUE)*Ixy))

  cw_cases <- cw[data_svy_count$y==1]
  cw_controls <- cw[data_svy_count$y==0]
  data_svy_new <- as.data.frame(data_svy)
  data_svy_new[,"w"] <-
    c(cw_cases[data_svy_new$x[data_svy_new$y==1]],
      cw_controls[data_svy_new$x[data_svy_new$y==0]])

  aux <- nlm(minuslw, p=param, x=x, Ny=Ny, nyx=nyx,
             data_svy=data_svy_new, deriv=TRUE, hessian=TRUE)
  covUw <- lw(param=aux$estimate, x=x, Ny=Ny, nyx=nyx,
              data_svy=data_svy_new, deriv=TRUE)$covU
  invinfo <- solve(aux$hessian)
  sandcov <- invinfo %*% covUw %*% invinfo
  se <- sqrt(diag(sandcov))
  cover <- parp >= aux$estimate - 1.96*se &
           parp <= aux$estimate + 1.96*se
  cbind(Coef=aux$estimate, SE=se, Cover=cover)
}


fit.svy.calibrated <- function(parp, x, Ny, Nx, nyx, calibration=c("X","YX")){
  calibration <- match.arg(calibration)
  data_svy <- as.data.frame(data.to.units(x=x, Ny=Ny, nyx=nyx))
  data_svy$yf <- factor(data_svy$y)
  data_svy$xf <- factor(data_svy$x)
  design <- svydesign(id=~1, strata=~yf, weights=~w, data=data_svy)

  pop_x <- data.frame(xf=unique(x), Freq=Nx)
  vec <- pop_x[,2]
  names(vec) <- paste(colnames(pop_x)[1], pop_x[,1], sep="")
  vec[1] <- sum(vec)
  names(vec)[1] <- "(Intercept)"

  if(calibration=="X"){
    design_cal <- calibrate(design=design, formula=~xf,
                            population=vec, bounds=c(1e-4,Inf))
  } else{
    pop_y <- data.frame(yf=c(0,1), Freq=Ny)
    vec2 <- pop_y[,2]
    names(vec2) <- paste(colnames(pop_y)[1], pop_y[,1], sep="")
    vec2[1] <- sum(vec2)
    names(vec2)[1] <- "(Intercept)"
    design_cal <- calibrate(design=design, formula=~xf+yf,
                            population=c(vec,vec2[-1]), bounds=c(1e-4,Inf))
  }

  fit <- svyglm(y~x, design=design_cal, family=quasibinomial)
  ci <- confint(fit)
  cover <- parp >= ci[,1] & parp <= ci[,2]
  cbind(Coef=coef(fit), SE=summary(fit)$coefficients[,2], Cover=cover)
}


run.validation.2x4 <- function(nsim=10, s=1000, seed=1234,
                               checkpoint.file=file.path(code.path,"codex",
                                 "results","validation",
                                 "paper1_2x4_b02_n25_checkpoint.rds"),
                               results.file=file.path(code.path,"codex",
                                 "results","validation",
                                 "paper1_2x4_b02_n25_results.rds")){
  dir.create(dirname(checkpoint.file),showWarnings=FALSE,recursive=TRUE)
  set.seed(seed)

  J <- 4
  x <- 1:J
  y <- 0:1
  N <- 10000
  Nx <- unname(table(sample(1:J, N, replace=TRUE)))
  ny <- c(25,25)
  parp <- c(-4.5,0.2)
  pcases <- as.numeric(plogis(parp %*% rbind(1,x)))

  dataset <- pop.gen(JK=J, Njk=Nx, ni=ny, prob.real=pcases,
                     alltabs=FALSE)
  Nyx <- dataset$real.pop
  Nx <- rowSums(Nyx)
  Ny <- colSums(Nyx)

  assign("parp", parp, envir=.GlobalEnv)
  assign("J", J, envir=.GlobalEnv)
  assign("x", x, envir=.GlobalEnv)
  assign("y", y, envir=.GlobalEnv)
  assign("Nx", Nx, envir=.GlobalEnv)
  assign("Ny", Ny, envir=.GlobalEnv)

  settings <- list(seed=seed, nsim=nsim, s=s, J=J, N=N, x=x, y=y,
                   sample_size=ny, beta=parp,
                   multinomial_version="historical",
                   MCEM_version="historical")
  results <- vector("list", nsim)
  samples <- vector("list", nsim)
  diagnostics <- vector("list", nsim)
  run.start <- proc.time()["elapsed"]

  for(r in 1:nsim){
    cat("\nReplication", r, "of", nsim, "\n")
    rep.seed <- .Random.seed
    rep.start <- proc.time()["elapsed"]

    sample.run <- run.method({
      pop.gen(JK=J, Njk=Nx, ni=ny, prob.real=pcases,
              real.pop=Nyx)$nijk
    })
    nyx <- sample.run$value
    assign("nyx", nyx, envir=.GlobalEnv)
    samples[[r]] <- nyx
    rep.results <- NULL

    cc.run <- run.method(cc2JK(parp=parp, x=x, Ni=Ny, nijk=nyx))
    cc.fit <- cc.run$value
    rep.results <- rbind(rep.results,
      method.result(r,"cc",parp,cc.fit,cc.run$elapsed,cc.run$status,
                    cc.run$error_message,cc.run$warnings))
    param <- if(is.null(cc.fit)) parp else cc.fit[,"Coef"]
    p1x <- p1gx.logis(param, x, intercept=TRUE)

    ISb <- NULL
    wtb <- NULL
    isb.run <- run.method({
      z <- N1j.IS(s=s, N1_=Ny[2], N_jk=Nx, nij=nyx,
                  p1.j=p1x, distr="binomial")
      w <- (1/z$di)/sum(1/z$di)
      list(IS=z, wt=w,
           fit=eMLE(param,x,Ny,Nx,nyx,z$N1j,s,wt=w))
    })
    if(!is.null(isb.run$value)){
      ISb <- isb.run$value$IS
      wtb <- isb.run$value$wt
      isb.fit <- isb.run$value$fit
    } else isb.fit <- NULL
    rep.results <- rbind(rep.results,
      method.result(r,"eMLE_b",parp,isb.fit,isb.run$elapsed,isb.run$status,
                    isb.run$error_message,isb.run$warnings))

    ism.run <- run.method({
      z <- N1j.IS(s=s, N1_=Ny[2], N_jk=Nx, nij=nyx,
                  p1.j=p1x, distr="multinomial")
      w <- (1/z$di)/sum(1/z$di)
      list(IS=z, wt=w,
           fit=eMLE(param,x,Ny,Nx,nyx,z$N1j,s,wt=w))
    })
    ism.fit <- if(is.null(ism.run$value)) NULL else ism.run$value$fit
    rep.results <- rbind(rep.results,
      method.result(r,"eMLE_m",parp,ism.fit,ism.run$elapsed,ism.run$status,
                    ism.run$error_message,ism.run$warnings))

    wake.run <- run.method(ATRUE2JK(param=param,x=x,Ni=Ny[2],
                                    nijk=nyx,Nj=Nx,apprx="binom"))
    wake.fit <- wake.run$value
    rep.results <- rbind(rep.results,
      method.result(r,"Wake_b",parp,wake.fit,wake.run$elapsed,wake.run$status,
                    wake.run$error_message,wake.run$warnings))

    wmcem.run <- run.method({
      if(is.null(ISb) || is.null(wake.fit)) stop("Binomial IS or Wakefield failed")
      fit.wMCEM(param,parp,x,Ny,nyx,ISb,wtb,s,wake.fit)
    })
    rep.results <- rbind(rep.results,
      method.result(r,"wMCEM",parp,wmcem.run$value,wmcem.run$elapsed,
                    wmcem.run$status,wmcem.run$error_message,wmcem.run$warnings))

    wnx.run <- run.method(fit.wMLE.Nx(param,parp,x,y,Ny,Nx,nyx))
    rep.results <- rbind(rep.results,
      method.result(r,"wMLE_Nx",parp,wnx.run$value,wnx.run$elapsed,
                    wnx.run$status,wnx.run$error_message,wnx.run$warnings))

    mcrake.run <- run.method({
      if(is.null(ISb)) stop("Binomial IS failed")
      fit.MCrake(param,parp,x,y,Ny,nyx,ISb,wtb)
    })
    rep.results <- rbind(rep.results,
      method.result(r,"MCrake_wMLE",parp,mcrake.run$value,mcrake.run$elapsed,
                    mcrake.run$status,mcrake.run$error_message,mcrake.run$warnings))

    svyx.run <- run.method(fit.svy.calibrated(parp,x,Ny,Nx,nyx,"X"))
    rep.results <- rbind(rep.results,
      method.result(r,"svy_X",parp,svyx.run$value,svyx.run$elapsed,
                    svyx.run$status,svyx.run$error_message,svyx.run$warnings))

    svyyx.run <- run.method(fit.svy.calibrated(parp,x,Ny,Nx,nyx,"YX"))
    rep.results <- rbind(rep.results,
      method.result(r,"svy_YX",parp,svyyx.run$value,svyyx.run$elapsed,
                    svyyx.run$status,svyyx.run$error_message,svyyx.run$warnings))

    results[[r]] <- rep.results
    diagnostics[[r]] <- data.frame(
      replication=r,
      requested_tables=s,
      retained_binomial=if(is.null(ISb)) NA_integer_ else nrow(ISb$N1j),
      retained_multinomial=if(is.null(ism.run$value)) NA_integer_ else
        nrow(ism.run$value$IS$N1j),
      binomial_rejection_fraction=NA_real_,
      multinomial_rejection_fraction=NA_real_,
      binomial_weight_sum=if(is.null(wtb)) NA_real_ else sum(wtb),
      multinomial_weight_sum=if(is.null(ism.run$value)) NA_real_ else
        sum(ism.run$value$wt),
      sample_elapsed=sample.run$elapsed,
      replication_elapsed=unname(proc.time()["elapsed"]-rep.start),
      stringsAsFactors=FALSE)

    checkpoint <- list(settings=settings,
                       population=list(Nyx=Nyx,Nx=Nx,Ny=Ny),
                       initial_sample=dataset$nijk,
                       samples=samples[1:r],
                       results=do.call(rbind,results[1:r]),
                       diagnostics=do.call(rbind,diagnostics[1:r]),
                       completed_replications=r,
                       random_seed=.Random.seed,
                       sessionInfo=sessionInfo())
    saveRDS(checkpoint, checkpoint.file)
    cat("Completed replication", r, "in",
        round(diagnostics[[r]]$replication_elapsed,2), "seconds\n")
  }

  output <- checkpoint
  output$total_elapsed <- unname(proc.time()["elapsed"]-run.start)
  output$completed <- (output$completed_replications==nsim)
  saveRDS(output, results.file)
  output
}


validation.out <- run.validation.2x4(nsim=10, s=1000, seed=1234)

cat("\nTotal elapsed:", round(validation.out$total_elapsed,2), "seconds\n")
print(aggregate(elapsed_time~method,
                data=validation.out$results[validation.out$results$beta_index==0,],
                FUN=function(z)c(mean=mean(z),median=median(z))))
cat("Completed:", validation.out$completed, "\n")
