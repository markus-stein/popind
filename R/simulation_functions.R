paper1.attempt <- function(task, parp, ny, Nyx, Nx, Ny, s,
                           max.zero.rounds, x=seq_along(Nx)){
  J <- length(x)
  if(length(Nx)!=J || nrow(Nyx)!=J)
    stop("Lengths of 'x' and 'Nx' must match the rows of 'Nyx'.")
  assign(".Random.seed",task$seed,envir=.GlobalEnv)
  assign("parp",parp,envir=.GlobalEnv); assign("J",J,envir=.GlobalEnv)
  assign("x",x,envir=.GlobalEnv); assign("y",0:1,envir=.GlobalEnv)
  assign("Nx",Nx,envir=.GlobalEnv); assign("Ny",Ny,envir=.GlobalEnv)

  attempt.seed <- task$seed
  rep.start <- proc.time()["elapsed"]
  pcases <- as.numeric(plogis(parp %*% rbind(1,x)))
  sample.run <- run.method(pop.gen(JK=J,Njk=Nx,ni=ny,prob.real=pcases,
                                   real.pop=Nyx)$nijk)
  nyx <- sample.run$value
  assign("nyx",nyx,envir=.GlobalEnv)
  rep.results <- NULL

  cc.run <- run.method(cc2JK(parp=parp,x=x,Ni=Ny,nijk=nyx))
  cc.fit <- cc.run$value
  rep.results <- rbind(rep.results,method.result(0,"cc",parp,cc.fit,
    cc.run$elapsed,cc.run$status,cc.run$error_message,cc.run$warnings))
  param <- if(is.null(cc.fit)) parp else cc.fit[,"Coef"]
  p1x <- p1gx.logis(param,x,intercept=TRUE)

  isb.failure <- NULL
  isb.start <- proc.time()["elapsed"]
  isb.value <- tryCatch({
    q <- N1j.IS(s=s,N1_=Ny[2],N_jk=Nx,nij=nyx,p1.j=p1x,
                  distr="binomial",max.zero.rounds=max.zero.rounds)
    w <- (1/q$di)/sum(1/q$di)
    list(IS=q,wt=w)
  },complete_IS_rejection=function(e){isb.failure <<- e; NULL})
  isb.elapsed <- unname(proc.time()["elapsed"]-isb.start)
  if(!is.null(isb.failure)){
    return(list(success=FALSE,attempt=task$attempt,proposal="binomial",
      attempt_seed=attempt.seed,case_control_table=nyx,
      elapsed_time=unname(proc.time()["elapsed"]-rep.start),
      rejection_info=unclass(isb.failure)))
  }
  ISb <- isb.value$IS; wtb <- isb.value$wt
  isb.run <- run.method(eMLE(param,x,Ny,Nx,nyx,ISb$N1j,s,wt=wtb))
  isb.run$elapsed <- isb.run$elapsed + isb.elapsed
  rep.results <- rbind(rep.results,method.result(0,"eMLE_b",parp,
    isb.run$value,isb.run$elapsed,isb.run$status,isb.run$error_message,
    isb.run$warnings))

  ism.failure <- NULL
  ism.start <- proc.time()["elapsed"]
  ism.value <- tryCatch({
    q <- N1j.IS(s=s,N1_=Ny[2],N_jk=Nx,nij=nyx,p1.j=p1x,
                 distr="multinomial",max.zero.rounds=max.zero.rounds)
    w <- (1/q$di)/sum(1/q$di)
    list(IS=q,wt=w)
  },complete_IS_rejection=function(e){ism.failure <<- e; NULL})
  ism.elapsed <- unname(proc.time()["elapsed"]-ism.start)
  if(!is.null(ism.failure)){
    return(list(success=FALSE,attempt=task$attempt,proposal="multinomial",
      attempt_seed=attempt.seed,case_control_table=nyx,
      elapsed_time=unname(proc.time()["elapsed"]-rep.start),
      rejection_info=unclass(ism.failure)))
  }
  ism.run <- run.method(eMLE(param,x,Ny,Nx,nyx,ism.value$IS$N1j,s,
                             wt=ism.value$wt))
  ism.run$elapsed <- ism.run$elapsed + ism.elapsed
  rep.results <- rbind(rep.results,method.result(0,"eMLE_m",parp,
    ism.run$value,ism.run$elapsed,ism.run$status,ism.run$error_message,
    ism.run$warnings))

  wake.run <- run.method(ATRUE2JK(param=param,x=x,Ni=Ny[2],nijk=nyx,
                                  Nj=Nx,apprx="binom"))
  wake.fit <- wake.run$value
  rep.results <- rbind(rep.results,method.result(0,"Wake_b",parp,wake.fit,
    wake.run$elapsed,wake.run$status,wake.run$error_message,wake.run$warnings))

  wmcem.run <- run.method({
    if(is.null(ISb)||is.null(wake.fit)) stop("Binomial IS or Wakefield failed")
    fit.wMCEM(param,parp,x,Ny,nyx,ISb,wtb,s,wake.fit)
  })
  rep.results <- rbind(rep.results,method.result(0,"wMCEM",parp,
    wmcem.run$value,wmcem.run$elapsed,wmcem.run$status,
    wmcem.run$error_message,wmcem.run$warnings))

  wnx.run <- run.method(fit.wMLE.Nx(param,parp,x,0:1,Ny,Nx,nyx))
  rep.results <- rbind(rep.results,method.result(0,"wMLE_Nx",parp,
    wnx.run$value,wnx.run$elapsed,wnx.run$status,wnx.run$error_message,
    wnx.run$warnings))

  mcrake.run <- run.method(fit.MCrake(param,parp,x,0:1,Ny,nyx,ISb,wtb,inference=TRUE))
  rep.results <- rbind(rep.results,method.result(0,"MCrake_wMLE",parp,
    mcrake.run$value,mcrake.run$elapsed,mcrake.run$status,
    mcrake.run$error_message,mcrake.run$warnings))

  svyx.run <- run.method(fit.svy.calibrated(parp,x,Ny,Nx,nyx,"X"))
  rep.results <- rbind(rep.results,method.result(0,"svy_X",parp,
    svyx.run$value,svyx.run$elapsed,svyx.run$status,svyx.run$error_message,
    svyx.run$warnings))
  svyyx.run <- run.method(fit.svy.calibrated(parp,x,Ny,Nx,nyx,"YX"))
  rep.results <- rbind(rep.results,method.result(0,"svy_YX",parp,
    svyyx.run$value,svyyx.run$elapsed,svyyx.run$status,
    svyyx.run$error_message,svyyx.run$warnings))

  diagnostics <- data.frame(requested_tables=s,
    retained_binomial=nrow(ISb$N1j),
    retained_multinomial=nrow(ism.value$IS$N1j),
    binomial_weight_sum=sum(wtb),multinomial_weight_sum=sum(ism.value$wt),
    binomial_replacement_rounds=ISb$rejection_info$replacement_rounds,
    multinomial_replacement_rounds=ism.value$IS$rejection_info$replacement_rounds,
    binomial_max_zero_rounds=ISb$rejection_info$max_consecutive_zero_rounds,
    multinomial_max_zero_rounds=
      ism.value$IS$rejection_info$max_consecutive_zero_rounds,
    attempt=task$attempt,sample_elapsed=sample.run$elapsed,
    replication_elapsed=unname(proc.time()["elapsed"]-rep.start))

  list(success=TRUE,attempt=task$attempt,attempt_seed=attempt.seed,
       sample=nyx,results=rep.results,diagnostics=diagnostics)
}

paper1.family.paths <- function(family,scenario.tag,root=code.path){
  allowed <- c("2x4_nonuniform","2x10_uniform","2x10_nonuniform","2x2x2")
  if(!family %in% allowed)
    stop("Unknown family. Expected one of: ",paste(allowed,collapse=", "))
  directory <- file.path(root,"codex","results",
                         paste0("production_",family))
  list(directory=directory,
    master=file.path(directory,paste0("paper1_",family,"_master_settings.rds")),
    population=file.path(directory,paste0("paper1_",scenario.tag,
                                          "_population.rds")),
    checkpoint=file.path(directory,paste0("paper1_",scenario.tag,
                                          "_checkpoint.rds")),
    results=file.path(directory,paste0("paper1_",scenario.tag,"_results.rds")),
    summary=file.path(directory,paste0("paper1_",scenario.tag,"_summary.csv")),
    discarded=file.path(directory,paste0("paper1_",scenario.tag,
                                         "_discarded_attempts.rds")),
    log=file.path(directory,paste0("paper1_",scenario.tag,".log")))
}

paper1.production.spec <- function(family,scenario.tag,J,x,population,beta,
    sample.size,master.seed,attempt.runner="paper1.2xJ.v1",
    methods=c("cc","eMLE_b","eMLE_m","Wake_b","wMCEM","wMLE_Nx",
              "MCrake_wMLE","svy_X","svy_YX"),
    s=10000,nsim=1000,workers=4,max.zero.rounds=3){

  required.population <- c("Nyx","Nx","Ny")
  if(!is.list(population) ||
     !all(required.population %in% names(population)))
    stop("'population' must contain Nyx, Nx, and Ny generated in the main process.")
  if(any(vapply(list(family,scenario.tag,J,x,beta,sample.size,master.seed),
                is.null,logical(1))))
    stop("Scenario settings must be supplied explicitly; historical values are not inferred.")
  if(length(x)!=J || length(population$Nx)!=J || nrow(population$Nyx)!=J)
    stop("J, x, Nx, and the rows of Nyx do not agree.")
  if(!identical(as.numeric(rowSums(population$Nyx)),
                as.numeric(population$Nx)) ||
     !identical(as.numeric(colSums(population$Nyx)),
                as.numeric(population$Ny)))
    stop("Population margins do not agree with Nyx.")
  if(s!=10000) warning("Production requirement is s=10000.")
  if(nsim!=1000) warning("Production requirement is 1000 successful replications.")
  if(workers!=4) warning("Validated production setting is four workers.")
  if(max.zero.rounds!=3) warning("Validated rejection setting is max.zero.rounds=3.")

  list(family=family,scenario_tag=scenario.tag,J=as.integer(J),x=x,
    population=population,beta=beta,sample_size=sample.size,
    s=as.integer(s),nsim=as.integer(nsim),workers=as.integer(workers),
    master_seed=master.seed,seed_plan="L'Ecuyer-CMRG attempt streams v1",
    methods=methods,ordinary_svy=FALSE,max.zero.rounds=max.zero.rounds,
    attempt_runner=attempt.runner,
    statistical_versions=list(multinomial="historical",MCEM="conditional_weights_louis",IS_calibration="corrected_fixed_weight_sandwich"))
}

paper1.prepare.family <- function(spec,paths,family.settings){
  dir.create(paths$directory,showWarnings=FALSE,recursive=TRUE)
  if(file.exists(paths$master)){
    saved <- readRDS(paths$master)
    if(!identical(saved,family.settings))
      stop("Existing family master settings differ; refusing to overwrite them.")
  } else paper1.atomic.saveRDS(family.settings,paths$master)

  population.object <- list(family=spec$family,
    scenario_tag=spec$scenario_tag,beta=spec$beta,
    population=spec$population)
  if(file.exists(paths$population)){
    saved <- readRDS(paths$population)
    if(!identical(saved,population.object))
      stop("Existing fixed population differs; refusing to overwrite it.")
  } else paper1.atomic.saveRDS(population.object,paths$population)
  invisible(paths)
}

paper1.key.settings <- function(spec){
  spec[c("family","scenario_tag","J","x","population","beta","sample_size",
         "s","nsim","workers","master_seed","seed_plan","methods","ordinary_svy",
         "max.zero.rounds","attempt_runner","statistical_versions")]
}

paper1.settings.differences <- function(saved,requested){
  keys <- union(names(saved),names(requested))
  keys[!vapply(keys,function(key)
    identical(saved[[key]],requested[[key]]),logical(1))]
}

paper1.atomic.saveRDS <- function(object,file){
  directory <- dirname(file)
  dir.create(directory,showWarnings=FALSE,recursive=TRUE)
  temporary <- tempfile(pattern=paste0(basename(file),"."),
                        tmpdir=directory,fileext=".tmp")
  backup <- paste0(file,".previous")
  on.exit(if(file.exists(temporary)) unlink(temporary),add=TRUE)
  saveRDS(object,temporary)
  verified <- readRDS(temporary)
  if(!identical(object,verified)) stop("Temporary checkpoint verification failed.")

  if(file.exists(backup)) unlink(backup)
  if(file.exists(file) && !file.rename(file,backup))
    stop("Could not move the active checkpoint to its backup name.")
  if(!file.rename(temporary,file)){
    if(file.exists(backup)) file.rename(backup,file)
    stop("Could not activate the verified temporary checkpoint.")
  }
  if(file.exists(backup)) unlink(backup)
  invisible(file)
}

paper1.recover.checkpoint <- function(file){
  backup <- paste0(file,".previous")
  if(!file.exists(file) && file.exists(backup)){
    if(!file.rename(backup,file))
      stop("Checkpoint backup exists but could not be restored: ",backup)
  }
  if(!file.exists(file)) return(NULL)
  readRDS(file)
}

paper1.initial.seed <- function(master.seed){
  old.kind <- RNGkind()
  old.seed <- if(exists(".Random.seed",.GlobalEnv,inherits=FALSE))
    get(".Random.seed",.GlobalEnv) else NULL
  on.exit({
    do.call(RNGkind,as.list(old.kind))
    if(is.null(old.seed)){
      if(exists(".Random.seed",.GlobalEnv,inherits=FALSE))
        rm(".Random.seed",envir=.GlobalEnv)
    } else assign(".Random.seed",old.seed,envir=.GlobalEnv)
  })
  RNGkind("L'Ecuyer-CMRG")
  set.seed(master.seed)
  .Random.seed
}

paper1.make.tasks <- function(first.attempt,first.seed,n){
  tasks <- vector("list",n)
  seed <- first.seed
  for(i in seq_len(n)){
    tasks[[i]] <- list(attempt=first.attempt+i-1L,seed=seed)
    seed <- parallel::nextRNGStream(seed)
  }
  list(tasks=tasks,next_attempt=first.attempt+n,next_seed=seed)
}

paper1.empty.state <- function(spec){
  list(settings=paper1.key.settings(spec),population=spec$population,
    samples=list(),replication_seeds=list(),discarded_attempts=list(),
    results=list(),diagnostics=list(),completed_replications=0L,
    total_attempts=0L,next_attempt=1L,
    next_attempt_seed=paper1.initial.seed(spec$master_seed),
    checkpoint_batches=0L,cumulative_elapsed=0,completed=FALSE)
}

paper1.checkpoint.object <- function(state,spec){
  r <- state$completed_replications
  result.rows <- if(r>0) do.call(rbind,state$results) else NULL
  diagnostic.rows <- if(r>0) do.call(rbind,state$diagnostics) else NULL
  if(!is.null(result.rows)) row.names(result.rows) <- NULL
  if(!is.null(diagnostic.rows)) row.names(diagnostic.rows) <- NULL
  list(settings=state$settings,population=state$population,
    samples=state$samples,replication_seeds=state$replication_seeds,
    discarded_attempts=state$discarded_attempts,
    total_attempts=state$total_attempts,next_attempt=state$next_attempt,
    next_attempt_seed=state$next_attempt_seed,
    results=result.rows,diagnostics=diagnostic.rows,
    completed_replications=r,checkpoint_batches=state$checkpoint_batches,
    cumulative_elapsed=state$cumulative_elapsed,
    completed=(r>=spec$nsim),sessionInfo=sessionInfo())
}

paper1.restore.state <- function(checkpoint,spec){
  differences <- paper1.settings.differences(
    checkpoint$settings,paper1.key.settings(spec))
  if(length(differences)>0)
    stop("Checkpoint settings do not match requested scenario: ",
         paste(differences,collapse=", "))
  r <- checkpoint$completed_replications
  split.rows <- function(z){
    if(r==0 || is.null(z)) return(list())
    split(z,z$replication)
  }
  list(settings=checkpoint$settings,population=checkpoint$population,
    samples=checkpoint$samples,replication_seeds=checkpoint$replication_seeds,
    discarded_attempts=checkpoint$discarded_attempts,
    results=split.rows(checkpoint$results),
    diagnostics=split.rows(checkpoint$diagnostics),
    completed_replications=r,total_attempts=checkpoint$total_attempts,
    next_attempt=checkpoint$next_attempt,
    next_attempt_seed=checkpoint$next_attempt_seed,
    checkpoint_batches=checkpoint$checkpoint_batches,
    cumulative_elapsed=checkpoint$cumulative_elapsed,
    completed=checkpoint$completed)
}

paper1.write.state <- function(state,spec,paths){
  checkpoint <- paper1.checkpoint.object(state,spec)
  paper1.atomic.saveRDS(checkpoint,paths$checkpoint)
  paper1.atomic.saveRDS(state$discarded_attempts,paths$discarded)
  invisible(checkpoint)
}

paper1.finalize.state <- function(state,spec,paths){
  output <- paper1.checkpoint.object(state,spec)
  output$total_elapsed <- state$cumulative_elapsed
  output$summary <- summarise.results(output$results)
  paper1.atomic.saveRDS(output,paths$results)
  write.csv(output$summary,paths$summary,row.names=FALSE)
  output
}

paper1.log <- function(paths,...){
  line <- paste(format(Sys.time(),"%Y-%m-%d %H:%M:%S"),...)
  cat(line,"\n",file=paths$log,append=TRUE)
  cat(line,"\n")
}

paper1.timing.report <- function(output,workers=output$settings$workers){
  results <- output$results
  diagnostics <- output$diagnostics
  successful <- output$completed_replications
  discarded <- output$discarded_attempts
  proposal <- if(length(discarded)>0)
    table(factor(vapply(discarded,function(z) z$proposal,character(1)),
                 levels=c("binomial","multinomial"))) else
    setNames(c(0L,0L),c("binomial","multinomial"))
  elapsed <- if(!is.null(output$this_run_elapsed)) output$this_run_elapsed else
    output$total_elapsed
  task.elapsed <- sum(diagnostics$replication_elapsed,na.rm=TRUE)
  if(length(discarded)>0)
    task.elapsed <- task.elapsed+sum(vapply(discarded,function(z)
      z$elapsed_time,numeric(1)),na.rm=TRUE)
  list(total_elapsed=elapsed,
    projected_1000_seconds=if(successful>0) elapsed/successful*1000 else NA_real_,
    attempted=output$total_attempts,successful=successful,
    discarded_binomial=unname(proposal["binomial"]),
    discarded_multinomial=unname(proposal["multinomial"]),
    method_errors=aggregate(status~method,results,function(z) sum(z=="error"),
                            na.action=na.pass),
    method_warning_rows=aggregate(warnings~method,results,
      function(z) sum(nzchar(z)),na.action=na.pass),
    finite_estimates=aggregate(estimate~method,results,
      function(z) sum(is.finite(z)),na.action=na.pass),
    approximate_worker_utilization=if(elapsed>0)
      task.elapsed/(elapsed*workers) else NA_real_)
}

run.paper1.resumable <- function(spec,paths,attempt.fun=paper1.attempt,
    worker.load.fun=paper1.worker.load,worker.load.args=list(code.path=code.path),
    resume=TRUE,stop.after=NULL){

  dir.create(paths$directory,showWarnings=FALSE,recursive=TRUE)
  checkpoint <- if(resume) paper1.recover.checkpoint(paths$checkpoint) else NULL
  if(!resume && file.exists(paths$checkpoint))
    stop("Checkpoint exists and resume=FALSE; refusing to overwrite it.")
  if(is.null(checkpoint)){
    state <- paper1.empty.state(spec)
  } else{
    state <- paper1.restore.state(checkpoint,spec)
    paper1.log(paths,"Resuming",spec$scenario_tag,"with",
      state$completed_replications,"successful replications; next attempt",
      state$next_attempt)
  }
  target <- spec$nsim
  if(!is.null(stop.after)) target <- min(target,as.integer(stop.after))
  if(state$completed_replications>=target){
    if(state$completed_replications>=spec$nsim)
      return(paper1.finalize.state(state,spec,paths))
    return(paper1.checkpoint.object(state,spec))
  }

  cl <- parallel::makePSOCKcluster(spec$workers)
  on.exit(parallel::stopCluster(cl),add=TRUE)
  do.call(parallel::clusterCall,c(list(cl=cl,fun=worker.load.fun),
                                  worker.load.args))
  run.start <- proc.time()["elapsed"]
  run.base.elapsed <- state$cumulative_elapsed
  attempt.args <- list(parp=spec$beta,ny=spec$sample_size,
    Nyx=spec$population$Nyx,Nx=spec$population$Nx,Ny=spec$population$Ny,
    s=spec$s,max.zero.rounds=spec$max.zero.rounds,x=spec$x)

  while(state$completed_replications<target){
    batch.n <- min(spec$workers,target-state$completed_replications)
    batch.plan <- paper1.make.tasks(state$next_attempt,
                                    state$next_attempt_seed,batch.n)
    job <- list(attempt.fun=attempt.fun,attempt.args=attempt.args)
    batch <- parallel::parLapply(cl,batch.plan$tasks,function(task,job)
      do.call(job$attempt.fun,c(list(task=task),job$attempt.args)),job=job)

    for(answer in batch){
      state$total_attempts <- answer$attempt
      if(!answer$success){
        answer$intended_replication <- state$completed_replications+1L
        state$discarded_attempts[[length(state$discarded_attempts)+1L]] <- answer
      } else{
        r <- state$completed_replications+1L
        answer$results$replication <- r
        answer$diagnostics$replication <- r
        state$results[[r]] <- answer$results
        state$diagnostics[[r]] <- answer$diagnostics
        state$samples[[r]] <- answer$sample
        state$replication_seeds[[r]] <- answer$attempt_seed
        state$completed_replications <- r
        paper1.log(paths,"Scenario",spec$scenario_tag,"attempt",answer$attempt,
                   "successful replication",r,"of",spec$nsim)
      }
    }
    state$next_attempt <- batch.plan$next_attempt
    state$next_attempt_seed <- batch.plan$next_seed
    state$checkpoint_batches <- state$checkpoint_batches+1L
    state$cumulative_elapsed <- run.base.elapsed+
      unname(proc.time()["elapsed"]-run.start)
    state$completed <- state$completed_replications>=spec$nsim
    paper1.write.state(state,spec,paths)
  }

  elapsed <- unname(proc.time()["elapsed"]-run.start)
  if(state$completed_replications>=spec$nsim)
    return(paper1.finalize.state(state,spec,paths))
  answer <- paper1.checkpoint.object(state,spec)
  answer$this_run_elapsed <- elapsed
  answer
}

fit.wMLE.2x2x2 <- function(param,parp,xz,Ny,Nmargin,nyx,calib=FALSE){
  old.x <- get("x",.GlobalEnv)
  on.exit(assign("x",old.x,envir=.GlobalEnv),add=TRUE)
  assign("x",seq_len(nrow(xz)),envir=.GlobalEnv)
  data_svy <- data.to.units(y=0:1,x=xz,Ny=Ny,nyx=nyx)
  aux <- nlm(minuslw,p=param,x=xz,Ny=Ny,Nx=Nmargin,nyx=nyx,
             data_svy=data_svy,deriv=TRUE,calib=calib,hessian=TRUE)
  covUw <- lw(param=aux$estimate,x=xz,Ny=Ny,Nx=Nmargin,nyx=nyx,
              data_svy=data_svy,deriv=TRUE,calib=calib)$covU
  invinfo <- solve(aux$hessian)
  sandcov <- invinfo %*% covUw %*% invinfo
  se <- sqrt(diag(sandcov))
  cover <- parp>=aux$estimate-1.96*se & parp<=aux$estimate+1.96*se
  cbind(Coef=aux$estimate,SE=se,Cover=cover)
}

fit.MCrake.2x2x2 <- function(param,parp,xz,Ny,nyx,ISb,wtb,inference=TRUE){
  old.x <- get("x",.GlobalEnv)
  on.exit(assign("x",old.x,envir=.GlobalEnv),add=TRUE)
  assign("x",seq_len(nrow(xz)),envir=.GlobalEnv)
  data_svy <- data.to.units(y=0:1,x=xz,Ny=Ny,nyx=nyx)
  data_svy_count <- data.to.counts(x=xz,y=0:1,Ny=Ny,nyx=nyx)
  xy <- paste(data_svy_count$x,data_svy_count$z,data_svy_count$y,sep="")
  NxyMC <- colSums(cbind(ISb$N1j,ISb$N_jk-ISb$N1j)*wtb)
  cw <- paper1.cell.calibration.weights(data_svy_count$counts,NxyMC,xy)
  cw_cases <- cw[data_svy_count$y==1]
  cw_controls <- cw[data_svy_count$y==0]
  data_svy_new <- as.data.frame(data_svy)
  data_svy_new$w <- c(
    cw_cases[match(paste0(data_svy_new$x[data_svy_new$y==1],
                          data_svy_new$z[data_svy_new$y==1]),
                   paste0(xz[,1],xz[,2]))],
    cw_controls[match(paste0(data_svy_new$x[data_svy_new$y==0],
                             data_svy_new$z[data_svy_new$y==0]),
                      paste0(xz[,1],xz[,2]))])
  aux <- nlm(minuslw,p=param,x=xz,Ny=Ny,nyx=nyx,
             data_svy=data_svy_new,deriv=TRUE,hessian=TRUE)
  if(!inference) return(cbind(Coef=aux$estimate, SE=NA_real_, Cover=NA_real_))
  covUw <- lw(param=aux$estimate,x=xz,Ny=Ny,nyx=nyx,
              data_svy=data_svy_new,deriv=TRUE)$covU
  invinfo <- solve(aux$hessian)
  sandcov <- invinfo %*% covUw %*% invinfo
  se <- sqrt(diag(sandcov))
  cover <- parp>=aux$estimate-1.96*se & parp<=aux$estimate+1.96*se
  cbind(Coef=aux$estimate,SE=se,Cover=cover)
}

fit.svy.joint.2x2x2 <- function(parp,xz,Ny,Nxz,nyx,include.y=FALSE){
  data_svy <- as.data.frame(data.to.units(y=0:1,x=xz,Ny=Ny,nyx=nyx))
  data_svy$yf <- factor(data_svy$y)
  data_svy$xzf <- factor(paste0(data_svy$x,data_svy$z),
                         levels=paste0(xz[,1],xz[,2]))
  design <- survey::svydesign(id=~1,strata=~yf,weights=~w,data=data_svy)
  pop.xz <- as.numeric(Nxz)
  names(pop.xz) <- paste0("xzf",levels(data_svy$xzf))
  pop.xz[1] <- sum(pop.xz)
  names(pop.xz)[1] <- "(Intercept)"
  if(include.y){
    pop <- c(pop.xz,yf1=unname(Ny[2]))
    design <- survey::calibrate(design,~xzf+yf,population=pop,
                                bounds=c(1e-4,Inf))
  } else design <- survey::calibrate(design,~xzf,population=pop.xz,
                                      bounds=c(1e-4,Inf))
  fit <- survey::svyglm(y~x+z,design=design,family=quasibinomial)
  ci <- confint(fit)
  cover <- parp>=ci[,1] & parp<=ci[,2]
  cbind(Coef=coef(fit),SE=summary(fit)$coefficients[,2],Cover=cover)
}

fit.svy.separate.2x2x2 <- function(parp,xz,Ny,Nx,Nz,nyx){
  old.parp <- if(exists("parp",.GlobalEnv,inherits=FALSE))
    get("parp",.GlobalEnv) else NULL
  on.exit(if(is.null(old.parp)) rm("parp",envir=.GlobalEnv) else
    assign("parp",old.parp,envir=.GlobalEnv),add=TRUE)
  assign("parp",parp,envir=.GlobalEnv)
  fits <- svy2JK(xz=xz,Ni=Ny,nijk=nyx,Nj=Nx,Nk=Nz)
  fit <- fits[,(ncol(fits)-2):ncol(fits),drop=FALSE]
  colnames(fit) <- c("Coef","SE","Cover")
  fit
}

paper1.attempt.2x2x2 <- function(task,parp,ny,Nyx,Nxz,Nx,Nz,Ny,s,
                                 max.zero.rounds,xz){
  J <- nrow(xz)
  assign(".Random.seed",task$seed,envir=.GlobalEnv)
  assign("parp",parp,envir=.GlobalEnv); assign("J",J,envir=.GlobalEnv)
  assign("x",xz,envir=.GlobalEnv); assign("y",0:1,envir=.GlobalEnv)
  assign("Nx",Nx,envir=.GlobalEnv); assign("Nz",Nz,envir=.GlobalEnv)
  assign("Nxz",Nxz,envir=.GlobalEnv); assign("Ny",Ny,envir=.GlobalEnv)
  attempt.seed <- task$seed
  rep.start <- proc.time()["elapsed"]
  pcases <- as.numeric(plogis(cbind(1,xz)%*%parp))
  sample.run <- run.method(pop.gen(JK=J,Njk=Nxz,ni=ny,prob.real=pcases,
                                   real.pop=Nyx)$nijk)
  nyx <- sample.run$value
  assign("nyx",nyx,envir=.GlobalEnv)
  rep.results <- NULL
  add <- function(name,run)
    method.result(0,name,parp,run$value,run$elapsed,run$status,
                  run$error_message,run$warnings)

  cc.run <- run.method(cc2JK(parp=parp,x=xz,Ni=Ny,nijk=nyx))
  rep.results <- rbind(rep.results,add("cc",cc.run))
  param <- if(is.null(cc.run$value)) parp else cc.run$value[,"Coef"]
  p1x <- p1gx.logis(param,xz,intercept=TRUE)

  make.IS <- function(proposal){
    failure <- NULL
    start <- proc.time()["elapsed"]
    value <- tryCatch({
      q <- N1j.IS(s=s,N1_=Ny[2],N_jk=Nxz,nij=nyx,p1.j=p1x,
                  distr=proposal,max.zero.rounds=max.zero.rounds)
      list(IS=q,wt=(1/q$di)/sum(1/q$di))
    },complete_IS_rejection=function(e){failure <<- e; NULL})
    list(value=value,failure=failure,
         elapsed=unname(proc.time()["elapsed"]-start))
  }
  isb <- make.IS("binomial")
  if(!is.null(isb$failure)) return(list(success=FALSE,attempt=task$attempt,
    proposal="binomial",attempt_seed=attempt.seed,case_control_table=nyx,
    elapsed_time=unname(proc.time()["elapsed"]-rep.start),
    rejection_info=unclass(isb$failure)))
  ISb <- isb$value$IS; wtb <- isb$value$wt
  isb.run <- run.method(eMLE(param,xz,Ny,Nxz,nyx,ISb$N1j,s,wt=wtb))
  isb.run$elapsed <- isb.run$elapsed+isb$elapsed
  rep.results <- rbind(rep.results,add("eMLE_b",isb.run))

  ism <- make.IS("multinomial")
  if(!is.null(ism$failure)) return(list(success=FALSE,attempt=task$attempt,
    proposal="multinomial",attempt_seed=attempt.seed,case_control_table=nyx,
    elapsed_time=unname(proc.time()["elapsed"]-rep.start),
    rejection_info=unclass(ism$failure)))
  ism.run <- run.method(eMLE(param,xz,Ny,Nxz,nyx,ism$value$IS$N1j,s,
                             wt=ism$value$wt))
  ism.run$elapsed <- ism.run$elapsed+ism$elapsed
  rep.results <- rbind(rep.results,add("eMLE_m",ism.run))

  wake.run <- run.method(ATRUE2JK(param=param,x=xz,Ni=Ny,nijk=nyx,
                                  Nj=Nxz,apprx="binom"))
  rep.results <- rbind(rep.results,add("Wake_b",wake.run))
  wmcem.run <- run.method({
    if(is.null(wake.run$value)) stop("Wakefield failed")
    fit.wMCEM(param,parp,xz,Ny,nyx,ISb,wtb,s,wake.run$value)
  })
  rep.results <- rbind(rep.results,add("wMCEM",wmcem.run))
  ipf.margin <- c(ipf_2way(obscol=Nx,obsrow=Nz)$fitted.table)
  ipf.run <- run.method(fit.wMLE.2x2x2(param,parp,xz,Ny,ipf.margin,nyx))
  rep.results <- rbind(rep.results,add("wMLE_IPF_NxNz",ipf.run))
  joint.run <- run.method(fit.wMLE.2x2x2(param,parp,xz,Ny,Nxz,nyx,TRUE))
  rep.results <- rbind(rep.results,add("wMLE_Nxz",joint.run))
  rake.run <- run.method(fit.MCrake.2x2x2(param,parp,xz,Ny,nyx,ISb,wtb,inference=TRUE))
  rep.results <- rbind(rep.results,add("MCrake_wMLE",rake.run))
  sxz.run <- run.method(fit.svy.joint.2x2x2(parp,xz,Ny,Nxz,nyx,FALSE))
  rep.results <- rbind(rep.results,add("svy_XZ",sxz.run))
  syxz.run <- run.method(fit.svy.joint.2x2x2(parp,xz,Ny,Nxz,nyx,TRUE))
  rep.results <- rbind(rep.results,add("svy_YXZ_joint",syxz.run))
  sep.run <- run.method(fit.svy.separate.2x2x2(parp,xz,Ny,Nx,Nz,nyx))
  rep.results <- rbind(rep.results,add("svy_YXZ_separate",sep.run))

  diagnostics <- data.frame(requested_tables=s,
    retained_binomial=nrow(ISb$N1j),
    retained_multinomial=nrow(ism$value$IS$N1j),
    binomial_weight_sum=sum(wtb),multinomial_weight_sum=sum(ism$value$wt),
    binomial_replacement_rounds=ISb$rejection_info$replacement_rounds,
    multinomial_replacement_rounds=ism$value$IS$rejection_info$replacement_rounds,
    binomial_max_zero_rounds=ISb$rejection_info$max_consecutive_zero_rounds,
    multinomial_max_zero_rounds=
      ism$value$IS$rejection_info$max_consecutive_zero_rounds,
    attempt=task$attempt,sample_elapsed=sample.run$elapsed,
    replication_elapsed=unname(proc.time()["elapsed"]-rep.start))
  list(success=TRUE,attempt=task$attempt,attempt_seed=attempt.seed,
       sample=nyx,results=rep.results,diagnostics=diagnostics)
}

run.paper1.2x2x2.resumable <- function(spec,paths,resume=TRUE,stop.after=NULL){
  checkpoint <- if(resume) paper1.recover.checkpoint(paths$checkpoint) else NULL
  if(!resume && file.exists(paths$checkpoint))
    stop("Checkpoint exists and resume=FALSE; refusing to overwrite it.")
  state <- if(is.null(checkpoint)) paper1.empty.state(spec) else
    paper1.restore.state(checkpoint,spec)
  target <- if(is.null(stop.after)) spec$nsim else min(spec$nsim,stop.after)
  if(state$completed_replications>=target)
    return(paper1.checkpoint.object(state,spec))
  cl <- parallel::makePSOCKcluster(spec$workers)
  on.exit(parallel::stopCluster(cl),add=TRUE)
  parallel::clusterCall(cl,paper1.worker.load.2x2x2,code.path=code.path)
  run.start <- proc.time()["elapsed"]
  run.base.elapsed <- state$cumulative_elapsed
  args <- c(list(parp=spec$beta,ny=spec$sample_size,s=spec$s,
                 max.zero.rounds=spec$max.zero.rounds,xz=spec$x),
            spec$population[c("Nyx","Nxz","Nx","Nz","Ny")])
  while(state$completed_replications<target){
    batch.n <- min(spec$workers,target-state$completed_replications)
    plan <- paper1.make.tasks(state$next_attempt,state$next_attempt_seed,batch.n)
    job <- list(args=args)
    batch <- parallel::parLapply(cl,plan$tasks,function(task,job)
      do.call(paper1.attempt.2x2x2,c(list(task=task),job$args)),job=job)
    for(answer in batch){
      state$total_attempts <- answer$attempt
      if(!answer$success){
        answer$intended_replication <- state$completed_replications+1L
        state$discarded_attempts[[length(state$discarded_attempts)+1L]] <- answer
      } else{
        r <- state$completed_replications+1L
        answer$results$replication <- r
        answer$diagnostics$replication <- r
        state$results[[r]] <- answer$results
        state$diagnostics[[r]] <- answer$diagnostics
        state$samples[[r]] <- answer$sample
        state$replication_seeds[[r]] <- answer$attempt_seed
        state$completed_replications <- r
        if(r%%100L==0L || r==target || r==spec$nsim){
          discarded <- if(length(state$discarded_attempts))
            table(factor(vapply(state$discarded_attempts,
              function(z) z$proposal,""),
              levels=c("binomial","multinomial"))) else c(0L,0L)
          rows <- do.call(rbind,state$results)
          paper1.log(paths,"Scenario",spec$scenario_tag,
            "successes",r,"attempts",state$total_attempts,
            "IS discards binomial",discarded[1],"multinomial",discarded[2],
            "method errors",sum(rows$status=="error"),
            "finite estimates",sum(is.finite(rows$estimate)),
            "elapsed seconds",round(run.base.elapsed+
              unname(proc.time()["elapsed"]-run.start),2))
        }
      }
    }
    state$next_attempt <- plan$next_attempt
    state$next_attempt_seed <- plan$next_seed
    state$checkpoint_batches <- state$checkpoint_batches+1L
    state$cumulative_elapsed <- run.base.elapsed+
      unname(proc.time()["elapsed"]-run.start)
    paper1.write.state(state,spec,paths)
  }
  if(state$completed_replications>=spec$nsim)
    return(paper1.finalize.state(state,spec,paths))
  answer <- paper1.checkpoint.object(state,spec)
  answer$this_run_elapsed <- unname(proc.time()["elapsed"]-run.start)
  answer
}

run.production.scenario <- function(scenario, parp, ny, Nyx, Nx, Ny,
                                    nsim=1000, s=10000,
                                    max.zero.rounds=3){
  tag <- scenario$tag
  checkpoint.file <- file.path(production.path,
    paste0("paper1_2x4_prod_",tag,"_checkpoint.rds"))
  results.file <- file.path(production.path,
    paste0("paper1_2x4_prod_",tag,"_results.rds"))
  summary.file <- file.path(production.path,
    paste0("paper1_2x4_prod_",tag,"_summary.csv"))

  assign("parp",parp,envir=.GlobalEnv); assign("J",4,envir=.GlobalEnv)
  assign("x",1:4,envir=.GlobalEnv); assign("y",0:1,envir=.GlobalEnv)
  assign("Nx",Nx,envir=.GlobalEnv); assign("Ny",Ny,envir=.GlobalEnv)

  settings <- list(master_seed=1234, scenario=scenario$order, tag=tag,
    nsim=nsim, s=s, J=4, N=10000, x=1:4, y=0:1, sample_size=ny,
    beta=parp, methods=c("cc","eMLE_b","eMLE_m","Wake_b","wMCEM",
      "wMLE_Nx","MCrake_wMLE","svy_X","svy_YX"),
    multinomial_version="historical", MCEM_version="conditional_weights_louis", IS_calibration_version="corrected_fixed_weight_sandwich",
    ordinary_svy=FALSE, serial=TRUE,
    max.zero.rounds=max.zero.rounds,
    scenario_start_seed=.Random.seed)
  results <- vector("list",nsim); samples <- vector("list",nsim)
  diagnostics <- vector("list",nsim); replication_seeds <- vector("list",nsim)
  discarded.attempts <- list()
  run.start <- proc.time()["elapsed"]
  pcases <- as.numeric(plogis(parp %*% rbind(1,1:4)))

  # Resume only this run's own checkpoint; finished scenarios preserve the RNG handoff.
  cumulative.elapsed <- 0
  if(file.exists(checkpoint.file)) {
    previous <- readRDS(checkpoint.file)
    checkpoint <- previous
    if(!identical(previous$settings,settings) ||
       !identical(previous$population$Nyx,Nyx)) stop("Uniform checkpoint inputs/settings differ")
    r <- previous$completed_replications
    attempt <- previous$total_attempts
    if(r<0L || r>nsim || length(previous$samples)!=r) stop("Invalid uniform checkpoint")
    results <- split(previous$results,previous$results$replication)
    samples <- previous$samples
    replication_seeds <- previous$replication_seeds
    diagnostics <- split(previous$diagnostics,previous$diagnostics$replication)
    discarded.attempts <- previous$discarded_attempts
    assign(".Random.seed",previous$random_seed,envir=.GlobalEnv)
    if(!is.null(previous$cumulative_elapsed)) cumulative.elapsed <- previous$cumulative_elapsed
  } else r <- attempt <- 0L
  while(r < nsim){
    attempt <- attempt + 1L
    cat("Scenario",scenario$order,tag,"attempt",attempt,
        "successful replication",r+1L,"of",nsim,"\n")
    attempt.seed <- .Random.seed
    rep.start <- proc.time()["elapsed"]
    sample.run <- run.method(pop.gen(JK=4,Njk=Nx,ni=ny,prob.real=pcases,
                                     real.pop=Nyx)$nijk)
    nyx <- sample.run$value
    assign("nyx",nyx,envir=.GlobalEnv)
    rep.results <- NULL

    cc.run <- run.method(cc2JK(parp=parp,x=1:4,Ni=Ny,nijk=nyx))
    cc.fit <- cc.run$value
    rep.results <- rbind(rep.results,method.result(r,"cc",parp,cc.fit,
      cc.run$elapsed,cc.run$status,cc.run$error_message,cc.run$warnings))
    param <- if(is.null(cc.fit)) parp else cc.fit[,"Coef"]
    p1x <- p1gx.logis(param,1:4,intercept=TRUE)

    ISb <- NULL; wtb <- NULL
    isb.failure <- NULL
    isb.start <- proc.time()["elapsed"]
    isb.value <- tryCatch({
      q <- N1j.IS(s=s,N1_=Ny[2],N_jk=Nx,nij=nyx,p1.j=p1x,
                    distr="binomial",max.zero.rounds=max.zero.rounds)
      w <- (1/q$di)/sum(1/q$di)
      list(IS=q,wt=w)
    },complete_IS_rejection=function(e){isb.failure <<- e; NULL})
    isb.elapsed <- unname(proc.time()["elapsed"]-isb.start)
    if(!is.null(isb.failure)){
      discarded.attempts[[length(discarded.attempts)+1L]] <- list(
        attempt=attempt,intended_replication=r+1L,proposal="binomial",
        attempt_seed=attempt.seed,case_control_table=nyx,
        elapsed_time=unname(proc.time()["elapsed"]-rep.start),
        rejection_info=unclass(isb.failure))
      next
    }
    ISb <- isb.value$IS; wtb <- isb.value$wt
    isb.run <- run.method(eMLE(param,1:4,Ny,Nx,nyx,ISb$N1j,s,wt=wtb))
    isb.run$elapsed <- isb.run$elapsed + isb.elapsed
    isb.fit <- isb.run$value
    rep.results <- rbind(rep.results,method.result(r,"eMLE_b",parp,isb.fit,
      isb.run$elapsed,isb.run$status,isb.run$error_message,isb.run$warnings))

    ism.failure <- NULL
    ism.start <- proc.time()["elapsed"]
    ism.value <- tryCatch({
      q <- N1j.IS(s=s,N1_=Ny[2],N_jk=Nx,nij=nyx,p1.j=p1x,
                   distr="multinomial",max.zero.rounds=max.zero.rounds)
      w <- (1/q$di)/sum(1/q$di)
      list(IS=q,wt=w)
    },complete_IS_rejection=function(e){ism.failure <<- e; NULL})
    ism.elapsed <- unname(proc.time()["elapsed"]-ism.start)
    if(!is.null(ism.failure)){
      discarded.attempts[[length(discarded.attempts)+1L]] <- list(
        attempt=attempt,intended_replication=r+1L,proposal="multinomial",
        attempt_seed=attempt.seed,case_control_table=nyx,
        elapsed_time=unname(proc.time()["elapsed"]-rep.start),
        rejection_info=unclass(ism.failure))
      next
    }
    ism.run <- run.method(eMLE(param,1:4,Ny,Nx,nyx,ism.value$IS$N1j,s,
                               wt=ism.value$wt))
    ism.run$elapsed <- ism.run$elapsed + ism.elapsed
    ism.fit <- ism.run$value
    rep.results <- rbind(rep.results,method.result(r,"eMLE_m",parp,ism.fit,
      ism.run$elapsed,ism.run$status,ism.run$error_message,ism.run$warnings))

    r <- r + 1L
    rep.results$replication <- r
    replication_seeds[[r]] <- attempt.seed
    samples[[r]] <- nyx

    wake.run <- run.method(ATRUE2JK(param=param,x=1:4,Ni=Ny[2],nijk=nyx,
                                    Nj=Nx,apprx="binom"))
    wake.fit <- wake.run$value
    rep.results <- rbind(rep.results,method.result(r,"Wake_b",parp,wake.fit,
      wake.run$elapsed,wake.run$status,wake.run$error_message,wake.run$warnings))

    wmcem.run <- run.method({
      if(is.null(ISb)||is.null(wake.fit)) stop("Binomial IS or Wakefield failed")
      fit.wMCEM(param,parp,1:4,Ny,nyx,ISb,wtb,s,wake.fit)
    })
    rep.results <- rbind(rep.results,method.result(r,"wMCEM",parp,
      wmcem.run$value,wmcem.run$elapsed,wmcem.run$status,
      wmcem.run$error_message,wmcem.run$warnings))

    wnx.run <- run.method(fit.wMLE.Nx(param,parp,1:4,0:1,Ny,Nx,nyx))
    rep.results <- rbind(rep.results,method.result(r,"wMLE_Nx",parp,
      wnx.run$value,wnx.run$elapsed,wnx.run$status,wnx.run$error_message,
      wnx.run$warnings))

    mcrake.run <- run.method({
      if(is.null(ISb)) stop("Binomial IS failed")
      fit.MCrake(param,parp,1:4,0:1,Ny,nyx,ISb,wtb,inference=TRUE)
    })
    rep.results <- rbind(rep.results,method.result(r,"MCrake_wMLE",parp,
      mcrake.run$value,mcrake.run$elapsed,mcrake.run$status,
      mcrake.run$error_message,mcrake.run$warnings))

    svyx.run <- run.method(fit.svy.calibrated(parp,1:4,Ny,Nx,nyx,"X"))
    rep.results <- rbind(rep.results,method.result(r,"svy_X",parp,
      svyx.run$value,svyx.run$elapsed,svyx.run$status,svyx.run$error_message,
      svyx.run$warnings))
    svyyx.run <- run.method(fit.svy.calibrated(parp,1:4,Ny,Nx,nyx,"YX"))
    rep.results <- rbind(rep.results,method.result(r,"svy_YX",parp,
      svyyx.run$value,svyyx.run$elapsed,svyyx.run$status,
      svyyx.run$error_message,svyyx.run$warnings))

    results[[r]] <- rep.results
    diagnostics[[r]] <- data.frame(replication=r,requested_tables=s,
      retained_binomial=if(is.null(ISb)) NA_integer_ else nrow(ISb$N1j),
      retained_multinomial=nrow(ism.value$IS$N1j),
      binomial_weight_sum=if(is.null(wtb)) NA_real_ else sum(wtb),
      multinomial_weight_sum=sum(ism.value$wt),
      binomial_replacement_rounds=ISb$rejection_info$replacement_rounds,
      multinomial_replacement_rounds=ism.value$IS$rejection_info$replacement_rounds,
      binomial_max_zero_rounds=ISb$rejection_info$max_consecutive_zero_rounds,
      multinomial_max_zero_rounds=ism.value$IS$rejection_info$max_consecutive_zero_rounds,
      attempt=attempt,sample_elapsed=sample.run$elapsed,
      replication_elapsed=unname(proc.time()["elapsed"]-rep.start))
    checkpoint <- list(settings=settings,
      population=list(Nyx=Nyx,Nx=Nx,Ny=Ny),samples=samples[1:r],
      replication_seeds=replication_seeds[1:r],
      discarded_attempts=discarded.attempts,total_attempts=attempt,
      results=do.call(rbind,results[1:r]),
      diagnostics=do.call(rbind,diagnostics[1:r]),completed_replications=r,
      random_seed=.Random.seed,sessionInfo=sessionInfo(),
      cumulative_elapsed=cumulative.elapsed+unname(proc.time()["elapsed"]-run.start))
    saveRDS(checkpoint,checkpoint.file)
  }
  output <- checkpoint
  output$total_elapsed <- cumulative.elapsed+unname(proc.time()["elapsed"]-run.start)
  output$completed <- output$completed_replications==nsim
  output$summary <- summarise.results(output$results)
  saveRDS(output,results.file)
  write.csv(output$summary,summary.file,row.names=FALSE)
  output
}

