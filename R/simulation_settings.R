paper1.worker.load <- function(code.path) {
  setwd(code.path)
  source(file.path(code.path,"simulation-LBW","methods_paper.R"),local=.GlobalEnv)
  paper1.setup(code.path)
  TRUE
}

paper1.worker.load.2x2x2 <- function(code.path) {
  setwd(code.path)
  source(file.path(code.path,"simulation-LBW","methods_paper.R"),local=.GlobalEnv)
  paper1.setup(code.path)
  TRUE
}

run.paper1.2x4.uniform <- function(N=10000,s=10000,master.seed=1234,
  scenarios=list(
  list(order=1,tag="b02_n25",beta=c(-4.5,0.2),ny=c(25,25)),
  list(order=2,tag="b02_n50",beta=c(-4.5,0.2),ny=c(50,50)),
  list(order=3,tag="b12_n25",beta=c(-7.8,1.2),ny=c(25,25)),
  list(order=4,tag="b12_n50",beta=c(-7.8,1.2),ny=c(50,50)))) {
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  eval(substitute({
    production.path <- file.path(paper1.production.root(),"production")
    dir.create(production.path,showWarnings=FALSE,recursive=TRUE)
set.seed(.simulation.seed)
J <- 4; x <- 1:J; y <- 0:1; N <- .simulation.N
Nx.base <- unname(table(sample(1:J,N,replace=TRUE)))
scenarios <- .simulation.scenarios
saveRDS(list(master_seed=.simulation.seed,master_start_seed=.Random.seed,Nx.base=Nx.base,
             scenarios=scenarios,nsim=getOption("paper1.nsim",1000),s=.simulation.s),
        file.path(production.path,"paper1_2x4_prod_master_settings.rds"))

for(i2 in 1:2){
  parp <- scenarios[[2*i2-1]]$beta
  pcases <- as.numeric(plogis(parp %*% rbind(1,x)))
  population.seed <- .Random.seed
  dataset <- pop.gen(JK=J,Njk=Nx.base,ni=c(25,25),prob.real=pcases,
                     alltabs=FALSE)
  Nyx <- dataset$real.pop; Nx <- rowSums(Nyx); Ny <- colSums(Nyx)
  saveRDS(list(beta=parp,population_seed=population.seed,Nyx=Nyx,Nx=Nx,Ny=Ny,
               initial_sample=dataset$nijk),
    file.path(production.path,paste0("paper1_2x4_prod_b",
      if(i2==1) "02" else "12","_population.rds")))
  for(i1 in 1:2){
    k <- 2*(i2-1)+i1
    run.production.scenario(scenarios[[k]],parp,scenarios[[k]]$ny,
                            Nyx,Nx,Ny,nsim=getOption("paper1.nsim",1000),s=.simulation.s,
                            max.zero.rounds=3)
  }
}
  },list(.simulation.N=N,.simulation.s=s,.simulation.seed=master.seed,
      .simulation.scenarios=scenarios)),envir=.GlobalEnv)
}

run.paper1.2x4.nonuniform <- function(N=10000,s=10000,master.seed=1234,
  scenarios=list(
  list(order=1,tag="b02_n25",beta=c(-4.5,0.2),ny=c(25,25)),
  list(order=2,tag="b02_n50",beta=c(-4.5,0.2),ny=c(50,50)),
  list(order=3,tag="b12_n25",beta=c(-7.8,1.2),ny=c(25,25)),
  list(order=4,tag="b12_n50",beta=c(-7.8,1.2),ny=c(50,50)))) {
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  eval(substitute({
family <- "2x4_nonuniform"
J <- 4
x <- 1:4
N <- .simulation.N
s <- .simulation.s
nsim <- getOption("paper1.nsim",1000)
workers <- 4
max.zero.rounds <- 3
master.seed <- .simulation.seed

scenarios <- .simulation.scenarios

production.path <- file.path(paper1.production.root(),"production_2x4_nonuniform")
dir.create(production.path,showWarnings=FALSE,recursive=TRUE)
master.file <- file.path(production.path,
                          "paper1_2x4_nonuniform_master_settings.rds")
weak.population.file <- file.path(production.path,
                                   "paper1_2x4_nonuniform_b02_population.rds")
strong.population.file <- file.path(production.path,
                                     "paper1_2x4_nonuniform_b12_population.rds")

master.settings <- list(family=family,J=J,x=x,N=N,
  Nx_construction="c(rmultinom(1,N,J:1))",Nx_weights=J:1,
  Nx_probabilities=(J:1)/sum(J:1),population_seed=.simulation.seed,
  master_seed=master.seed,seed_plan="L'Ecuyer-CMRG attempt streams v1",
  scenarios=scenarios,s=s,nsim=nsim,workers=workers,
  max.zero.rounds=max.zero.rounds,
  methods=c("cc","eMLE_b","eMLE_m","Wake_b","wMCEM","wMLE_Nx",
            "MCrake_wMLE","svy_X","svy_YX"),ordinary_svy=FALSE)

if(file.exists(master.file)){
  saved.master <- readRDS(master.file)
  if(!all(names(master.settings) %in% names(saved.master)) ||
     !identical(saved.master[names(master.settings)],master.settings))
    stop("Existing non-uniform master settings differ; refusing to overwrite.")
} else{
  set.seed(.simulation.seed)
  Nx.base <- c(rmultinom(1,N,J:1))
  populations <- vector("list",2)
  population.betas <- list(scenarios[[1]]$beta,scenarios[[3]]$beta)
  population.files <- c(weak.population.file,strong.population.file)
  population.tags <- c("b02","b12")
  for(i in 1:2){
    beta <- population.betas[[i]]
    population.seed <- .Random.seed
    pcases <- as.numeric(plogis(beta %*% rbind(1,x)))
    dataset <- pop.gen(JK=J,Njk=Nx.base,ni=c(25,25),
                       prob.real=pcases,alltabs=FALSE)
    Nyx <- dataset$real.pop
    populations[[i]] <- list(beta=beta,population_seed=population.seed,
      Nx_construction_seed=.simulation.seed,Nx.base=Nx.base,Nyx=Nyx,
      Nx=rowSums(Nyx),Ny=colSums(Nyx),initial_sample=dataset$nijk)
    paper1.atomic.saveRDS(populations[[i]],population.files[i])
  }
  master.settings$Nx.base <- Nx.base
  master.settings$population_files <- setNames(population.files,population.tags)
  paper1.atomic.saveRDS(master.settings,master.file)
  saved.master <- master.settings
}

if(!all(c("Nx.base","population_files") %in% names(saved.master)))
  stop("Master settings do not contain the stored margin and population files.")
weak.population <- readRDS(weak.population.file)
strong.population <- readRDS(strong.population.file)
if(!identical(as.numeric(weak.population$Nx),
              as.numeric(strong.population$Nx)) ||
   !identical(as.numeric(weak.population$Nx),
              as.numeric(saved.master$Nx.base)))
  stop("Stored beta-specific populations do not share the approved fixed Nx.")

scenario.paths <- function(scenario){
  tag <- scenario$tag
  list(directory=production.path,master=master.file,
    population=if(scenario$order<=2) weak.population.file else
      strong.population.file,
    checkpoint=file.path(production.path,paste0(
      "paper1_2x4_nonuniform_",tag,"_checkpoint.rds")),
    results=file.path(production.path,paste0(
      "paper1_2x4_nonuniform_",tag,"_results.rds")),
    summary=file.path(production.path,paste0(
      "paper1_2x4_nonuniform_",tag,"_summary.csv")),
    discarded=file.path(production.path,paste0(
      "paper1_2x4_nonuniform_",tag,"_discarded_attempts.rds")),
    log=file.path(production.path,paste0(
      "paper1_2x4_nonuniform_",tag,".log")),
    timing=file.path(production.path,paste0(
      "paper1_2x4_nonuniform_",tag,"_timing20.rds")))
}

scenario.spec <- function(scenario){
  stored <- if(scenario$order<=2) weak.population else strong.population
  population <- list(Nyx=stored$Nyx,Nx=stored$Nx,Ny=stored$Ny)
  paper1.production.spec(family=family,scenario.tag=scenario$tag,J=J,x=x,
    population=population,beta=scenario$beta,sample.size=scenario$ny,
    master.seed=master.seed,s=s,nsim=nsim,workers=workers,
    max.zero.rounds=max.zero.rounds)
}

validate.production.checkpoint <- function(output,spec,expected.successes){
  expected.methods <- spec$methods
  if(output$completed_replications!=expected.successes)
    stop("Unexpected successful-replication count in checkpoint.")
  if(length(output$samples)!=expected.successes ||
     nrow(output$diagnostics)!=expected.successes)
    stop("Sample or diagnostic count does not match successful replications.")
  if(!identical(sort(unique(output$results$replication)),
                seq_len(expected.successes)))
    stop("Replication numbers are missing or duplicated.")
  if(!identical(sort(unique(output$results$method)),sort(expected.methods)))
    stop("Checkpoint method set differs from the approved retained methods.")
  expected.rows <- expected.successes*length(expected.methods)*length(spec$beta)
  if(nrow(output$results)!=expected.rows)
    stop("Checkpoint result row count is structurally inconsistent.")
  differences <- paper1.settings.differences(output$settings,
                                              paper1.key.settings(spec))
  if(length(differences)>0)
    stop("Checkpoint settings changed: ",paste(differences,collapse=", "))

  discarded <- length(output$discarded_attempts)
  if(output$total_attempts>0 && discarded/output$total_attempts>=0.5)
    stop("Systematic complete-IS rejection detected (at least 50% of attempts).")
  method.success <- aggregate(estimate~method,output$results,
    function(z) sum(is.finite(z)),na.action=na.pass)
  if(any(method.success$estimate==0))
    stop("At least one retained method has no finite estimates.")
  invisible(TRUE)
}

print.timing.report <- function(report){
  cat("\nFirst 20 successful replications\n")
  cat("Elapsed seconds:",report$total_elapsed,"\n")
  cat("Projected seconds for 1000:",report$projected_1000_seconds,"\n")
  cat("Attempted:",report$attempted,"Successful:",report$successful,"\n")
  cat("Complete-IS discards - binomial:",report$discarded_binomial,
      "multinomial:",report$discarded_multinomial,"\n")
  cat("Approximate worker utilization:",
      report$approximate_worker_utilization,"\n\n")
  cat("Method errors\n"); print(report$method_errors)
  cat("Method warning rows\n"); print(report$method_warning_rows)
  cat("Finite estimates\n"); print(report$finite_estimates)
}

for(i in seq_along(scenarios)){
  scenario <- scenarios[[i]]
  spec <- scenario.spec(scenario)
  paths <- scenario.paths(scenario)

  if(i==1 && !file.exists(paths$results) && !file.exists(paths$timing)){
    first.stage <- run.paper1.resumable(spec,paths,resume=TRUE,stop.after=min(20L,as.integer(nsim)))
    validate.production.checkpoint(first.stage,spec,min(20L,as.integer(nsim)))
    if(is.null(first.stage$this_run_elapsed))
      first.stage$this_run_elapsed <- first.stage$cumulative_elapsed
    timing.report <- paper1.timing.report(first.stage,workers=workers)
    paper1.atomic.saveRDS(timing.report,paths$timing)
    print.timing.report(timing.report)
  }

  result <- run.paper1.resumable(spec,paths,resume=TRUE)
  validate.production.checkpoint(result,spec,nsim)
  cat("Completed scenario",scenario$order,scenario$tag,"with",
      result$completed_replications,"successful replications\n")
}
  },list(.simulation.N=N,.simulation.s=s,.simulation.seed=master.seed,
      .simulation.scenarios=scenarios)),envir=.GlobalEnv)
}

run.paper1.2x10.uniform <- function(N=10000,s=10000,master.seed=1234,
  scenarios=list(
  list(order=1,tag="b02_n50", beta=c(-4.4,.2), ny=c(50,50)),
  list(order=2,tag="b02_n100",beta=c(-4.4,.2), ny=c(100,100)),
  list(order=3,tag="b12_n50", beta=c(-13,1.2), ny=c(50,50)),
  list(order=4,tag="b12_n100",beta=c(-13,1.2), ny=c(100,100)))) {
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  eval(substitute({
family <- "2x10_uniform"
J <- 10; x <- 1:J; N <- .simulation.N
s <- .simulation.s; nsim <- getOption("paper1.nsim",1000); workers <- 4
max.zero.rounds <- 3; master.seed <- .simulation.seed
scenarios <- .simulation.scenarios

production.path <- file.path(paper1.production.root(),"production_2x10_uniform")
dir.create(production.path,showWarnings=FALSE,recursive=TRUE)
prefix <- "paper1_2x10_uniform_"
master.file <- file.path(production.path,paste0(prefix,"master_settings.rds"))
population.files <- c(
  b02=file.path(production.path,paste0(prefix,"b02_population.rds")),
  b12=file.path(production.path,paste0(prefix,"b12_population.rds")))
methods <- c("cc","eMLE_b","eMLE_m","Wake_b","wMCEM","wMLE_Nx",
             "MCrake_wMLE","svy_X","svy_YX")

base.settings <- list(family=family,J=J,x=x,N=N,
  Nx_construction="unname(table(factor(sample(1:J,N,replace=TRUE),levels=1:J)))",
  Nx_probabilities=rep(1/J,J),population_seed=.simulation.seed,
  master_seed=master.seed,seed_plan="L'Ecuyer-CMRG attempt streams v1",
  scenarios=scenarios,s=s,nsim=nsim,workers=workers,
  max.zero.rounds=max.zero.rounds,methods=methods,ordinary_svy=FALSE)

if(file.exists(master.file)){
  master.settings <- readRDS(master.file)
  if(!all(names(base.settings) %in% names(master.settings)) ||
     !identical(master.settings[names(base.settings)],base.settings))
    stop("Existing 2 x 10 uniform master settings differ.")
} else{
  set.seed(.simulation.seed)
  Nx.base <- unname(table(factor(sample(1:J,N,replace=TRUE),levels=1:J)))
  betas <- list(b02=scenarios[[1]]$beta,b12=scenarios[[3]]$beta)
  for(tag in names(betas)){
    beta <- betas[[tag]]; population.seed <- .Random.seed
    pcases <- as.numeric(plogis(beta %*% rbind(1,x)))
    dataset <- pop.gen(JK=J,Njk=Nx.base,ni=c(50,50),
                       prob.real=pcases,alltabs=FALSE)
    Nyx <- dataset$real.pop
    population <- list(beta=beta,population_seed=population.seed,
      Nx_construction_seed=.simulation.seed,Nx.base=Nx.base,Nyx=Nyx,
      Nx=rowSums(Nyx),Ny=colSums(Nyx),initial_sample=dataset$nijk)
    paper1.atomic.saveRDS(population,population.files[[tag]])
  }
  master.settings <- base.settings
  master.settings$Nx.base <- Nx.base
  master.settings$population_files <- population.files
  paper1.atomic.saveRDS(master.settings,master.file)
}

populations <- lapply(population.files,readRDS)
if(!identical(as.numeric(populations$b02$Nx),as.numeric(populations$b12$Nx)) ||
   !identical(as.numeric(populations$b02$Nx),as.numeric(master.settings$Nx.base)))
  stop("Stored populations do not share the approved fixed Nx.")

make.paths <- function(scenario){
  tag <- scenario$tag
  list(directory=production.path,master=master.file,
    population=population.files[[if(scenario$order<=2) "b02" else "b12"]],
    checkpoint=file.path(production.path,paste0(prefix,tag,"_checkpoint.rds")),
    results=file.path(production.path,paste0(prefix,tag,"_results.rds")),
    summary=file.path(production.path,paste0(prefix,tag,"_summary.csv")),
    discarded=file.path(production.path,paste0(prefix,tag,"_discarded_attempts.rds")),
    log=file.path(production.path,paste0(prefix,tag,".log")),
    timing=file.path(production.path,paste0(prefix,tag,"_timing20.rds")))
}

make.spec <- function(scenario){
  stored <- populations[[if(scenario$order<=2) "b02" else "b12"]]
  population <- list(Nyx=stored$Nyx,Nx=stored$Nx,Ny=stored$Ny)
  paper1.production.spec(family=family,scenario.tag=scenario$tag,J=J,x=x,
    population=population,beta=scenario$beta,sample.size=scenario$ny,
    master.seed=master.seed,s=s,nsim=nsim,workers=workers,
    max.zero.rounds=max.zero.rounds)
}

validate.output <- function(output,spec,expected){
  if(output$completed_replications!=expected || length(output$samples)!=expected ||
     nrow(output$diagnostics)!=expected)
    stop("Successful, sample, or diagnostic counts are inconsistent.")
  if(!identical(sort(unique(output$results$replication)),seq_len(expected)))
    stop("Replication numbers are missing or duplicated.")
  if(!identical(sort(unique(output$results$method)),sort(spec$methods)))
    stop("Retained method set changed.")
  if(nrow(output$results)!=expected*length(spec$methods)*length(spec$beta))
    stop("Result row count is inconsistent.")
  differences <- paper1.settings.differences(output$settings,paper1.key.settings(spec))
  if(length(differences)>0)
    stop("Checkpoint settings changed: ",paste(differences,collapse=", "))
  discarded <- length(output$discarded_attempts)
  if(output$total_attempts>0 && discarded/output$total_attempts>=0.5)
    stop("Systematic complete-IS rejection detected (at least 50%).")
  invisible(TRUE)
}

show.timing <- function(report){
  cat("\nFirst 20 successful replications\n")
  cat("Elapsed seconds:",report$total_elapsed,"\n")
  cat("Projected seconds for 1000:",report$projected_1000_seconds,"\n")
  cat("Attempted:",report$attempted,"Successful:",report$successful,"\n")
  cat("Complete-IS discards - binomial:",report$discarded_binomial,
      "multinomial:",report$discarded_multinomial,"\n")
  cat("Approximate worker utilization:",report$approximate_worker_utilization,"\n")
  cat("Method errors\n"); print(report$method_errors)
  cat("Method warning rows\n"); print(report$method_warning_rows)
  cat("Finite estimates\n"); print(report$finite_estimates)
}

for(i in seq_along(scenarios)){
  scenario <- scenarios[[i]]; spec <- make.spec(scenario); paths <- make.paths(scenario)
  if(i==1 && !file.exists(paths$results) && !file.exists(paths$timing)){
    stage <- run.paper1.resumable(spec,paths,resume=TRUE,stop.after=min(20L,as.integer(nsim)))
    validate.output(stage,spec,min(20L,as.integer(nsim)))
    if(is.null(stage$this_run_elapsed)) stage$this_run_elapsed <- stage$cumulative_elapsed
    timing <- paper1.timing.report(stage,workers=workers)
    paper1.atomic.saveRDS(timing,paths$timing)
    show.timing(timing)
  }
  result <- run.paper1.resumable(spec,paths,resume=TRUE)
  validate.output(result,spec,nsim)
  cat("Completed scenario",scenario$order,scenario$tag,"with",
      result$completed_replications,"successful replications\n")
}
  },list(.simulation.N=N,.simulation.s=s,.simulation.seed=master.seed,
      .simulation.scenarios=scenarios)),envir=.GlobalEnv)
}

run.paper1.2x10.nonuniform <- function(N=10000,s=10000,master.seed=1234,
  scenarios=list(
  list(order=1,tag="b02_n50", beta=c(-4.4,.2), ny=c(50,50)),
  list(order=2,tag="b02_n100",beta=c(-4.4,.2), ny=c(100,100)),
  list(order=3,tag="b12_n50", beta=c(-13,1.2), ny=c(50,50)),
  list(order=4,tag="b12_n100",beta=c(-13,1.2), ny=c(100,100)))) {
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  eval(substitute({
family <- "2x10_nonuniform"
J <- 10; x <- 1:J; N <- .simulation.N
s <- .simulation.s; nsim <- getOption("paper1.nsim",1000); workers <- 4
max.zero.rounds <- 3; master.seed <- .simulation.seed
scenarios <- .simulation.scenarios

production.path <- file.path(paper1.production.root(),"production_2x10_nonuniform")
dir.create(production.path,showWarnings=FALSE,recursive=TRUE)
prefix <- "paper1_2x10_nonuniform_"
master.file <- file.path(production.path,paste0(prefix,"master_settings.rds"))
population.files <- c(
  b02=file.path(production.path,paste0(prefix,"b02_population.rds")),
  b12=file.path(production.path,paste0(prefix,"b12_population.rds")))
methods <- c("cc","eMLE_b","eMLE_m","Wake_b","wMCEM","wMLE_Nx",
             "MCrake_wMLE","svy_X","svy_YX")

base.settings <- list(family=family,J=J,x=x,N=N,
  Nx_construction="c(rmultinom(1,N,(2*J):(J+1)))",
  Nx_weights=(2*J):(J+1),
  Nx_probabilities=((2*J):(J+1))/sum((2*J):(J+1)),
  population_seed=.simulation.seed,master_seed=master.seed,
  seed_plan="L'Ecuyer-CMRG attempt streams v1",scenarios=scenarios,
  s=s,nsim=nsim,workers=workers,max.zero.rounds=max.zero.rounds,
  methods=methods,ordinary_svy=FALSE)

if(file.exists(master.file)){
  master.settings <- readRDS(master.file)
  if(!all(names(base.settings) %in% names(master.settings)) ||
     !identical(master.settings[names(base.settings)],base.settings))
    stop("Existing 2 x 10 non-uniform master settings differ.")
} else{
  set.seed(.simulation.seed)
  Nx.base <- c(rmultinom(1,N,(2*J):(J+1)))
  betas <- list(b02=scenarios[[1]]$beta,b12=scenarios[[3]]$beta)
  for(tag in names(betas)){
    beta <- betas[[tag]]
    population.seed <- .Random.seed
    pcases <- as.numeric(plogis(beta %*% rbind(1,x)))
    dataset <- pop.gen(JK=J,Njk=Nx.base,ni=c(50,50),
                       prob.real=pcases,alltabs=FALSE)
    Nyx <- dataset$real.pop
    population <- list(beta=beta,population_seed=population.seed,
      Nx_construction_seed=.simulation.seed,Nx.base=Nx.base,Nyx=Nyx,
      Nx=rowSums(Nyx),Ny=colSums(Nyx),initial_sample=dataset$nijk)
    paper1.atomic.saveRDS(population,population.files[[tag]])
  }
  master.settings <- base.settings
  master.settings$Nx.base <- Nx.base
  master.settings$population_files <- population.files
  paper1.atomic.saveRDS(master.settings,master.file)
}

populations <- lapply(population.files,readRDS)
if(!identical(as.numeric(populations$b02$Nx),
              as.numeric(populations$b12$Nx)) ||
   !identical(as.numeric(populations$b02$Nx),
              as.numeric(master.settings$Nx.base)))
  stop("Stored populations do not share the approved fixed Nx.")

make.paths <- function(scenario){
  tag <- scenario$tag
  list(directory=production.path,master=master.file,
    population=population.files[[if(scenario$order<=2) "b02" else "b12"]],
    checkpoint=file.path(production.path,paste0(prefix,tag,"_checkpoint.rds")),
    results=file.path(production.path,paste0(prefix,tag,"_results.rds")),
    summary=file.path(production.path,paste0(prefix,tag,"_summary.csv")),
    discarded=file.path(production.path,paste0(prefix,tag,
                                                "_discarded_attempts.rds")),
    log=file.path(production.path,paste0(prefix,tag,".log")),
    timing=file.path(production.path,paste0(prefix,tag,"_timing20.rds")))
}

make.spec <- function(scenario){
  stored <- populations[[if(scenario$order<=2) "b02" else "b12"]]
  population <- list(Nyx=stored$Nyx,Nx=stored$Nx,Ny=stored$Ny)
  paper1.production.spec(family=family,scenario.tag=scenario$tag,J=J,x=x,
    population=population,beta=scenario$beta,sample.size=scenario$ny,
    master.seed=master.seed,s=s,nsim=nsim,workers=workers,
    max.zero.rounds=max.zero.rounds)
}

validate.output <- function(output,spec,expected){
  if(output$completed_replications!=expected ||
     length(output$samples)!=expected || nrow(output$diagnostics)!=expected)
    stop("Successful, sample, or diagnostic counts are inconsistent.")
  if(!identical(sort(unique(output$results$replication)),seq_len(expected)))
    stop("Replication numbers are missing or duplicated.")
  if(!identical(sort(unique(output$results$method)),sort(spec$methods)))
    stop("Retained method set changed.")
  if(nrow(output$results)!=expected*length(spec$methods)*length(spec$beta))
    stop("Result row count is inconsistent.")
  differences <- paper1.settings.differences(output$settings,
                                              paper1.key.settings(spec))
  if(length(differences)>0)
    stop("Checkpoint settings changed: ",paste(differences,collapse=", "))
  discarded <- length(output$discarded_attempts)
  if(output$total_attempts>0 && discarded/output$total_attempts>=0.5)
    stop("Systematic complete-IS rejection detected (at least 50%).")
  invisible(TRUE)
}

show.timing <- function(report){
  cat("\nFirst 20 successful replications\n")
  cat("Elapsed seconds:",report$total_elapsed,"\n")
  cat("Projected seconds for 1000:",report$projected_1000_seconds,"\n")
  cat("Attempted:",report$attempted,"Successful:",report$successful,"\n")
  cat("Complete-IS discards - binomial:",report$discarded_binomial,
      "multinomial:",report$discarded_multinomial,"\n")
  cat("Approximate worker utilization:",
      report$approximate_worker_utilization,"\n")
  cat("Method errors\n"); print(report$method_errors)
  cat("Method warning rows\n"); print(report$method_warning_rows)
  cat("Finite estimates\n"); print(report$finite_estimates)
}

for(i in seq_along(scenarios)){
  scenario <- scenarios[[i]]
  spec <- make.spec(scenario)
  paths <- make.paths(scenario)
  if(i==1 && !file.exists(paths$results) && !file.exists(paths$timing)){
    stage <- run.paper1.resumable(spec,paths,resume=TRUE,stop.after=min(20L,as.integer(nsim)))
    validate.output(stage,spec,min(20L,as.integer(nsim)))
    if(is.null(stage$this_run_elapsed))
      stage$this_run_elapsed <- stage$cumulative_elapsed
    timing <- paper1.timing.report(stage,workers=workers)
    paper1.atomic.saveRDS(timing,paths$timing)
    show.timing(timing)
  }
  result <- run.paper1.resumable(spec,paths,resume=TRUE)
  validate.output(result,spec,nsim)
  cat("Completed scenario",scenario$order,scenario$tag,"with",
      result$completed_replications,"successful replications\n")
}
  },list(.simulation.N=N,.simulation.s=s,.simulation.seed=master.seed,
      .simulation.scenarios=scenarios)),envir=.GlobalEnv)
}

run.paper1.2x2x2 <- function(N=10000,s=10000,master.seed=1234,
  betas=list(
  b1=c(qlogis(.02),log(1.25),log(1.05)),
  b2=c(qlogis(.02),log(1.5),log(1.25))),rhos=c(0,.5,.75,.9)) {
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  eval(substitute({
    production.path <- file.path(paper1.production.root(),"production_2x2x2")
    dir.create(production.path,showWarnings=FALSE,recursive=TRUE)
family <- "2x2x2"
N <- .simulation.N; s <- .simulation.s; nsim <- getOption("paper1.nsim",1000); workers <- 4
max.zero.rounds <- 3; master.seed <- .simulation.seed
xz <- all2xJ(list(x=0:1,z=0:1))
xz <- xz[order(xz[,1]),,drop=FALSE]
colnames(xz) <- c("x","z")
betas <- .simulation.betas
rhos <- .simulation.rhos
sample.sizes <- list(n25=c(25,25),n50=c(50,50))
methods <- paper1.2x2x2.methods()

production.path <- file.path(paper1.production.root(),"production_2x2x2")
dir.create(production.path,showWarnings=FALSE,recursive=TRUE)
prefix <- "paper1_2x2x2_"
master.file <- file.path(production.path,paste0(prefix,"master_settings.rds"))

population.files <- setNames(character(8),character(8))
for(b in names(betas)) for(r in seq_along(rhos)){
  tag <- paste0(b,"_rho",gsub("\\.","",format(rhos[r],trim=TRUE)))
  population.files[tag] <- file.path(production.path,
    paste0(prefix,tag,"_population.rds"))
}

base.settings <- list(family=family,N=N,xz=xz,betas=betas,rhos=rhos,
  sample_sizes=sample.sizes,population_seed=.simulation.seed,master_seed=master.seed,
  population_construction="historical Px/Pz latent-normal XZ construction",
  seed_plan="L'Ecuyer-CMRG attempt streams v1",s=s,nsim=nsim,
  workers=workers,max.zero.rounds=max.zero.rounds,methods=methods,
  ordinary_svy=FALSE,true_benchmarks=8L)

if(file.exists(master.file)){
  master.settings <- readRDS(master.file)
  if(!identical(master.settings[names(base.settings)],base.settings))
    stop("Existing 2 x 2 x 2 master settings differ.")
} else{
  set.seed(.simulation.seed)
  Px <- rnorm(1,.5,.1); Pz <- rnorm(1,.5,.1)
  meanxz <- c(0,0); varxz <- c(1,2)
  for(b in names(betas)) for(r in seq_along(rhos)){
    rho <- rhos[r]
    CORxz <- matrix(c(1,rho,rho,1),2,2)
    COVxz <- cor2cov(CORxz,sqrt(varxz))
    repeat{
      xzsamp <- MASS::mvrnorm(N,meanxz,COVxz)
      xsamp <- cut(xzsamp[,1],c(-Inf,quantile(xzsamp[,1],Px),Inf),
                   labels=FALSE)-1
      zsamp <- cut(xzsamp[,2],c(-Inf,quantile(xzsamp[,2],Pz),Inf),
                   labels=FALSE)-1
      Nxz.table <- table(factor(zsamp,levels=0:1),
                         factor(xsamp,levels=0:1))
      if(all(Nxz.table>0)) break
    }
    Nxz <- c(Nxz.table)
    pcases <- as.numeric(plogis(cbind(1,xz)%*%betas[[b]]))
    population.seed <- .Random.seed
    dataset <- pop.gen(JK=4,Njk=Nxz,ni=c(25,25),prob.real=pcases,
                       alltabs=FALSE)
    Nyx <- dataset$real.pop
    tag <- paste0(b,"_rho",gsub("\\.","",format(rho,trim=TRUE)))
    population <- list(tag=tag,beta=betas[[b]],target_rho=rho,
      population_seed=population.seed,Px=Px,Pz=Pz,xz=xz,
      Nxz_table=Nxz.table,Nxz=c(Nxz.table),Nx=colSums(Nxz.table),
      Nz=rowSums(Nxz.table),Nyx=Nyx,Ny=colSums(Nyx),
      realized_binary_correlation=cor(xsamp,zsamp))
    paper1.atomic.saveRDS(population,population.files[tag])
  }
  master.settings <- base.settings
  master.settings$Px <- Px; master.settings$Pz <- Pz
  master.settings$population_files <- population.files
  paper1.atomic.saveRDS(master.settings,master.file)
}

master <- readRDS(master.file)
required.master <- list(family=family,N=N,xz=xz,betas=betas,rhos=rhos,
  s=s,nsim=nsim,workers=workers,max.zero.rounds=max.zero.rounds,
  methods=methods,ordinary_svy=FALSE)
if(!identical(master[names(required.master)],required.master))
  stop("Stored 2 x 2 x 2 master settings do not match production request.")

rho.tag <- function(rho) gsub("\\.","",format(rho,trim=TRUE))
scenarios <- list()
order <- 0L
for(b in names(betas)) for(rho in rhos) for(n in c(25L,50L)){
  order <- order+1L
  scenarios[[order]] <- list(order=order,beta_tag=b,rho=rho,
    population_tag=paste0(b,"_rho",rho.tag(rho)),
    tag=paste0(b,"_rho",rho.tag(rho),"_n",n),beta=betas[[b]],
    ny=c(as.numeric(n),as.numeric(n)))
}

make.paths <- function(scenario,population.file){
  base <- paste0(prefix,scenario$tag)
  list(directory=production.path,master=master.file,population=population.file,
    checkpoint=file.path(production.path,paste0(base,"_checkpoint.rds")),
    results=file.path(production.path,paste0(base,"_results.rds")),
    summary=file.path(production.path,paste0(base,"_summary.csv")),
    discarded=file.path(production.path,paste0(base,"_discarded_attempts.rds")),
    log=file.path(production.path,paste0(base,".log")))
}

make.spec <- function(scenario,population){
  list(family=family,scenario_tag=scenario$tag,J=4L,x=xz,
    population=population,beta=scenario$beta,sample_size=scenario$ny,
    s=as.integer(s),nsim=as.integer(nsim),workers=as.integer(workers),
    master_seed=master.seed,seed_plan="L'Ecuyer-CMRG attempt streams v1",
    methods=methods,ordinary_svy=FALSE,max.zero.rounds=max.zero.rounds,
    attempt_runner="paper1.2x2x2.v1",
    statistical_versions=list(multinomial="historical",MCEM="conditional_weights_louis",IS_calibration="corrected_fixed_weight_sandwich",
      weighting="historical",survey="historical calibration constraints"))
}

validate.final <- function(output,spec){
  if(output$completed_replications!=nsim || length(output$samples)!=nsim ||
     nrow(output$diagnostics)!=nsim)
    stop("Final successful, sample, or diagnostic counts are inconsistent.")
  if(!identical(sort(unique(output$results$replication)),seq_len(nsim)))
    stop("Final replication numbers are missing or duplicated.")
  if(!identical(sort(unique(output$results$method)),sort(methods)))
    stop("Final retained method set changed.")
  if(nrow(output$results)!=nsim*length(methods)*3L)
    stop("Final result row count is inconsistent.")
  differences <- paper1.settings.differences(output$settings,
                                              paper1.key.settings(spec))
  if(length(differences))
    stop("Final settings changed: ",paste(differences,collapse=", "))
  invisible(TRUE)
}

for(i in seq_along(scenarios)){
  scenario <- scenarios[[i]]
  population.file <- unname(master$population_files[scenario$population_tag])
  if(length(population.file)!=1L || !file.exists(population.file))
    stop("Missing stored population for ",scenario$population_tag)
  population <- readRDS(population.file)
  if(!identical(population$beta,scenario$beta) ||
     !identical(population$target_rho,scenario$rho))
    stop("Stored population metadata mismatch for ",scenario$tag)
  spec <- make.spec(scenario,population)
  paths <- make.paths(scenario,population.file)
  output <- run.paper1.2x2x2.resumable(spec,paths,resume=TRUE)
  validate.final(output,spec)
}
  },list(.simulation.N=N,.simulation.s=s,.simulation.seed=master.seed,
      .simulation.betas=betas,.simulation.rhos=rhos)),envir=.GlobalEnv)
}

