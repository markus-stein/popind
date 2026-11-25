# Functions
# Paper 1 baseline: definitions only. No simulation is called at file end.
# Family functions below retain the original production output/checkpoint paths.
# Function bodies are loaded selectively; source-file top-level runs are excluded.
paper1.file <- tryCatch(sys.frame(1)$ofile,error=function(e) NULL)
if(is.null(paper1.file)) {
  arg <- grep("^--file=",commandArgs(FALSE),value=TRUE)
  if(length(arg) && basename(sub("^--file=","",arg[1]))=="paper1.R")
    paper1.file <- sub("^--file=","",arg[1])
}
code.path <- if(!is.null(paper1.file)) dirname(normalizePath(paper1.file,winslash="/")) else
  normalizePath(Sys.getenv("PAPER1_RESEARCH_ROOT", "."),winslash="/")

# Pin the reused definitions; stop if a dependency changes after this assembly.
paper1.source.md5 <- c(
  "../../R/functions_01.R"="4e1433b0c3161dfafb7b8ee17070bf3b",
  "../../R/weighted_loglik.R"="3ad7fee31c8e0677e0c069762fd81fa3",
  "../../R/table_loglik.R"="f8f365f0b6a1e60d89c5494cc6f66fa9",
  "validate_paper1_2x4_scenario1.R"="79a93ccedf8825fae469d0ef0ab64104",
  "run_paper1_2x4_parallel.R"="4c9ca79e678c1273d3e57989dad0100e",
  "paper1_resumable_parallel.R"="0bd07acbceef5f03960ee95e74bf2dbb",
  "paper1_2x2x2_adapter.R"="4a912e89a7efb279ea443928f526188a",
  "run_paper1_2x4_production.R"="6c9bd2489de14280eed29bbcd600b392"
)
stopifnot(identical(unname(tools::md5sum(file.path(code.path,names(paper1.source.md5)))),
                    unname(paper1.source.md5)))
library(matrixStats)
library(survey)
library(MASS)

paper1.source.functions <- function(file,only=NULL,exclude=character(0)) {
  for(expr in parse(file=file)) {
    if(!is.call(expr) || !identical(expr[[1]],as.name("<-")) ||
       length(expr)!=3L || !is.symbol(expr[[2]]) || !is.call(expr[[3]]) ||
       !identical(expr[[3]][[1]],as.name("function"))) next
    name <- as.character(expr[[2]])
    if((is.null(only) || name %in% only) && !name %in% exclude)
      eval(expr,envir=.GlobalEnv)
  }
  invisible(NULL)
}
# Approved current functions, including lw(), vec.to.binmatrix() and svy2JK().
# Skip only historical package/compiler initialization, not function calculations.
paper1.source.functions(file.path(code.path,"../../R/functions_01.R"))
paper1.source.functions(file.path(code.path,"../../R/weighted_loglik.R"))
paper1.source.functions(file.path(code.path,"../../R/table_loglik.R"))

# Production N1j.IS copied from R_codex/functions_01.R.
# Only the leading Paper 2 N1_=NULL branch is omitted; the entire known-margin
# body, max.zero.rounds=3 safeguard and historical proposal arithmetic are retained.
N1j.IS <- function(s, N1_, N_jk, nij, p1.j, distr=c("binomial","gaussian","multinomial"), 
                   param=NULL, cov_param=NULL, pop.not.sampled=FALSE,
                   max.zero.rounds=3){
  # s: number of tables to be generated  
  # N1_: pop number of cases
  # N_j: X margin,  length(N_j) == J for a fixed N_j = (N_1, ..., N_J), 
  #      if N_j == NULL it will be generated for each possible table.
  # nij: subsample, J x 2 matrix
  # p1.j: conditional Y probs, p1.j = P(Y=1|X=j)
  
  #-- checking inputs
  if(distr=="gaussian" && (is.null(param) || is.null(cov_param))) stop("If 'distr=gaussian', 'param' and 'cov_param' must be given")
  if(length(max.zero.rounds)!=1 || !is.finite(max.zero.rounds) ||
     max.zero.rounds < 1 || max.zero.rounds != as.integer(max.zero.rounds))
    stop("max.zero.rounds must be a positive integer")
  
  #-- generating pop table candidates 
  J <- nrow(nij)
  
  if(is.null(dim(N_jk)) && !is.list(N_jk)){
    di.N_jk <- rep(1, s)
    N_jk <- matrix(N_jk, ncol=J, nrow=s, byrow=T)
  } else{
    di.N_jk <- N_jk[["di"]]
    N_jk <- N_jk[["Njk"]]
  }
  
  if(pop.not.sampled==TRUE){
    nj <- rowSums(nij)
    ni <- colSums(nij)
    N_jk <- N_jk - matrix(nj, nrow=s, ncol=J, byrow=TRUE)
    N1_ <- N1_ - ni[2]
    nij <- cbind(rep(0,J),rep(0,J))
  }
  
  if(is.null(dim(p1.j))){
    p1.j <- matrix(p1.j, ncol=J, nrow=s, byrow=T)
  }
  
  if(N1_ - sum(nij[,2]) <= 2){       # if N1+ = n1+???? sample n1j with prob. 1
    N1j.gen <- matrix(nij[,2], nrow=s, ncol=J, byrow=T)
    N0j.gen <- matrix(nij[,1], nrow=s, ncol=J, byrow=T)
    if(J==2){
      di.gen <- dbinom(N1j.gen[,-J], N_jk[,-J], p1.j[,-J])
    } else{
      di.gen <- apply( matrix(dbinom(N1j.gen[,-J], N_jk[,-J], p1.j[,-J]), nrow=s), 1, prod)
    }
  } else{                      # IS sampling for N1j
    if(distr == "multinomial"){
      p1j <- p1.j * (N_jk/sum(N_jk[1,]))    # rmultinom normalizes internally
      N1j.gen <- t(apply(p1j, 1, function(x) rmultinom(1, N1_, x)))
      N0j.gen <- N_jk - N1j.gen
      di.gen <- apply(cbind(N1j.gen,p1j), 1, function(x) dmultinom(x=x[1:J],prob=x[(J+1):(2*J)]))
    } else{
      
      if (distr == "gaussian") {
        par.gen <- mvrnorm(s, param, cov_param)
        p1.j <- plogis(cbind(1,x) %*% par.gen)
        di.gen <- apply(par.gen, 1, function(x) exp((-1/2) * ((x - param) %*% solve(cov_param) %*% (x - param))))
      }
      
      if(any(dim(N_jk) != dim(p1.j))) stop("N+jk and P(Y=1|x) must have the same dimensions!!!")
      N1j.gen <- matrix(rep(0, s*J), ncol=J)
      N0j.gen <- matrix(rep(0, s*J), ncol=J)
      N1j.gen[, 1:(J-1)] <- matrix(rbinom(s*(J-1), c(N_jk[,-J]), c(p1.j[,-J])), nrow=s, ncol=(J-1))
      N1j.gen[, J] <- N1_ - rowSums(N1j.gen)
      N0j.gen <- N_jk - N1j.gen
      
      if(distr != "gaussian"){
        if(J==2){
          di.gen <- dbinom(N1j.gen[,-J], N_jk[,-J], p1.j[,-J])
        }else{
          di.gen <- apply( matrix(dbinom(N1j.gen[,-J], N_jk[,-J], p1.j[,-J]), nrow=s), 1, prod)
        }
      }
    }
    
  }
  
  # matrix of constrains
  max.Bin <- pmin(N_jk, matrix(N1_ - sum(nij[,2]) + nij[,2], nrow = s, ncol=J, byrow=T))   # maximum limits for N1j
  constr <- cbind( N1j.gen >= matrix(rep(nij[,2], s), nrow=s, byrow=T),
                   N1j.gen <= max.Bin,
                   N0j.gen >= matrix(rep(nij[,1], s), nrow=s, byrow=T) )
  all.constr <- apply(constr, 1, function(x) all(x == TRUE))
  if((s - sum(all.constr))/s > 0.05) cat("Importance sampling: ",((s - sum(all.constr))/s)*100,"% tables out \n")
  # print(unlist(apply(constr, 2, table)))
  # print(N1j.gen[!all.constr, ])
  # 
  #   if((s - sum(all.constr))/s == 1){
  #     print(apply(constr, 2, table))
  #     print(N1_)
  #     print(N1j.gen)
  #     print(N0j.gen)
  #     print(N_jk)
  #     print(nij)
  #     print(p1.j)
  #     print("Houston...!!!")
  #     # stop("all tables out!!!")
  #   }
  
  # remove cases out of the limits for both N1j and N0j
  N1j.gen <- N1j.gen[all.constr, ]
  N_jk.gen <- N_jk[all.constr, ]
  di.gen <- di.gen[all.constr]
  di.N_jk.gen <- di.N_jk[all.constr]
  
  if (distr == "gaussian") {
    return(list(N1j = N1j.gen, N_jk = N_jk.gen, di = di.N_jk.gen*di.gen))
  } else {
    replacement.rounds <- zero.rounds <- max.zero.observed <- 0L
    
    # selecting those margins which pop table aren't consistent
    if (sum(!all.constr)!=0) {
      di.N_jk.genadd <- di.N_jk[!all.constr]
      N_jk.genadd <- matrix(N_jk[!all.constr,], nrow=sum(!all.constr))
      p1.jadd <- matrix(p1.j[!all.constr,], nrow=sum(!all.constr))
    }
    
    while(sum(!all.constr)!=0){
      replacement.rounds <- replacement.rounds + 1L
      snew <- sum(!all.constr)
      
      if(distr == "multinomial"){
        p1jadd <- p1.jadd * (N_jk.genadd/sum(N_jk.genadd[1,]))    # rmultinom normalizes internally
        N1j.genadd <- t(apply(p1jadd, 1, function(x) rmultinom(1, N1_, x)))
        N0j.genadd <- N_jk.genadd - N1j.genadd
        di.genadd <- apply(cbind(N1j.genadd,p1jadd), 1, function(x) dmultinom(x=x[1:J],prob=x[(J+1):(2*J)]))
      } else{
        #-- generating pop table candidates 
        N1j.genadd <- matrix(rep(0, snew*J), ncol=J)
        N0j.genadd <- matrix(rep(0, snew*J), ncol=J)
        N1j.genadd[, 1:(J-1)] <- matrix(rbinom(snew*(J-1), c(N_jk.genadd[, -J]), c(p1.jadd[, -J])), nrow=snew, ncol=(J-1))
        N1j.genadd[, J] <- N1_ - rowSums(N1j.genadd)
        N0j.genadd <- N_jk.genadd - N1j.genadd
        
        if (J==2) {
          di.genadd <- dbinom(N1j.genadd[,-J], N_jk.genadd[,-J], p1.jadd[,-J])
        } else {
          di.genadd <- apply(matrix(dbinom(N1j.genadd[,-J], N_jk.genadd[,-J], p1.jadd[,-J]), nrow=snew), 1, prod)
        }
        
      }
      
      # matrix of constrains
      max.Bin <- pmin(N_jk.genadd, matrix(N1_ - sum(nij[,2]) + nij[,2], nrow = snew, ncol=J))   # maximum limits for N1j
      constr <- cbind( N1j.genadd >= matrix(rep(nij[,2], snew), nrow=snew, byrow=T),
                       N1j.genadd <= max.Bin,
                       N0j.genadd >= matrix(rep(nij[,1], snew), nrow=snew, byrow=T))
      all.constr <- apply(constr, 1, function(x) all(x == TRUE))
      if(sum(all.constr)==0){
        zero.rounds <- zero.rounds + 1L
        max.zero.observed <- max(max.zero.observed,zero.rounds)
      } else{
        zero.rounds <- 0L
      }

      if(zero.rounds >= max.zero.rounds){
        cond <- structure(list(
          message=paste("Complete importance-sampling rejection persisted for",
                        zero.rounds,"replacement rounds"),
          call=sys.call(), proposal=distr,
          zero_rounds=zero.rounds,
          max_zero_rounds=max.zero.rounds,
          replacement_rounds=replacement.rounds,
          rejected_candidates=snew),
          class=c("complete_IS_rejection","error","condition"))
        stop(cond)
      }
      #     cat("Importance sampling again: ",((snew - sum(all.constr))/snew)*100,"% tables out \n")
      #     print(apply(constr, 2, table))
      
      #     if((snew - sum(all.constr))/snew == 1){
      #       print(N1j.genadd)
      #       print(N_jk.genadd)
      #       print(nij)
      #       print(colMeans(p1.j))
      #       print("Houston...!!!")
      #     }
      
      # remove cases out of the limits for both N1j and N0j
      N1j.gen <- rbind(N1j.gen, N1j.genadd[all.constr, ])
      N_jk.gen <- rbind(N_jk.gen, N_jk.genadd[all.constr, ])
      di.gen <- c(di.gen, di.genadd[all.constr])
      di.N_jk.gen <- c(di.N_jk.gen, di.N_jk.genadd[all.constr])
      
      # selecting those margins which pop table aren't consistent
      if(sum(!all.constr)!=0){
        di.N_jk.genadd <- di.N_jk.genadd[!all.constr]
        N_jk.genadd <- matrix(N_jk.genadd[!all.constr,], nrow=sum(!all.constr))
        p1.jadd <- matrix(p1.jadd[!all.constr,], nrow=sum(!all.constr))
      }
    }
    return(list(N1j = matrix(N1j.gen, nrow=s),
                N_jk = matrix(N_jk.gen, nrow=s),
                di = di.N_jk.gen*di.gen,
                rejection_info=list(replacement_rounds=replacement.rounds,
                                    max_consecutive_zero_rounds=max.zero.observed,
                                    max_zero_rounds=max.zero.rounds)))
  }
}

# Validated wrappers only; do not execute validation or the development loader.
paper1.source.functions(file.path(code.path,"validate_paper1_2x4_scenario1.R"),
  only=c("method.result","run.method","fit.wMCEM","fit.wMLE.Nx",
         "fit.MCrake","fit.svy.calibrated"))
paper1.source.functions(file.path(code.path,"run_paper1_2x4_parallel.R"),
  only=c("summarise.results","paper1.attempt"))
paper1.source.functions(file.path(code.path,"paper1_resumable_parallel.R"))
paper1.source.functions(file.path(code.path,"paper1_2x2x2_adapter.R"),
  exclude="paper1.worker.load.2x2x2")
paper1.2x2x2.methods <- c("cc","eMLE_b","eMLE_m","Wake_b","wMCEM",
  "wMLE_IPF_NxNz","wMLE_Nxz","MCrake_wMLE","svy_XZ",
  "svy_YXZ_joint","svy_YXZ_separate")

# Workers load this same Paper 1-only function set, not the development loader.
# This changes loading only; the attempt functions and RNG streams are unchanged.
paper1.worker.load <- function(code.path) {
  setwd(code.path)
  source(file.path(code.path,"paper1.R"),local=.GlobalEnv)
  TRUE
}
paper1.worker.load.2x2x2 <- function(code.path) {
  setwd(code.path)
  local.library <- file.path(code.path,"codex","R-library")
  if(dir.exists(local.library)) .libPaths(c(local.library,.libPaths()))
  source(file.path(code.path,"paper1.R"),local=.GlobalEnv)
  TRUE
}

# No calls below: invoke a family function explicitly when execution is authorised.
# Each family uses the recorded R 4.3.1 population RNG; parallel attempt streams
# are still initialized/restored by the unchanged production framework.
# 2 x 4 simulations

## Uniform
# run_paper1_2x4_production.R: original serial population/scenario loop.
# The two weak-effect final result files are missing; this definition does not
# reconstruct them until explicitly called. No substitute input is used.
run.paper1.2x4.uniform <- function() {
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  eval(quote({
    paper1.source.functions(file.path(code.path,"run_paper1_2x4_production.R"),
      only=c("summarise.results","run.production.scenario"))
    production.path <- file.path(code.path,"codex","results","production")
    dir.create(production.path,showWarnings=FALSE,recursive=TRUE)
set.seed(1234)
J <- 4; x <- 1:J; y <- 0:1; N <- 10000
Nx.base <- unname(table(sample(1:J,N,replace=TRUE)))
scenarios <- list(
  list(order=1,tag="b02_n25",beta=c(-4.5,0.2),ny=c(25,25)),
  list(order=2,tag="b02_n50",beta=c(-4.5,0.2),ny=c(50,50)),
  list(order=3,tag="b12_n25",beta=c(-7.8,1.2),ny=c(25,25)),
  list(order=4,tag="b12_n50",beta=c(-7.8,1.2),ny=c(50,50)))
saveRDS(list(master_seed=1234,master_start_seed=.Random.seed,Nx.base=Nx.base,
             scenarios=scenarios,nsim=1000,s=10000),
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
                            Nyx,Nx,Ny,nsim=1000,s=10000,
                            max.zero.rounds=3)
  }
}
  }),envir=.GlobalEnv)
}

## Nonuniform
# run_paper1_2x4_nonuniform_production.R: population construction and production orchestration.
run.paper1.2x4.nonuniform <- function() {
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  eval(quote({
    paper1.source.functions(file.path(code.path,"run_paper1_2x4_parallel.R"),
      only="summarise.results")
family <- "2x4_nonuniform"
J <- 4
x <- 1:4
N <- 10000
s <- 10000
nsim <- 1000
workers <- 4
max.zero.rounds <- 3
master.seed <- 1234

scenarios <- list(
  list(order=1,tag="b02_n25",beta=c(-4.5,0.2),ny=c(25,25)),
  list(order=2,tag="b02_n50",beta=c(-4.5,0.2),ny=c(50,50)),
  list(order=3,tag="b12_n25",beta=c(-7.8,1.2),ny=c(25,25)),
  list(order=4,tag="b12_n50",beta=c(-7.8,1.2),ny=c(50,50)))

production.path <- file.path(code.path,"codex","results",
                             "production_2x4_nonuniform")
dir.create(production.path,showWarnings=FALSE,recursive=TRUE)
master.file <- file.path(production.path,
                          "paper1_2x4_nonuniform_master_settings.rds")
weak.population.file <- file.path(production.path,
                                   "paper1_2x4_nonuniform_b02_population.rds")
strong.population.file <- file.path(production.path,
                                     "paper1_2x4_nonuniform_b12_population.rds")

master.settings <- list(family=family,J=J,x=x,N=N,
  Nx_construction="c(rmultinom(1,N,J:1))",Nx_weights=J:1,
  Nx_probabilities=(J:1)/sum(J:1),population_seed=1234,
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
  set.seed(1234)
  Nx.base <- c(rmultinom(1,N,J:1))
  populations <- vector("list",2)
  population.betas <- list(c(-4.5,0.2),c(-7.8,1.2))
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
      Nx_construction_seed=1234,Nx.base=Nx.base,Nyx=Nyx,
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
    first.stage <- run.paper1.resumable(spec,paths,resume=TRUE,stop.after=20)
    validate.production.checkpoint(first.stage,spec,20L)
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
  }),envir=.GlobalEnv)
}

# 2 x 10 simulations

## Uniform
# run_paper1_2x10_uniform_production.R: population construction and production orchestration.
run.paper1.2x10.uniform <- function() {
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  eval(quote({
    paper1.source.functions(file.path(code.path,"run_paper1_2x4_parallel.R"),
      only="summarise.results")
family <- "2x10_uniform"
J <- 10; x <- 1:J; N <- 10000
s <- 10000; nsim <- 1000; workers <- 4
max.zero.rounds <- 3; master.seed <- 1234
scenarios <- list(
  list(order=1,tag="b02_n50", beta=c(-4.4,.2), ny=c(50,50)),
  list(order=2,tag="b02_n100",beta=c(-4.4,.2), ny=c(100,100)),
  list(order=3,tag="b12_n50", beta=c(-13,1.2), ny=c(50,50)),
  list(order=4,tag="b12_n100",beta=c(-13,1.2), ny=c(100,100)))

production.path <- file.path(code.path,"codex","results","production_2x10_uniform")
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
  Nx_probabilities=rep(1/J,J),population_seed=1234,
  master_seed=master.seed,seed_plan="L'Ecuyer-CMRG attempt streams v1",
  scenarios=scenarios,s=s,nsim=nsim,workers=workers,
  max.zero.rounds=max.zero.rounds,methods=methods,ordinary_svy=FALSE)

if(file.exists(master.file)){
  master.settings <- readRDS(master.file)
  if(!all(names(base.settings) %in% names(master.settings)) ||
     !identical(master.settings[names(base.settings)],base.settings))
    stop("Existing 2 x 10 uniform master settings differ.")
} else{
  set.seed(1234)
  Nx.base <- unname(table(factor(sample(1:J,N,replace=TRUE),levels=1:J)))
  betas <- list(b02=c(-4.4,.2),b12=c(-13,1.2))
  for(tag in names(betas)){
    beta <- betas[[tag]]; population.seed <- .Random.seed
    pcases <- as.numeric(plogis(beta %*% rbind(1,x)))
    dataset <- pop.gen(JK=J,Njk=Nx.base,ni=c(50,50),
                       prob.real=pcases,alltabs=FALSE)
    Nyx <- dataset$real.pop
    population <- list(beta=beta,population_seed=population.seed,
      Nx_construction_seed=1234,Nx.base=Nx.base,Nyx=Nyx,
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
    stage <- run.paper1.resumable(spec,paths,resume=TRUE,stop.after=20)
    validate.output(stage,spec,20L)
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
  }),envir=.GlobalEnv)
}

## Nonuniform
# run_paper1_2x10_nonuniform_production.R: population construction and production orchestration.
run.paper1.2x10.nonuniform <- function() {
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  eval(quote({
    paper1.source.functions(file.path(code.path,"run_paper1_2x4_parallel.R"),
      only="summarise.results")
family <- "2x10_nonuniform"
J <- 10; x <- 1:J; N <- 10000
s <- 10000; nsim <- 1000; workers <- 4
max.zero.rounds <- 3; master.seed <- 1234
scenarios <- list(
  list(order=1,tag="b02_n50", beta=c(-4.4,.2), ny=c(50,50)),
  list(order=2,tag="b02_n100",beta=c(-4.4,.2), ny=c(100,100)),
  list(order=3,tag="b12_n50", beta=c(-13,1.2), ny=c(50,50)),
  list(order=4,tag="b12_n100",beta=c(-13,1.2), ny=c(100,100)))

production.path <- file.path(code.path,"codex","results",
                             "production_2x10_nonuniform")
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
  population_seed=1234,master_seed=master.seed,
  seed_plan="L'Ecuyer-CMRG attempt streams v1",scenarios=scenarios,
  s=s,nsim=nsim,workers=workers,max.zero.rounds=max.zero.rounds,
  methods=methods,ordinary_svy=FALSE)

if(file.exists(master.file)){
  master.settings <- readRDS(master.file)
  if(!all(names(base.settings) %in% names(master.settings)) ||
     !identical(master.settings[names(base.settings)],base.settings))
    stop("Existing 2 x 10 non-uniform master settings differ.")
} else{
  set.seed(1234)
  Nx.base <- c(rmultinom(1,N,(2*J):(J+1)))
  betas <- list(b02=c(-4.4,.2),b12=c(-13,1.2))
  for(tag in names(betas)){
    beta <- betas[[tag]]
    population.seed <- .Random.seed
    pcases <- as.numeric(plogis(beta %*% rbind(1,x)))
    dataset <- pop.gen(JK=J,Njk=Nx.base,ni=c(50,50),
                       prob.real=pcases,alltabs=FALSE)
    Nyx <- dataset$real.pop
    population <- list(beta=beta,population_seed=population.seed,
      Nx_construction_seed=1234,Nx.base=Nx.base,Nyx=Nyx,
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
    stage <- run.paper1.resumable(spec,paths,resume=TRUE,stop.after=20)
    validate.output(stage,spec,20L)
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
  }),envir=.GlobalEnv)
}

# 2 x 2 x 2 simulations
# Population preparation: run_paper1_2x2x2_validation.R, before its test runs.
# Scenarios and production calls: run_paper1_2x2x2_production.R.
# Exclude validation experiments, family presentation summaries and plotting.
run.paper1.2x2x2 <- function() {
  local.library <- file.path(code.path,"codex","R-library")
  if(dir.exists(local.library)) .libPaths(c(local.library,.libPaths()))
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  eval(quote({
    paper1.source.functions(file.path(code.path,"run_paper1_2x4_parallel.R"),
      only="summarise.results")
    production.path <- file.path(code.path,"codex","results","production_2x2x2")
    dir.create(production.path,showWarnings=FALSE,recursive=TRUE)
family <- "2x2x2"
N <- 10000; s <- 10000; nsim <- 1000; workers <- 4
max.zero.rounds <- 3; master.seed <- 1234
xz <- all2xJ(list(x=0:1,z=0:1))
xz <- xz[order(xz[,1]),,drop=FALSE]
colnames(xz) <- c("x","z")
betas <- list(
  b1=c(qlogis(.02),log(1.25),log(1.05)),
  b2=c(qlogis(.02),log(1.5),log(1.25)))
rhos <- c(0,.5,.75,.9)
sample.sizes <- list(n25=c(25,25),n50=c(50,50))
methods <- paper1.2x2x2.methods

production.path <- file.path(code.path,"codex","results","production_2x2x2")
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
  sample_sizes=sample.sizes,population_seed=1234,master_seed=master.seed,
  population_construction="historical Px/Pz latent-normal XZ construction",
  seed_plan="L'Ecuyer-CMRG attempt streams v1",s=s,nsim=nsim,
  workers=workers,max.zero.rounds=max.zero.rounds,methods=methods,
  ordinary_svy=FALSE,true_benchmarks=8L)

if(file.exists(master.file)){
  master.settings <- readRDS(master.file)
  if(!identical(master.settings[names(base.settings)],base.settings))
    stop("Existing 2 x 2 x 2 master settings differ.")
} else{
  set.seed(1234)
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
    statistical_versions=list(multinomial="historical",MCEM="historical",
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
  }),envir=.GlobalEnv)
}

# SINASC 2024 RS application - currently reported Paper 1 analysis
# Explicit calls only, in order: sample(), methods(), finish() below.
# Source bodies: sinasc_2024_rs_3predictor_{sample,methods,finish}.R.
# N=95558, N1=3299; 100 cases + 100 controls; beta_N is the target.
# Keep parity_cat in complete.variables although it is not a model predictor.
# Selected/base seed=20261001, attempt=1; eMLE s=10000; proposal seeds unchanged.
# Existing application output paths are retained. Sourcing this master runs none.
# Shared statistical helpers are already loaded above and match the application.

## SINASC - sample
run.paper1.sinasc.sample <- function(application.path=code.path) {
# Single-sample Paper 1 pilot for SINASC 2024, Rio Grande do Sul
# This script does not modify the historical Paper 1 functions.

code.path <- normalizePath(application.path, winslash = "/", mustWork = TRUE)
output.dir <- file.path(code.path, "sinasc_2024_rs_3predictor")
dir.create(output.dir, showWarnings = FALSE, recursive = TRUE)

data.url <- paste0(
  "https://s3.sa-east-1.amazonaws.com/ckan.saude.gov.br/",
  "SINASC/csv/SINASC_2024_csv.zip"
)
zip.file <- tempfile(fileext = ".zip")
extract.dir <- tempfile("sinasc_2024_")
dir.create(extract.dir)
on.exit(unlink(c(zip.file, extract.dir), recursive = TRUE), add = TRUE)

download.file(data.url, zip.file, mode = "wb", quiet = FALSE)
zip.md5 <- unname(tools::md5sum(zip.file))
unzip(zip.file, files = "SINASC_2024.csv", exdir = extract.dir)
csv.file <- file.path(extract.dir, "SINASC_2024.csv")

needed <- c("contador", "CODMUNRES", "PESO", "SEMAGESTAC", "IDADEMAE",
            "ESCMAE2010", "CONSPRENAT", "QTDFILVIVO", "SEXO",
            "RACACORMAE", "GRAVIDEZ")
header <- names(read.csv(csv.file, sep = ";", nrows = 1,
                         colClasses = "character", check.names = FALSE))
classes <- rep("NULL", length(header))
classes[header %in% needed] <- "character"
dn <- read.csv(csv.file, sep = ";", colClasses = classes, na.strings = "",
               check.names = FALSE, strip.white = TRUE)
dn <- dn[!is.na(dn$CODMUNRES) & substr(dn$CODMUNRES, 1, 2) == "43", ]

as.number <- function(x) suppressWarnings(as.numeric(x))
gest <- as.number(dn$SEMAGESTAC)
weight <- as.number(dn$PESO)
keep <- !is.na(gest) & gest >= 37 & !is.na(weight) & dn$GRAVIDEZ == "1"
population <- dn[keep, ]
population$TLBW <- as.integer(weight[keep] < 2500)

population$age_cat <- cut(as.number(population$IDADEMAE),
  breaks = c(-Inf, 19, 34, Inf), labels = c("<20", "20-34", "35+"))
population$age_cat <- relevel(population$age_cat, ref = "20-34")
educ <- as.number(population$ESCMAE2010)
educ[!educ %in% 0:5] <- NA
population$educ_3 <- factor(
  ifelse(educ %in% 0:2, "0-2: up to primary II",
  ifelse(educ == 3, "3: secondary",
  ifelse(educ %in% 4:5, "4-5: higher", NA))),
  levels = c("0-2: up to primary II", "3: secondary", "4-5: higher"))
population$educ_3 <- relevel(population$educ_3, ref = "3: secondary")
prenatal <- as.number(population$CONSPRENAT)
prenatal[is.na(prenatal) | prenatal < 0 | prenatal > 98] <- NA
population$prenatal_cat <- cut(prenatal, breaks = c(-Inf, 3, 6, Inf),
  labels = c("0-3", "4-6", "7+"))
population$prenatal_cat <- relevel(population$prenatal_cat, ref = "7+")
previous.live <- as.number(population$QTDFILVIVO)
previous.live[is.na(previous.live) | previous.live < 0 |
                previous.live > 98] <- NA
population$parity_cat <- cut(previous.live, breaks = c(-Inf, 0, 2, Inf),
  labels = c("0", "1-2", "3+"))

model.variables <- c("age_cat", "educ_3", "prenatal_cat")
complete.variables <- c(model.variables, "parity_cat")
complete <- complete.cases(population[, complete.variables, drop = FALSE])
population <- droplevels(population[complete, ])
model.formula <- TLBW ~ age_cat + educ_3 + prenatal_cat
population.fit <- glm(model.formula, data = population, family = binomial())
beta.N <- coef(population.fit)
beta.names <- names(beta.N)

profile <- interaction(population[, model.variables, drop = FALSE],
                       drop = FALSE, sep = " | ")
Nx.full <- as.numeric(table(profile))
names(Nx.full) <- levels(profile)
N1x.full <- numeric(length(Nx.full))
names(N1x.full) <- names(Nx.full)
case.sum <- tapply(population$TLBW, profile, sum)
observed <- !is.na(case.sum)
N1x.full[names(case.sum)[observed]] <- as.numeric(case.sum[observed])
active <- Nx.full > 0
active.levels <- names(Nx.full)[active]
profile.active <- factor(profile, levels = active.levels)
Nx <- unname(Nx.full[active])
N1x <- unname(N1x.full[active])
N0x <- Nx - N1x
N1 <- sum(N1x)
Ny <- c(sum(N0x), N1)
J <- length(Nx)
if (N1 != 3299L || sum(Nx) != 95558L || J > 27L)
  stop("Unexpected fixed-population totals")

mm <- model.matrix(model.formula, data = population)
first.row <- match(active.levels, as.character(profile))
x <- unname(mm[first.row, -1, drop = FALSE])
colnames(x) <- colnames(mm)[-1]
rownames(x) <- active.levels

sample.flag <- function(sample.data) {
  warnings <- character(0)
  fit <- withCallingHandlers(
    glm(model.formula, data = sample.data, family = binomial(),
        control = glm.control(maxit = 50)),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  coefs <- coef(fit)
  ses <- summary(fit)$coefficients[, "Std. Error"]
  boundary <- any(fitted(fit) < 1e-8 | fitted(fit) > 1 - 1e-8)
  large <- any(abs(coefs[is.finite(coefs)]) > 10) ||
    any(ses[is.finite(ses)] > 10)
  flagged <- !isTRUE(fit$converged) || any(grepl("0 or 1", warnings)) ||
    boundary || large || !all(is.finite(coefs)) || !all(is.finite(ses)) ||
    fit$rank != ncol(model.matrix(fit))
  list(flagged = flagged, fit = fit, warnings = unique(warnings),
       boundary = boundary, large = large)
}

base.seed <- 20261001L
case.pool <- which(population$TLBW == 1)
control.pool <- which(population$TLBW == 0)
selected <- NULL
for (attempt in 1:1000) {
  attempt.seed <- base.seed + attempt - 1L
  set.seed(attempt.seed)
  take <- c(sample(case.pool, 100, replace = FALSE),
            sample(control.pool, 100, replace = FALSE))
  candidate <- population[take, ]
  diagnostic <- sample.flag(candidate)
  if (!diagnostic$flagged) {
    selected <- list(attempt = attempt, seed = attempt.seed, take = take,
                     data = candidate, diagnostic = diagnostic)
    break
  }
}
if (is.null(selected)) stop("No unflagged sample found in 1000 attempts")
if (selected$attempt != 1L || selected$seed != 20261001L)
  stop("Sample differs from the reported first accepted draw")

sample.data <- selected$data
sample.data$sample_row <- seq_len(nrow(sample.data))
sample.data$profile <- as.character(profile.active[selected$take])
sample.data$case_control_group <- ifelse(sample.data$TLBW == 1,
                                         "case", "control")
sample.profile <- factor(sample.data$profile, levels = active.levels)
n1x <- as.numeric(table(sample.profile[sample.data$TLBW == 1]))
n0x <- as.numeric(table(sample.profile[sample.data$TLBW == 0]))
nyx <- cbind(controls = n0x, cases = n1x)

profile.table <- data.frame(
  profile_id = seq_len(J), profile = active.levels,
  Nx = Nx, N1x = N1x, N0x = N0x, n0x = n0x, n1x = n1x,
  x, check.names = FALSE, stringsAsFactors = FALSE
)

log10.bounded.compositions <- function(Nx, N1, nyx) {
  if (!requireNamespace("gmp", quietly = TRUE))
    stop("Package 'gmp' is required for exact counting")
  lower <- nyx[, 2]
  upper <- Nx - nyx[, 1]
  caps <- upper - lower
  target <- N1 - sum(lower)
  if (target < 0 || any(caps < 0) || target > sum(caps))
    stop("Incompatible bounds")
  dp <- gmp::as.bigz(rep(0, target + 1))
  dp[1] <- 1
  for (cap in caps) {
    cap <- min(cap, target)
    cs <- c(gmp::as.bigz(0), cumsum(dp))
    k <- 0:target
    lo <- pmax(0, k - cap)
    dp <- cs[k + 2] - cs[lo + 1]
  }
  exact <- dp[target + 1]
  exact.character <- as.character(exact)
  leading <- substr(exact.character, 1, min(15, nchar(exact.character)))
  log10.count <- nchar(exact.character) - nchar(leading) +
    log10(as.numeric(leading))
  list(exact = exact, exact_character = exact.character,
       digits = nchar(exact.character), log10 = log10.count,
       target = target, lower = lower, upper = upper)
}
admissible <- log10.bounded.compositions(Nx, N1, nyx)

compatibility <- list(
  J = J,
  positive_integer_Nx = all(Nx > 0 & Nx == as.integer(Nx)),
  numeric_Nx = is.numeric(Nx),
  numeric_nyx = is.numeric(nyx),
  nyx_dimension = identical(dim(nyx), c(J, 2L)),
  sample_margins = colSums(nyx),
  sample_within_population_cells = all(n1x <= N1x) && all(n0x <= N0x),
  population_margin_identity = all(N1x + N0x == Nx),
  outcome_margin_identity = identical(as.numeric(sum(N1x)), as.numeric(N1)),
  feasible_outcome_bounds = sum(n1x) <= N1 && N1 <= sum(Nx - n0x),
  design_dimension = dim(x),
  design_full_rank = qr(cbind(1, x))$rank == ncol(cbind(1, x)),
  beta_length_matches_design = length(beta.N) == ncol(cbind(1, x)),
  sample_unflagged = !selected$diagnostic$flagged
)
if (!all(unlist(compatibility[c("positive_integer_Nx", "numeric_Nx",
  "numeric_nyx", "nyx_dimension", "sample_within_population_cells",
  "population_margin_identity", "outcome_margin_identity",
  "feasible_outcome_bounds", "design_full_rank",
  "beta_length_matches_design", "sample_unflagged")])))
  stop("Paper 1 input compatibility check failed")

sample.metadata <- list(
  data_url = data.url, zip_md5 = zip.md5, accessed = as.character(Sys.Date()),
  population_rule = paste("RS maternal residence; singleton; SEMAGESTAC >= 37;",
                          "known PESO; complete age, education and prenatal covariates"),
  outcome_rule = "PESO < 2500 grams",
  sample_rule = paste("Starting at base_seed, increment seed by one and select",
                      "the first 100-case/100-control sample without the",
                      "predefined operational quasi/near-separation flag."),
  base_seed = base.seed, selected_attempt = selected$attempt,
  selected_seed = selected$seed,
  R_version = R.version.string,
  RNGkind = RNGkind()
)

bundle <- list(
  metadata = sample.metadata,
  population = list(N = sum(Nx), Ny = Ny, N1 = N1, J = J,
                    Nx = Nx, N1x = N1x, N0x = N0x,
                    active_profiles = active.levels, x = x,
                    beta_N = beta.N, beta_names = beta.names),
  sample = list(individual = sample.data, nyx = nyx,
                profile_table = profile.table,
                cc_fit = selected$diagnostic$fit,
                warnings = selected$diagnostic$warnings),
  admissible_tables = admissible,
  compatibility = compatibility
)

saveRDS(bundle, file.path(output.dir, "sinasc_rs_3predictor_sample_bundle.rds"))
write.csv(sample.data,
          file.path(output.dir, "sinasc_rs_3predictor_sample_individual.csv"),
          row.names = FALSE, na = "")
write.csv(profile.table,
          file.path(output.dir, "sinasc_rs_3predictor_population_and_sample_table.csv"),
          row.names = FALSE, na = "")
write.csv(data.frame(coefficient = beta.names, beta_N = as.numeric(beta.N)),
          file.path(output.dir, "sinasc_rs_3predictor_beta_N.csv"), row.names = FALSE)
writeLines(c(
  paste0("selected_seed=", selected$seed),
  paste0("selected_attempt=", selected$attempt),
  paste0("J=", J), paste0("N=", sum(Nx)), paste0("N1=", N1),
  paste0("log10_admissible_tables=", sprintf("%.10f", admissible$log10)),
  paste0("admissible_table_integer_digits=", admissible$digits),
  paste0("zip_md5=", zip.md5)
), file.path(output.dir, "sinasc_rs_3predictor_sample_metadata.txt"))

cat("Frozen sample saved to", output.dir, "\n")
cat("Selected attempt:", selected$attempt, "seed:", selected$seed, "\n")
cat("J:", J, "N:", sum(Nx), "N1:", N1, "\n")
cat("log10 admissible tables:", sprintf("%.10f", admissible$log10), "\n")
}


## SINASC - methods
run.paper1.sinasc.methods <- function(application.path=code.path) {
# Estimation pilot for the frozen SINASC 2024 RS application sample
# Historical Paper 1 functions are loaded but never modified in this script.

code.path <- normalizePath(application.path, winslash = "/", mustWork = TRUE)
output.dir <- file.path(code.path, "sinasc_2024_rs_3predictor")
bundle.file <- file.path(output.dir, "sinasc_rs_3predictor_sample_bundle.rds")
if (!file.exists(bundle.file)) stop("Run run.paper1.sinasc.sample() first")

bundle <- readRDS(bundle.file)

Nx <- bundle$population$Nx
Ny <- bundle$population$Ny
N1 <- bundle$population$N1
x <- bundle$population$x
nyx <- bundle$sample$nyx
beta.N <- bundle$population$beta_N
beta.names <- bundle$population$beta_names
J <- bundle$population$J
y <- 0:1
assign("parp", beta.N, envir = .GlobalEnv)
assign("nyx", nyx, envir = .GlobalEnv)

run.method <- function(name, expr) {
  warnings <- character(0)
  error <- ""
  value <- NULL
  elapsed <- system.time({
    value <- tryCatch(
      withCallingHandlers(expr, warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }),
      error = function(e) {
        error <<- conditionMessage(e)
        NULL
      }
    )
  })[["elapsed"]]
  list(name = name, value = value, elapsed = unname(elapsed),
       status = if (nzchar(error)) "error" else "ok",
       error = error, warnings = unique(warnings))
}

logsumexp <- function(z) {
  m <- max(z)
  m + log(sum(exp(z - m)))
}

proposal.tables <- function(s, Nx, N1, nyx, p1x,
                            distribution = c("binomial", "multinomial"),
                            seed, batch.size = 10000) {
  distribution <- match.arg(distribution)
  set.seed(seed)
  J <- length(Nx)
  accepted <- 0L
  proposed <- 0L
  rounds <- 0L
  tables <- vector("list", 0L)
  logq <- vector("list", 0L)
  while (accepted < s) {
    rounds <- rounds + 1L
    b <- max(batch.size, s - accepted)
    if (distribution == "binomial") {
      z <- matrix(0, nrow = b, ncol = J)
      z[, -J] <- matrix(rbinom(b * (J - 1),
                              size = rep(Nx[-J], each = b),
                              prob = rep(p1x[-J], each = b)),
                        nrow = b, ncol = J - 1)
      z[, J] <- N1 - rowSums(z[, -J, drop = FALSE])
      lq <- rowSums(matrix(dbinom(c(z[, -J, drop = FALSE]),
                                  size = rep(Nx[-J], each = b),
                                  prob = rep(p1x[-J], each = b), log = TRUE),
                           nrow = b, ncol = J - 1))
    } else {
      prob <- p1x * Nx
      prob <- prob / sum(prob)
      z <- t(rmultinom(b, N1, prob))
      lq <- apply(z, 1, dmultinom, prob = prob, log = TRUE)
    }
    admissible <- rowSums(z) == N1 &
      apply(z >= matrix(nyx[, 2], b, J, byrow = TRUE), 1, all) &
      apply(z <= matrix(Nx - nyx[, 1], b, J, byrow = TRUE), 1, all)
    proposed <- proposed + b
    if (any(admissible)) {
      tables[[length(tables) + 1L]] <- z[admissible, , drop = FALSE]
      logq[[length(logq) + 1L]] <- lq[admissible]
      accepted <- accepted + sum(admissible)
    }
    if (rounds >= 1000L && accepted == 0L)
      stop("No admissible proposal tables after 1000 batches")
  }
  N1x <- do.call(rbind, tables)[seq_len(s), , drop = FALSE]
  logq <- unlist(logq, use.names = FALSE)[seq_len(s)]
  logwt <- -logq
  logwt <- logwt - logsumexp(logwt)
  list(N1j = N1x,
       N_jk = matrix(Nx, nrow = s, ncol = J, byrow = TRUE),
       log_q = logq, log_wt = logwt, wt = exp(logwt),
       diagnostics = list(requested = s, retained = nrow(N1x),
         proposed = proposed, accepted_total = accepted,
         acceptance_rate = accepted / proposed, batches = rounds,
         distribution = distribution, seed = seed,
         batch_size = batch.size))
}

stable.emle <- function(param, x, Ny, Nx, nyx, N1x, logwt) {
  X <- cbind("(Intercept)" = 1, x)
  s <- nrow(N1x)
  N <- sum(Ny)
  constant <- rep(lfactorial(N) - lchoose(Ny[2], sum(nyx[, 2])) -
                    lchoose(Ny[1], sum(nyx[, 1])), s)
  for (j in seq_len(ncol(N1x))) {
    constant <- constant + Nx[j] * log(Nx[j] / N) -
      lfactorial(Nx[j] - N1x[, j] - nyx[j, 1]) -
      lfactorial(N1x[, j] - nyx[j, 2]) -
      lfactorial(nyx[j, 1]) - lfactorial(nyx[j, 2])
  }
  evaluate <- function(beta, derivatives = FALSE) {
    eta <- c(X %*% beta)
    log1pexp <- pmax(eta, 0) + log1p(exp(-abs(eta)))
    logL <- constant + c(N1x %*% eta) - sum(Nx * log1pexp)
    z <- logL + logwt
    log_est <- logsumexp(z)
    if (!derivatives) return(list(log_est = log_est, logL = logL))
    mix <- exp(z - log_est)
    p <- plogis(eta)
    scores <- (N1x - matrix(Nx * p, s, length(Nx), byrow = TRUE)) %*% X
    score <- colSums(scores * mix)
    H.table <- -crossprod(X, X * (Nx * p * (1 - p)))
    second <- H.table + crossprod(scores, scores * mix) - tcrossprod(score)
    info <- -second
    list(log_est = log_est, logL = logL, mix = mix,
         scores = scores, score = score, info = info)
  }
  objective <- function(beta) {
    z <- evaluate(beta, derivatives = TRUE)
    value <- -z$log_est
    attr(value, "gradient") <- -z$score
    value
  }
  fit <- nlm(objective, p = param, hessian = TRUE, iterlim = 200)
  final <- evaluate(fit$estimate, derivatives = TRUE)
  inv.info <- solve(final$info)
  a <- exp(final$logL + logwt - max(final$logL + logwt))
  Vhat <- cov(final$scores * a) / (s * mean(a)^2)
  cvar <- inv.info + inv.info %*% Vhat %*% inv.info
  se <- sqrt(diag(cvar))
  list(fit = fit, estimate = fit$estimate, se = se, covariance = cvar,
       info = final$info, score = final$score,
       likelihood_ess = 1 / sum(final$mix^2),
       proposal_weight_ess = 1 / sum(exp(logwt)^2),
       log_estimated_likelihood = final$log_est)
}

fit.wmcem.application <- function(param, x, Ny, nyx, IS, wt, s, wake) {
  aux <- MCEM2way_cc(param = wake[, "Coef"], x = x, Ny = Ny,
                     Nx = IS$N_jk, N1x = IS$N1j, wt = wt,
                     nyx = nyx, s = s)
  invinfo <- solve(aux$hessian)
  covUw <- cov(ell.table(param = aux$estimate, x = x, Nx = IS$N_jk,
                         N1x = IS$N1j, deriv = TRUE)$dfn)
  sandcov <- invinfo %*% covUw %*% invinfo + invinfo
  list(estimate = aux$estimate, se = sqrt(diag(sandcov)), raw = aux)
}

fit.wmle.Nx.application <- function(param, x, y, Ny, Nx, nyx) {
  data_svy <- data.to.units(y = y, x = x, Ny = Ny, nyx = nyx)
  lw.application <- function(beta, deriv = FALSE) {
    p <- p1gx.logis(param = beta, x = x)
    N1x.est <- nyx[, 2] * Ny[2] / sum(nyx[, 2])
    ell <- sum(N1x.est * log(p) + (Nx - N1x.est) * log1p(-p) +
                 Nx * log(Nx / sum(Ny)))
    if (!deriv) return(ell)
    derivatives <- deriv.ell(param = beta, x = x,
                             Nx = matrix(Nx, nrow = 1),
                             N1x = matrix(N1x.est, nrow = 1),
                             hessian = TRUE)
    profile <- c(rep(seq_along(Nx), nyx[, 2]),
                 rep(seq_along(Nx), nyx[, 1]))
    outcome <- c(rep(1, sum(nyx[, 2])), rep(0, sum(nyx[, 1])))
    weights <- c(rep(Ny[2] / sum(nyx[, 2]), sum(nyx[, 2])),
                 rep(Ny[1] / sum(nyx[, 1]), sum(nyx[, 1])))
    Ix <- matrix(0, nrow = length(profile), ncol = length(Nx))
    Ix[cbind(seq_along(profile), profile)] <- 1
    I1x <- Ix * outcome
    Uu <- deriv.ell(param = beta, x = x, Nx = Ix, N1x = I1x)$gradient
    UuUuT <- ALLcombsPROD(Uu, 2)
    covU <- matrix(colSums(weights * (weights - 1) * UuUuT),
                   ncol = length(beta), byrow = TRUE)
    list(fn = ell, gradient = derivatives$gradient,
         hessian = derivatives$hessian, covU = covU)
  }
  objective <- function(beta) {
    value <- lw.application(beta, deriv = TRUE)
    answer <- -value$fn
    attr(answer, "gradient") <- -value$gradient
    answer
  }
  aux <- nlm(objective, p = param, hessian = TRUE)
  covUw <- lw.application(aux$estimate, deriv = TRUE)$covU
  invinfo <- solve(aux$hessian)
  sandcov <- invinfo %*% covUw %*% invinfo
  list(estimate = aux$estimate, se = sqrt(diag(sandcov)), raw = aux)
}

fit.survey.application <- function(calibration = c("main_X", "main_YX",
                                                    "joint_X")) {
  calibration <- match.arg(calibration)
  if (!requireNamespace("survey", quietly = TRUE))
    stop("Package 'survey' is unavailable")
  sample <- bundle$sample$individual
  sample$y <- sample$TLBW
  sample$w <- ifelse(sample$y == 1, Ny[2] / 100, Ny[1] / 100)
  sample$yf <- factor(sample$y)
  sample$profile_factor <- factor(sample$profile,
    levels = bundle$population$active_profiles)
  design <- survey::svydesign(id = ~1, strata = ~yf, weights = ~w,
                              data = sample)
  if (calibration == "joint_X") {
    pop <- Nx
    names(pop) <- c("(Intercept)",
      paste0("profile_factor", bundle$population$active_profiles[-1]))
    pop[1] <- sum(Nx)
    design.cal <- survey::calibrate(design, ~profile_factor,
                                    population = pop,
                                    bounds = c(1e-4, Inf))
  } else {
    formula <- ~age_cat + educ_3 + prenatal_cat
    pop <- colSums(cbind(1, x) * Nx)
    names(pop) <- c("(Intercept)", colnames(x))
    if (calibration == "main_YX") {
      formula <- ~age_cat + educ_3 + prenatal_cat + y
      pop <- c(pop, y = Ny[2])
    }
    design.cal <- survey::calibrate(design, formula,
                                    population = pop,
                                    bounds = c(1e-4, Inf))
  }
  fit <- survey::svyglm(TLBW ~ age_cat + educ_3 + prenatal_cat,
                        design = design.cal, family = quasibinomial())
  list(estimate = coef(fit), se = summary(fit)$coefficients[, 2], raw = fit)
}

method.rows <- function(run) {
  if (is.null(run$value)) {
    return(data.frame(method = run$name, coefficient = beta.names,
      estimate = NA_real_, SE = NA_real_, beta_N = as.numeric(beta.N),
      difference = NA_real_, elapsed_seconds = run$elapsed,
      status = run$status, warnings = paste(run$warnings, collapse = " | "),
      error = run$error, stringsAsFactors = FALSE))
  }
  value <- run$value
  if (is.matrix(value) && "Coef" %in% colnames(value)) {
    estimate <- value[, "Coef"]
    se.name <- intersect(c("SE", "SEu"), colnames(value))[1]
    se <- if (length(se.name)) value[, se.name] else rep(NA_real_, length(estimate))
  } else {
    estimate <- value$estimate
    se <- value$se
  }
  data.frame(method = run$name, coefficient = beta.names,
    estimate = as.numeric(estimate), SE = as.numeric(se),
    beta_N = as.numeric(beta.N), difference = as.numeric(estimate - beta.N),
    elapsed_seconds = run$elapsed, status = run$status,
    warnings = paste(run$warnings, collapse = " | "), error = run$error,
    stringsAsFactors = FALSE)
}

results <- list()
checkpoint <- function() saveRDS(results,
  file.path(output.dir, "sinasc_rs_3predictor_checkpoint.rds"))

results$cc <- run.method("Case-control logistic", {
  cc2JK(parp = beta.N, x = x, Ni = Ny, nijk = nyx)
})
if (is.null(results$cc$value))
  stop("Case-control fit failed: ", results$cc$error)
param <- results$cc$value[, "Coef"]
names(param) <- beta.names
checkpoint()

# Put the largest population profile last for the binomial proposal's
# margin-determined final category. This is a recorded permutation only.
order.bin <- seq_len(J)
x.bin <- x[order.bin, , drop = FALSE]
Nx.bin <- Nx[order.bin]
nyx.bin <- nyx[order.bin, , drop = FALSE]
p1.bin <- c(plogis(cbind(1, x.bin) %*% param))
p1.multi <- c(plogis(cbind(1, x) %*% param))

results$proposal_binomial <- run.method("Binomial proposal generation", {
  proposal.tables(10000, Nx.bin, N1, nyx.bin, p1.bin,
                  "binomial", seed = 20261101L)
})
if (!is.null(results$proposal_binomial$value)) {
  ISb <- results$proposal_binomial$value
  saveRDS(ISb, file.path(output.dir, "sinasc_rs_3predictor_IS_binomial_s10000.rds"),
          compress = "xz")
  results$emle_binomial <- run.method("eMLE binomial", {
    stable.emle(param, x.bin, Ny, Nx.bin, nyx.bin, ISb$N1j, ISb$log_wt)
  })
} else {
  results$emle_binomial <- run.method("eMLE binomial",
                                      stop("Binomial proposal failed"))
}
checkpoint()

results$proposal_multinomial <- run.method("Multinomial proposal generation", {
  proposal.tables(10000, Nx, N1, nyx, p1.multi,
                  "multinomial", seed = 20261102L)
})
if (!is.null(results$proposal_multinomial$value)) {
  ISm <- results$proposal_multinomial$value
  saveRDS(ISm, file.path(output.dir, "sinasc_rs_3predictor_IS_multinomial_s10000.rds"),
          compress = "xz")
  results$emle_multinomial <- run.method("eMLE multinomial", {
    stable.emle(param, x, Ny, Nx, nyx, ISm$N1j, ISm$log_wt)
  })
} else {
  results$emle_multinomial <- run.method("eMLE multinomial",
                                         stop("Multinomial proposal failed"))
}
checkpoint()

results$wakefield <- run.method("Wakefield binomial approximation", {
  ATRUE2JK(param = param, x = x, Ni = Ny[2], nijk = nyx,
           Nj = Nx, apprx = "binom")
})
checkpoint()

run.wmcem <- FALSE # A natural trial exceeded 180 seconds without completing.
if (run.wmcem && !is.null(results$proposal_binomial$value) &&
    !is.null(results$wakefield$value)) {
  ISb.original <- list(N1j = ISb$N1j,
                       N_jk = matrix(Nx.bin, nrow = 10000, ncol = J,
                                     byrow = TRUE))
  assign("nyx", nyx.bin, envir = .GlobalEnv)
  results$wmcem <- run.method("wMCEM", {
    fit.wmcem.application(param, x.bin, Ny, nyx.bin, ISb.original,
                          ISb$wt, 10000, results$wakefield$value)
  })
  assign("nyx", nyx, envir = .GlobalEnv)
} else {
  results$wmcem <- list(name = "wMCEM", value = NULL, elapsed = 180,
    status = "stopped", warnings = character(0), error = paste(
      "The historical wMCEM path did not complete naturally after more than",
      "180 seconds and was stopped without altering the method."))
}
checkpoint()

results$wmle_Nx <- run.method("Known-X-margin weighted likelihood", {
  fit.wmle.Nx.application(param, x, y, Ny, Nx, nyx)
})
checkpoint()

sample.zero.yx <- sum(nyx == 0)
results$mcrake <- list(name = "MCrake", value = NULL, elapsed = 0,
  status = "not_applicable", warnings = character(0),
  error = paste(sample.zero.yx,
    "of", 2 * J, "sample Yx cells are zero; the historical MCrake",
    "cell-calibration covariance is singular for positive unsampled targets"))

results$survey_main_X <- run.method("Survey calibration: main X margins", {
  fit.survey.application("main_X")
})
results$survey_main_YX <- run.method("Survey calibration: main X and Y margins", {
  fit.survey.application("main_YX")
})
results$survey_joint_X <- run.method("Survey calibration: joint Nx", {
  fit.survey.application("joint_X")
})
checkpoint()

method.keys <- c("cc", "emle_binomial", "emle_multinomial", "wakefield",
                 "wmcem", "wmle_Nx", "mcrake", "survey_main_X",
                 "survey_main_YX", "survey_joint_X")
result.table <- do.call(rbind, lapply(results[method.keys], method.rows))
write.csv(result.table,
          file.path(output.dir, "sinasc_rs_3predictor_results.csv"),
          row.names = FALSE, na = "")
saveRDS(list(results = results, result_table = result.table,
             settings = list(s = 10000, beta_names = beta.names,
                             binomial_order = order.bin)),
        file.path(output.dir, "sinasc_rs_3predictor_results.rds"))

cat("Pilot complete. Results saved to", output.dir, "\n")
}


## SINASC - finish
run.paper1.sinasc.finish <- function(application.path=code.path) {
# Finish independent methods after the high-J eMLE/wMCEM diagnostic run.

code.path <- normalizePath(application.path, winslash = "/", mustWork = TRUE)
output.dir <- file.path(code.path, "sinasc_2024_rs_3predictor")
bundle <- readRDS(file.path(output.dir, "sinasc_rs_3predictor_sample_bundle.rds"))
checkpoint.file <- file.path(output.dir,
                             "sinasc_rs_3predictor_checkpoint.rds")
results <- readRDS(checkpoint.file)

Nx <- bundle$population$Nx
Ny <- bundle$population$Ny
x <- bundle$population$x
nyx <- bundle$sample$nyx
beta.N <- bundle$population$beta_N
beta.names <- bundle$population$beta_names
y <- 0:1
assign("parp", beta.N, envir = .GlobalEnv)
assign("nyx", nyx, envir = .GlobalEnv)
param <- results$cc$value[, "Coef"]

run.method <- function(name, expr) {
  warnings <- character(0)
  error <- ""
  value <- NULL
  elapsed <- system.time({
    value <- tryCatch(
      withCallingHandlers(expr, warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }),
      error = function(e) {
        error <<- conditionMessage(e)
        NULL
      }
    )
  })[["elapsed"]]
  list(name = name, value = value, elapsed = unname(elapsed),
       status = if (nzchar(error)) "error" else "ok", error = error,
       warnings = unique(warnings))
}

fit.wmle.Nx.application <- function(param, x, y, Ny, Nx, nyx) {
  data_svy <- data.to.units(y = y, x = x, Ny = Ny, nyx = nyx)
  lw.application <- function(beta, deriv = FALSE) {
    p <- p1gx.logis(param = beta, x = x)
    N1x.est <- nyx[, 2] * Ny[2] / sum(nyx[, 2])
    ell <- sum(N1x.est * log(p) + (Nx - N1x.est) * log1p(-p) +
                 Nx * log(Nx / sum(Ny)))
    if (!deriv) return(ell)
    derivatives <- deriv.ell(param = beta, x = x,
                             Nx = matrix(Nx, nrow = 1),
                             N1x = matrix(N1x.est, nrow = 1),
                             hessian = TRUE)
    profile <- c(rep(seq_along(Nx), nyx[, 2]),
                 rep(seq_along(Nx), nyx[, 1]))
    outcome <- c(rep(1, sum(nyx[, 2])), rep(0, sum(nyx[, 1])))
    weights <- c(rep(Ny[2] / sum(nyx[, 2]), sum(nyx[, 2])),
                 rep(Ny[1] / sum(nyx[, 1]), sum(nyx[, 1])))
    Ix <- matrix(0, nrow = length(profile), ncol = length(Nx))
    Ix[cbind(seq_along(profile), profile)] <- 1
    I1x <- Ix * outcome
    Uu <- deriv.ell(param = beta, x = x, Nx = Ix, N1x = I1x)$gradient
    UuUuT <- ALLcombsPROD(Uu, 2)
    covU <- matrix(colSums(weights * (weights - 1) * UuUuT),
                   ncol = length(beta), byrow = TRUE)
    list(fn = ell, gradient = derivatives$gradient,
         hessian = derivatives$hessian, covU = covU)
  }
  objective <- function(beta) {
    value <- lw.application(beta, deriv = TRUE)
    answer <- -value$fn
    attr(answer, "gradient") <- -value$gradient
    answer
  }
  aux <- nlm(objective, p = param, hessian = TRUE)
  covUw <- lw.application(aux$estimate, deriv = TRUE)$covU
  invinfo <- solve(aux$hessian)
  sandcov <- invinfo %*% covUw %*% invinfo
  list(estimate = aux$estimate, se = sqrt(diag(sandcov)), raw = aux)
}

fit.survey.application <- function(calibration = c("main_X", "main_YX",
                                                    "joint_X")) {
  calibration <- match.arg(calibration)
  if (!requireNamespace("survey", quietly = TRUE))
    stop("Package 'survey' is unavailable")
  sample <- bundle$sample$individual
  sample$y <- sample$TLBW
  sample$w <- ifelse(sample$y == 1, Ny[2] / 100, Ny[1] / 100)
  sample$yf <- factor(sample$y)
  sample$profile_factor <- factor(sample$profile,
    levels = bundle$population$active_profiles)
  design <- survey::svydesign(id = ~1, strata = ~yf, weights = ~w,
                              data = sample)
  if (calibration == "joint_X") {
    pop <- Nx
    names(pop) <- c("(Intercept)",
      paste0("profile_factor", bundle$population$active_profiles[-1]))
    pop[1] <- sum(Nx)
    design.cal <- survey::calibrate(design, ~profile_factor,
                                    population = pop,
                                    bounds = c(1e-4, Inf))
  } else {
    formula <- ~age_cat + educ_3 + prenatal_cat
    pop <- colSums(cbind(1, x) * Nx)
    names(pop) <- c("(Intercept)", colnames(x))
    if (calibration == "main_YX") {
      formula <- ~age_cat + educ_3 + prenatal_cat + y
      pop <- c(pop, y = Ny[2])
    }
    design.cal <- survey::calibrate(design, formula, population = pop,
                                    bounds = c(1e-4, Inf))
  }
  fit <- survey::svyglm(TLBW ~ age_cat + educ_3 + prenatal_cat,
                        design = design.cal, family = quasibinomial())
  list(estimate = coef(fit), se = summary(fit)$coefficients[, 2], raw = fit)
}

results$wmcem <- list(name = "wMCEM", value = NULL, elapsed = NA_real_,
  status = "stopped", warnings = character(0),
  error = paste("The historical wMCEM path did not complete naturally after",
                "several minutes and was stopped without altering the method."))

# eMLE time includes generation of its 10,000 proposal tables.
if (is.null(results$emle_binomial$fit_elapsed))
  results$emle_binomial$fit_elapsed <- results$emle_binomial$elapsed
if (is.null(results$emle_multinomial$fit_elapsed))
  results$emle_multinomial$fit_elapsed <- results$emle_multinomial$elapsed
results$emle_binomial$elapsed <- results$emle_binomial$fit_elapsed +
  results$proposal_binomial$elapsed
results$emle_multinomial$elapsed <- results$emle_multinomial$fit_elapsed +
  results$proposal_multinomial$elapsed
results$wmcem$elapsed <- 180
results$wmcem$error <- paste("The historical wMCEM path did not complete",
  "naturally after more than 180 seconds and was stopped without altering",
  "the method.")

results$wmle_Nx <- run.method("Known-X-margin weighted likelihood", {
  fit.wmle.Nx.application(param, x, y, Ny, Nx, nyx)
})

zero.yx <- sum(nyx == 0)
results$mcrake <- list(name = "MCrake", value = NULL, elapsed = 0,
  status = "not_applicable", warnings = character(0),
  error = paste(zero.yx, "of", 2 * length(Nx),
    "sample Yx cells are zero; historical MCrake's Yx cell-calibration",
    "covariance is singular for positive unsampled targets."))

results$survey_main_X <- run.method("Survey calibration: main X margins", {
  fit.survey.application("main_X")
})
results$survey_main_YX <- run.method("Survey calibration: main X and Y margins", {
  fit.survey.application("main_YX")
})
results$survey_joint_X <- run.method("Survey calibration: joint Nx", {
  fit.survey.application("joint_X")
})
saveRDS(results, checkpoint.file)

method.rows <- function(run) {
  if (is.null(run$value)) return(data.frame(
    method = run$name, coefficient = beta.names, estimate = NA_real_,
    SE = NA_real_, beta_N = as.numeric(beta.N), difference = NA_real_,
    elapsed_seconds = run$elapsed, status = run$status,
    warnings = paste(run$warnings, collapse = " | "), error = run$error,
    stringsAsFactors = FALSE))
  value <- run$value
  if (is.matrix(value) && "Coef" %in% colnames(value)) {
    estimate <- value[, "Coef"]
    se.name <- intersect(c("SE", "SEu"), colnames(value))[1]
    se <- if (length(se.name)) value[, se.name] else rep(NA_real_, length(estimate))
  } else {
    estimate <- value$estimate
    se <- value$se
  }
  data.frame(method = run$name, coefficient = beta.names,
    estimate = as.numeric(estimate), SE = as.numeric(se),
    beta_N = as.numeric(beta.N), difference = as.numeric(estimate - beta.N),
    elapsed_seconds = run$elapsed, status = run$status,
    warnings = paste(run$warnings, collapse = " | "), error = run$error,
    stringsAsFactors = FALSE)
}

method.keys <- c("cc", "emle_binomial", "emle_multinomial", "wakefield",
                 "wmcem", "wmle_Nx", "mcrake", "survey_main_X",
                 "survey_main_YX", "survey_joint_X")
result.table <- do.call(rbind, lapply(results[method.keys], method.rows))
write.csv(result.table,
          file.path(output.dir, "sinasc_rs_3predictor_results.csv"),
          row.names = FALSE, na = "")
saveRDS(list(results = results, result_table = result.table),
        file.path(output.dir, "sinasc_rs_3predictor_results.rds"))

invisible(list(results = results, result_table = result.table))
}

# Manuscript outputs - explicit calls only; accepted input objects are read-only.
# Sources: paper1_reproducible/R/04_build_results.R and 05_make_figures_tables.R;
# manuscript_results_packet_20260825/build_manuscript_packet.R (beta_N reference).
# No simulation or application fitting is called. Only the saved population GLM
# is reconstructed, as in 04_build_results.R. output.dir=NULL returns tables.

paper1.output.methods <- function(family) {
  if(family=="2x2x2") return(paper1.2x2x2.methods)
  c("cc","eMLE_b","eMLE_m","Wake_b","wMCEM","wMLE_Nx",
    "MCrake_wMLE","svy_X","svy_YX")
}

# Exact bounded-composition counts; inclusion-exclusion, never table enumeration.
# This is the count documented in the accepted final-table validation notes.
paper1.output.count <- function(Nx,N1,nyx) {
  if(!requireNamespace("gmp",quietly=TRUE)) stop("Package 'gmp' is required")
  R <- N1-sum(nyx[,2]); caps <- Nx-rowSums(nyx); J <- length(Nx)
  if(R<0 || any(caps<0) || R>sum(caps)) stop("Incompatible saved sample")
  shifts <- 0; signs <- 1
  for(cap in caps[caps<R]) {
    next.shifts <- shifts+cap+1
    keep <- next.shifts<=R
    signs <- c(signs,-signs[keep]); shifts <- c(shifts,next.shifts[keep])
  }
  sum(signs*gmp::chooseZ(R-shifts+J-1,J-1))
}

paper1.output.data <- function(families=c("2x4_uniform","2x4_nonuniform",
  "2x10_uniform","2x10_nonuniform","2x2x2"), root=code.path,
  allow.partial=FALSE) {
  directories <- c(`2x4_uniform`="production",
    `2x4_nonuniform`="production_2x4_nonuniform",
    `2x10_uniform`="production_2x10_uniform",
    `2x10_nonuniform`="production_2x10_nonuniform",`2x2x2`="production_2x2x2")
  if(!all(families %in% names(directories))) stop("Unknown Paper 1 family")
  summaries <- boxes <- populations <- list(); missing <- character(0)
  for(family in families) {
    expected <- if(family=="2x2x2")
      as.vector(outer(c("b1_rho0","b1_rho05","b1_rho075","b1_rho09",
        "b2_rho0","b2_rho05","b2_rho075","b2_rho09"),c("n25","n50"),paste,sep="_")) else
      as.vector(outer(c("b02","b12"),if(grepl("2x10",family)) c("n50","n100") else
        c("n25","n50"),paste,sep="_"))
    files <- sort(list.files(file.path(root,"codex","results",directories[family]),
      "_results[.]rds$",full.names=TRUE))
    found <- character(0)
    for(file in files) {
      z <- readRDS(file)
      if(!isTRUE(z$completed) || !identical(as.integer(z$completed_replications),1000L)) next
      tag <- if(!is.null(z$settings$scenario_tag)) z$settings$scenario_tag else z$settings$tag
      if(!tag %in% expected || tag %in% found) stop("Unexpected/duplicate scenario: ",tag)
      found <- c(found,tag); methods <- paper1.output.methods(family)
      if(!all(methods %in% z$settings$methods) || length(z$samples)!=1000L)
        stop("Incomplete accepted object: ",file)
      p <- z$population; Nx <- rowSums(p$Nyx); Ny <- colSums(p$Nyx)
      if(family=="2x2x2") {
        support <- as.data.frame(z$settings$x); names(support) <- c("x","z")
        fit <- glm(cbind(p$Nyx[,2],p$Nyx[,1])~x+z,family=binomial(),data=support)
      } else {
        support <- data.frame(x=as.numeric(z$settings$x))
        fit <- glm(cbind(p$Nyx[,2],p$Nyx[,1])~x,family=binomial(),data=support)
      }
      betaN <- unname(coef(fit))
      if(!isTRUE(fit$converged) || any(!is.finite(betaN))) stop("Population GLM failed: ",tag)
      # Counts depend on the residual total and binding capacities only. Many
      # stored samples have identical bounds; evaluate each distinct count once.
      count.keys <- vapply(z$samples,function(n) {
        R <- Ny[2]-sum(n[,2]); caps <- Nx-rowSums(n)
        if(R<0 || any(caps<0) || R>sum(caps)) stop("Incompatible saved sample")
        paste(c(R,sort(caps[caps<R])),collapse=",")
      },character(1))
      first <- which(!duplicated(count.keys))
      counts.unique <- vapply(first,function(i)
        as.character(paper1.output.count(Nx,Ny[2],z$samples[[i]])),character(1))
      counts.text <- counts.unique[match(count.keys,count.keys[first])]
      counts <- gmp::as.bigz(counts.text[order(nchar(counts.text),counts.text)])
      nr <- length(counts)
      med <- as.character((counts[nr/2]+counts[nr/2+1]) %/% 2)
      if(as.logical((counts[nr/2]+counts[nr/2+1]) %% 2 != 0)) med <- paste0(med,".5")
      for(b in sort(unique(z$results$beta_index))) for(method in methods) {
        a <- z$results[z$results$beta_index==b & z$results$method==method,,drop=FALSE]
        if(nrow(a)!=1000L) stop("Unexpected replication count: ",tag," / ",method)
        ok <- is.finite(a$estimate); ok.se <- is.finite(a$SE); ok.int <- ok & ok.se
        est <- a$estimate[ok]; se <- a$SE[ok.se]; truth <- betaN[b+1L]
        covered <- abs(a$estimate[ok.int]-truth)<=qnorm(.975)*a$SE[ok.int]
        row <- data.frame(family=family,scenario=tag,
          beta_setting=sub("_n(25|50|100)$","",tag),
          target_rho=if(family=="2x2x2") p$target_rho else NA_real_,
          realized_binary_correlation=if(family=="2x2x2") p$realized_binary_correlation else NA_real_,
          sample_controls=z$settings$sample_size[1],sample_cases=z$settings$sample_size[2],
          coefficient=c("intercept","betaX","betaZ")[b+1L],beta_index=b,
          reference="betaN",betaN=truth,beta0=z$settings$beta[b+1L],
          generating_betaX=z$settings$beta[2],
          generating_betaZ=if(family=="2x2x2") z$settings$beta[3] else NA_real_,method=method,
          mean_estimate=if(length(est)) mean(est) else NA_real_,
          signed_bias=if(length(est)) mean(est)-truth else NA_real_,
          empirical_SD=if(length(est)>1) sd(est) else NA_real_,
          MSE=if(length(est)) mean((est-truth)^2) else NA_real_,
          RMSE=if(length(est)) sqrt(mean((est-truth)^2)) else NA_real_,
          mean_SE=if(length(se)) mean(se) else NA_real_,median_SE=if(length(se)) median(se) else NA_real_,
          Wald_coverage=if(length(covered)) mean(covered) else NA_real_,
          intended_replications=1000L,finite_estimates=sum(ok),finite_SE=sum(ok.se),
          finite_intervals=sum(ok.int),coverage_denominator=sum(ok.int),
          mean_time=mean(a$elapsed_time,na.rm=TRUE),median_time=median(a$elapsed_time,na.rm=TRUE),
          population_cases=Ny[2],admissible_tables_median=med,
          admissible_tables_minimum=as.character(counts[1]),
          admissible_tables_maximum=as.character(counts[nr]),importance_sampling_s=z$settings$s,
          source_result=basename(file),stringsAsFactors=FALSE)
        summaries[[length(summaries)+1L]] <- row
        if(b>0) boxes[[length(boxes)+1L]] <- data.frame(family=family,scenario=tag,
          coefficient=row$coefficient,method=method,replication=a$replication,
          estimate=a$estimate,beta0=row$beta0,betaN=truth,stringsAsFactors=FALSE)
      }
      populations[[paste(family,tag,sep="::")]] <- betaN
    }
    missing <- c(missing,paste(family,setdiff(expected,found),sep="::")[seq_along(setdiff(expected,found))])
  }
  if(length(missing)) {
    message <- paste("Missing accepted production scenarios:",paste(missing,collapse=", "))
    if(!allow.partial) stop(message) else warning(message)
  }
  summary <- do.call(rbind,summaries)
  if(is.null(summary)) stop("No accepted production results found")
  summary$SD_medianSE_ratio <- summary$empirical_SD/summary$median_SE
  summary$finite_estimate_proportion <- summary$finite_estimates/summary$intended_replications
  summary$finite_interval_proportion <- summary$finite_intervals/summary$intended_replications
  list(summary=summary,boxplot.data=do.call(rbind,boxes),betaN=populations,missing=missing)
}

# Never replace an accepted file (or a previous candidate) during output generation.
paper1.output.path <- function(output.dir,name) {
  dir.create(output.dir,recursive=TRUE,showWarnings=FALSE)
  path <- file.path(output.dir,name)
  if(file.exists(path)) stop("Refusing to overwrite existing output: ",path)
  path
}

paper1.output.latex <- function(tab,methods,coefficient) {
  escape <- function(x) gsub("_","\\_",x,fixed=TRUE)
  fmt <- function(x,d=4) ifelse(is.finite(x),formatC(x,format="f",digits=d),"--")
  joint <- "target_rho" %in% names(tab)
  leading <- if(joint) c("Setting","$\\rho$","$n_{1+}$","$\\beta_N$") else
    c("$n_{1+}$","$\\beta_0$","$\\beta_N$")
  nc <- length(leading)+length(methods)
  lines <- c("\\begin{table*}[!h]","\\centering",
    paste0("\\caption{Final-production results for ",escape(coefficient),
      "; bias, direct empirical MSE and Wald coverage relative to $\\beta_N$.}"),
    "\\scalebox{0.60}{%",paste0("\\begin{tabular}{",paste(rep("c",nc),collapse=""),"}"),
    "\\hline",paste0(paste(c(leading,escape(methods)),collapse=" & ")," \\\\"))
  fields <- c(mean_estimate="Average of estimated coefficients",
    signed_bias_betaN="Signed bias relative to $\\beta_N$",
    mean_estimated_SE="Average of estimated standard errors",
    wald_coverage_betaN_percent="Coverage probability $\\times 100$",
    empirical_SD="Standard deviation of estimated coefficients",
    MSE_betaN_times_100="Direct empirical MSE $\\times 100$",
    mean_time_seconds="Mean final-production computational time (seconds)",
    finite_estimates="Finite estimates / finite confidence intervals")
  for(field in names(fields)) {
    lines <- c(lines,paste0("\\multicolumn{",nc,"}{l}{\\textit{",fields[[field]],"}} \\\\"))
    for(tag in unique(tab$scenario)) {
      a <- tab[tab$scenario==tag,]; a <- a[match(methods,a$method),]
      lead <- if(joint) c(a$beta_setting[1],fmt(a$target_rho[1],2),a$sample_cases[1],fmt(a$betaN[1])) else
        c(a$sample_cases[1],fmt(a$generating_beta0[1],1),fmt(a$betaN[1]))
      values <- if(field=="finite_estimates") paste0(a$finite_estimates,"/",a$finite_confidence_intervals) else
        fmt(a[[field]],if(field %in% c("MSE_betaN_times_100","wald_coverage_betaN_percent")) 2 else 4)
      lines <- c(lines,paste0(paste(c(lead,values),collapse=" & ")," \\\\"))
    }
  }
  for(tag in unique(tab$scenario)) {
    a <- tab[tab$scenario==tag,][1,]
    lines <- c(lines,paste0("\\multicolumn{",nc,"}{l}{",escape(tag),
      ": population cases ",a$population_cases,"; admissible tables ",a$admissible_tables_median,
      " [",a$admissible_tables_minimum,", ",a$admissible_tables_maximum,
      "]; $s=",a$importance_sampling_s,"$} \\\\"))
  }
  c(lines,"\\hline","\\end{tabular}}","\\end{table*}")
}

paper1.output.tables <- function(data,output.dir=NULL) {
  summary <- data$summary; tables <- list()
  for(family in unique(summary$family)) for(coefficient in if(family=="2x2x2") c("betaX","betaZ") else "betaX") {
    a <- summary[summary$family==family & summary$coefficient==coefficient,]
    methods <- paper1.output.methods(family)
    a <- a[order(a$beta_setting,a$sample_cases,match(a$method,methods)),]
    tab <- data.frame(scenario=a$scenario,sample_controls=a$sample_controls,
      sample_cases=a$sample_cases,generating_beta0=a$beta0,betaN=a$betaN,method=a$method,
      mean_estimate=a$mean_estimate,signed_bias_betaN=a$signed_bias,
      mean_estimated_SE=a$mean_SE,median_estimated_SE=a$median_SE,
      wald_coverage_betaN_percent=100*a$Wald_coverage,empirical_SD=a$empirical_SD,
      MSE_betaN=a$MSE,MSE_betaN_times_100=100*a$MSE,RMSE_betaN=a$RMSE,
      mean_time_seconds=a$mean_time,median_time_seconds=a$median_time,
      intended_replications=a$intended_replications,finite_estimates=a$finite_estimates,
      finite_SE=a$finite_SE,finite_confidence_intervals=a$finite_intervals,
      coverage_denominator=a$coverage_denominator,population_cases=a$population_cases,
      admissible_tables_median=a$admissible_tables_median,
      admissible_tables_minimum=a$admissible_tables_minimum,
      admissible_tables_maximum=a$admissible_tables_maximum,
      importance_sampling_s=a$importance_sampling_s,source_result=a$source_result,stringsAsFactors=FALSE)
    if(family=="2x2x2") {
      tab$generating_beta0 <- NULL
      tab <- cbind(tab["scenario"],data.frame(beta_setting=sub("_rho.*","",a$scenario),
        target_rho=a$target_rho,realized_binary_correlation=a$realized_binary_correlation),
        tab[c("sample_controls","sample_cases")],data.frame(generating_betaX=a$generating_betaX,
        generating_betaZ=a$generating_betaZ,coefficient=coefficient),
        tab[setdiff(names(tab),c("scenario","sample_controls","sample_cases"))])
    }
    stem <- paste0("tablePopFix_",family,if(family=="2x2x2") paste0("_",coefficient) else "","_final_betaN")
    tables[[stem]] <- tab
    if(!is.null(output.dir)) {
      suffix <- if(any(startsWith(data$missing,paste0(family,"::")))) "_partial" else ""
      write.csv(tab,paper1.output.path(output.dir,paste0(stem,suffix,".csv")),row.names=FALSE,na="")
      writeLines(paper1.output.latex(tab,methods,coefficient),
        paper1.output.path(output.dir,paste0(stem,suffix,".tex")))
    }
  }
  if(!is.null(output.dir)) write.csv(summary,paper1.output.path(output.dir,
    if(length(data$missing)) "paper1_summary_betaN_partial.csv" else "paper1_summary_betaN.csv"),row.names=FALSE,na="")
  tables
}

paper1.output.2x4 <- function(output.dir=NULL,root=code.path,allow.partial=FALSE) {
  data <- paper1.output.data(c("2x4_uniform","2x4_nonuniform"),root,allow.partial)
  list(data=data,tables=paper1.output.tables(data,output.dir))
}
paper1.output.2x10 <- function(output.dir=NULL,root=code.path) {
  data <- paper1.output.data(c("2x10_uniform","2x10_nonuniform"),root)
  list(data=data,tables=paper1.output.tables(data,output.dir))
}
paper1.output.2x2x2 <- function(output.dir=NULL,root=code.path) {
  data <- paper1.output.data("2x2x2",root)
  list(data=data,tables=paper1.output.tables(data,output.dir))
}

# Compare every benchmark column by scenario/method, keeping large counts exact.
paper1.output.compare <- function(tables,root=code.path,tolerance=1e-10) {
  checks <- list()
  for(stem in names(tables)) {
    benchmark <- read.csv(file.path(root,paste0(stem,".csv")),colClasses="character",check.names=FALSE)
    candidate <- tables[[stem]]
    key <- function(z) paste(z$scenario,z$method,sep="::")
    ii <- match(key(benchmark),key(candidate))
    if(anyDuplicated(key(candidate)) || any(!key(candidate) %in% key(benchmark))) stop("Unexpected candidate keys")
    for(field in names(benchmark)) {
      present <- !is.na(ii); expected <- benchmark[[field]][present]
      actual <- candidate[[field]][ii[present]]
      if(is.null(actual)) stop("Missing candidate field: ",field)
      exact <- grepl("admissible_tables|scenario|method|source_result|coefficient|beta_setting",field)
      if(exact) {
        ok <- as.character(actual)==expected
        error <- NA_real_
      } else {
        expected <- as.numeric(expected); actual <- as.numeric(actual)
        ok <- (is.na(actual) & is.na(expected)) | (is.finite(actual) & is.finite(expected) &
          abs(actual-expected)<=tolerance*pmax(1,abs(expected)))
        error <- if(any(is.finite(actual-expected))) max(abs(actual-expected),na.rm=TRUE) else NA_real_
      }
      checks[[length(checks)+1L]] <- data.frame(table=stem,field=field,
        compared=sum(present),missing=sum(!present),mismatches=sum(!ok | is.na(ok)),max_absolute_error=error)
    }
  }
  do.call(rbind,checks)
}

# Presentation structure from 05_make_figures_tables.R, using beta_N throughout.
# A fresh output directory is required; partial datasets cannot produce main figures.
# An accepted canonical summary can also be supplied as list(summary=read.csv(...));
# replicate boxplots are generated separately by paper1.output.boxplots().
paper1.output.figures <- function(data,output.dir,formats=c("pdf","png")) {
  if(length(data$missing)) stop("Main manuscript figures require all accepted scenarios")
  if(!setequal(unique(data$summary$family),c("2x4_uniform","2x4_nonuniform",
    "2x10_uniform","2x10_nonuniform","2x2x2"))) stop("All five families are required")
  if(!all(formats %in% c("pdf","png"))) stop("Use pdf and/or png")
  if(dir.exists(output.dir) && length(list.files(output.dir,all.files=TRUE,no..=TRUE)))
    stop("Use an empty output directory")
  dir.create(output.dir,recursive=TRUE,showWarnings=FALSE)
  summary <- data$summary
methods.2xJ <- c("cc","eMLE_b","eMLE_m","Wake_b","wMCEM","wMLE_Nx",
  "MCrake_wMLE","svy_X","svy_YX")
colors.2xJ <- c("#111111","#0072B2","#D55E00","#6A3D9A","#009E73",
  "#CC79A7","#E69F00","#777777","#56B4E9")
pch.2xJ <- c(16,17,15,1,2,0,5,6,3)
families.2xJ <- c("2x4_uniform","2x4_nonuniform","2x10_uniform",
  "2x10_nonuniform")

main.2xJ <- summary[summary$reference=="betaN" & summary$coefficient=="betaX" &
  summary$family %in% families.2xJ,]
main.2xJ$effect <- ifelse(main.2xJ$beta0<.5,"weak","strong")
main.2xJ$scenario_label <- paste0(ifelse(main.2xJ$effect=="weak","W","S"),
  " n=",main.2xJ$sample_cases)
write.csv(main.2xJ,file.path(output.dir,"figure_1_2_data.csv"),row.names=FALSE,na="")

central.limit <- function(x,symmetric=FALSE,prob=.96){
  x <- x[is.finite(x)]
  lim <- unname(quantile(if(symmetric) abs(x) else x,prob,type=8))
  if(symmetric) c(-lim,lim) else c(0,lim)
}
open.device <- function(file,width,height){
  if(grepl("[.]pdf$",file)) pdf(file,width=width,height=height) else
    png(file,width=width*200,height=height*200,res=200)
}
scenario.order <- function(z){
  candidates <- c("W n=25","W n=50","W n=100","S n=25","S n=50","S n=100")
  candidates[candidates %in% unique(z$scenario_label)]
}
plot.metric.panels <- function(data,field,ylab,reference,ylim,cap=FALSE){
  offsets <- seq(-.31,.31,length.out=length(methods.2xJ))
  for(fi in seq_along(families.2xJ)){
    family <- families.2xJ[fi]; z <- data[data$family==family,]
    scenarios <- scenario.order(z)
    plot(seq_along(scenarios),rep(0,length(scenarios)),type="n",xaxt="n",
      xlim=c(.55,length(scenarios)+.45),ylim=ylim,xlab="",
      ylab=if(fi==1) ylab else "",main=gsub("_"," ",family))
    axis(1,seq_along(scenarios),scenarios,cex.axis=.72)
    abline(h=pretty(ylim),col="grey92",lwd=.7)
    if(!is.null(reference)) abline(h=reference,col="grey35",lty=2)
    for(j in seq_along(methods.2xJ)){
      a <- z[z$method==methods.2xJ[j],]
      a <- a[match(scenarios,a$scenario_label),]
      yy <- a[[field]]; shown <- pmin(pmax(yy,ylim[1]),ylim[2])
      points(seq_along(scenarios)+offsets[j],shown,pch=pch.2xJ[j],
        col=colors.2xJ[j],cex=if(j<=3) 1.05 else .78,
        lwd=if(j<=3) 1.5 else 1)
      if(cap){
        high <- is.finite(yy) & yy>ylim[2]; low <- is.finite(yy) & yy<ylim[1]
        if(any(high)) points((seq_along(scenarios)+offsets[j])[high],
          rep(ylim[2],sum(high)),pch=24,bg=colors.2xJ[j],col=colors.2xJ[j])
        if(any(low)) points((seq_along(scenarios)+offsets[j])[low],
          rep(ylim[1],sum(low)),pch=25,bg=colors.2xJ[j],col=colors.2xJ[j])
      }
      missing <- !is.finite(yy)
      if(any(missing)) points((seq_along(scenarios)+offsets[j])[missing],
        rep(ylim[1],sum(missing)),pch=4,col=colors.2xJ[j],lwd=1.5)
    }; box()
  }
}
add.method.legend <- function(){
  par(mfrow=c(1,1),fig=c(0,1,0,.055),new=TRUE,mar=c(0,0,0,0),oma=c(0,0,0,0)); plot.new()
  legend("center",methods.2xJ,col=colors.2xJ,pch=pch.2xJ,ncol=9,bty="n",cex=.67)
}

for(ext in formats){
  file <- file.path(output.dir,paste0("figure_1_bias_rmse_betaN.",ext))
  open.device(file,13,7.2); par(mfrow=c(2,4),mar=c(3.3,3.7,2.2,.5),
    oma=c(3.2,1.5,1.3,.5),cex=.82)
  plot.metric.panels(main.2xJ,"signed_bias","Signed bias relative to betaN",0,
    central.limit(main.2xJ$signed_bias,TRUE),TRUE)
  plot.metric.panels(main.2xJ,"RMSE","RMSE relative to betaN",NULL,
    central.limit(main.2xJ$RMSE,FALSE),TRUE)
  mtext("Figure 1: slope bias and RMSE",3,outer=TRUE); add.method.legend(); dev.off()

  file <- file.path(output.dir,paste0("figure_2_se_coverage_betaN.",ext))
  open.device(file,13,10); par(mfrow=c(3,4),mar=c(3.3,3.8,2.2,.5),
    oma=c(4.0,1.5,1.4,.5),cex=.8)
  plot.metric.panels(main.2xJ,"SD_medianSE_ratio",
    "Empirical SD / median SE",1,
    central.limit(main.2xJ$SD_medianSE_ratio,FALSE,.95),TRUE)
  plot.metric.panels(main.2xJ,"Wald_coverage","Wald coverage",.95,c(0,1))
  plot.metric.panels(main.2xJ,"finite_interval_proportion",
    "Finite intervals / 1000",.95,c(0,1))
  mtext("Figure 2: SE calibration and finite intervals",3,outer=TRUE)
  add.method.legend(); dev.off()
}

methods.2x2x2 <- paper1.2x2x2.methods
rho.data <- summary[summary$family=="2x2x2" & summary$reference=="betaN" &
  summary$coefficient %in% c("betaX","betaZ") &
  summary$method %in% methods.2x2x2,]
rho.data$rho <- as.numeric(sub(".*rho(0|05|075|09).*","\\1",rho.data$scenario))
rho.data$rho[rho.data$rho==5] <- .5; rho.data$rho[rho.data$rho==75] <- .75
rho.data$rho[rho.data$rho==9] <- .9
rho.data$setting <- ifelse(startsWith(rho.data$scenario,"b1_"),"b1","b2")
write.csv(rho.data,file.path(output.dir,"figure_3_data.csv"),row.names=FALSE,na="")
rho.cols <- c(colors.2xJ,"#332288","#88CCEE"); rho.pchs <- c(pch.2xJ,7,8)
for(ext in formats){
  file <- file.path(output.dir,paste0("figure_3_2x2x2_rho_betaN.",ext))
  open.device(file,13,11); par(mfrow=c(3,4),mar=c(2.5,3.8,2.2,.6),
    oma=c(4.6,1.5,1.4,.5),cex=.78)
  panels <- expand.grid(coefficient=c("betaX","betaZ"),setting=c("b1","b2"),
    stringsAsFactors=FALSE)
  for(metric in c("RMSE","Wald_coverage","finite_estimate_proportion"))
    for(i in seq_len(nrow(panels))){
      z <- rho.data[rho.data$coefficient==panels$coefficient[i] &
        rho.data$setting==panels$setting[i],]
      ylim <- if(metric=="RMSE") central.limit(rho.data$RMSE,FALSE,.92) else c(0,1)
      ylabel <- c(RMSE="RMSE",Wald_coverage="Wald coverage",
        finite_estimate_proportion="Finite estimates / 1000")[[metric]]
      plot(c(0,.9),ylim,type="n",xlab="",ylab=if(i==1) ylabel else "",
        main=paste(panels$setting[i],panels$coefficient[i]),xaxt="n")
      axis(1,c(0,.5,.75,.9)); abline(h=pretty(ylim),col="grey92")
      if(metric=="Wald_coverage") abline(h=.95,lty=2)
      for(j in seq_along(methods.2x2x2)) for(n in sort(unique(z$sample_cases))){
        a <- z[z$method==methods.2x2x2[j] & z$sample_cases==n,]
        a <- a[order(a$rho),]; yy <- pmin(a[[metric]],ylim[2])
        lines(a$rho,yy,col=rho.cols[j],lty=if(n==min(z$sample_cases)) 2 else 1,
          lwd=if(j<=3) 1.8 else 1.1)
        points(a$rho,yy,col=rho.cols[j],pch=rho.pchs[j],cex=.65)
      }; box()
    }
  mtext("Figure 3: 2 x 2 x 2 association trajectories, betaN reference",3,outer=TRUE)
  par(mfrow=c(1,1),fig=c(0,1,0,.055),new=TRUE,mar=c(0,0,0,0),oma=c(0,0,0,0)); plot.new()
  legend("center",methods.2x2x2,col=rho.cols,pch=rho.pchs,lty=1,
    ncol=4,bty="n",cex=.62); dev.off()
}

## Main-text Table 1: Candidate B layout, complete-population reference.
table1 <- main.2xJ[main.2xJ$method %in% c("cc","eMLE_b","eMLE_m"),c(
  "family","effect","sample_cases","betaN","method","signed_bias","RMSE",
  "empirical_SD","median_SE","SD_medianSE_ratio","Wald_coverage",
  "coverage_denominator","finite_intervals","finite_estimates","finite_SE",
  "intended_replications")]
table1 <- table1[order(match(table1$family,families.2xJ),
  match(table1$effect,c("weak","strong")),table1$sample_cases,
  match(table1$method,c("cc","eMLE_b","eMLE_m"))),]
write.csv(table1,file.path(output.dir,"table_1_data.csv"),row.names=FALSE,na="")
con <- file(file.path(output.dir,"table_1.tex"),"wt")
writeLines("\\begin{longtable}{lllllrrrrl}",con)
writeLines("\\caption{Operating characteristics for the slope in the four fixed-population $2\\times J$ designs. Coverage retains its finite-interval denominator.}\\\\",con)
writeLines("\\hline",con)
writeLines("Family & Effect & $n_{1+}$ & $\\beta_N$ & Method & Bias & RMSE & SD/Med.SE & Coverage & Finite est. \\\\ ",con)
writeLines("\\hline",con)
for(i in seq_len(nrow(table1))){
  z <- table1[i,]; cov <- paste0(sprintf("%.3f",z$Wald_coverage)," [",
    z$coverage_denominator,"/",z$intended_replications,"]")
  vals <- c(gsub("_"," ",z$family),z$effect,z$sample_cases,
    sprintf("%.3f",z$betaN),z$method,sprintf("%.3f",z$signed_bias),
    sprintf("%.3f",z$RMSE),sprintf("%.2f",z$SD_medianSE_ratio),cov,
    paste0(z$finite_estimates,"/",z$intended_replications))
  writeLines(paste0(paste(vals,collapse=" & ")," \\\\"),con)
}
writeLines("\\hline",con); writeLines("\\end{longtable}",con); close(con)

  invisible(list.files(output.dir,full.names=TRUE))
}

# Saved SINASC results only: formatting from finish.R; never rerun methods.
paper1.output.sinasc <- function(output.dir=NULL,root=code.path) {
  input.dir <- file.path(root,"sinasc_2024_rs_3predictor")
  bundle <- readRDS(file.path(input.dir,"sinasc_rs_3predictor_sample_bundle.rds"))
  result.file <- file.path(input.dir,"sinasc_rs_3predictor_results.rds")
  results <- if(file.exists(result.file)) readRDS(result.file)$results else
    readRDS(file.path(input.dir,"sinasc_rs_3predictor_checkpoint.rds"))
  Nx <- bundle$population$Nx; beta.N <- bundle$population$beta_N
  beta.names <- bundle$population$beta_names
method.rows <- function(run) {
  if (is.null(run$value)) return(data.frame(
    method = run$name, coefficient = beta.names, estimate = NA_real_,
    SE = NA_real_, beta_N = as.numeric(beta.N), difference = NA_real_,
    elapsed_seconds = run$elapsed, status = run$status,
    warnings = paste(run$warnings, collapse = " | "), error = run$error,
    stringsAsFactors = FALSE))
  value <- run$value
  if (is.matrix(value) && "Coef" %in% colnames(value)) {
    estimate <- value[, "Coef"]
    se.name <- intersect(c("SE", "SEu"), colnames(value))[1]
    se <- if (length(se.name)) value[, se.name] else rep(NA_real_, length(estimate))
  } else {
    estimate <- value$estimate
    se <- value$se
  }
  data.frame(method = run$name, coefficient = beta.names,
    estimate = as.numeric(estimate), SE = as.numeric(se),
    beta_N = as.numeric(beta.N), difference = as.numeric(estimate - beta.N),
    elapsed_seconds = run$elapsed, status = run$status,
    warnings = paste(run$warnings, collapse = " | "), error = run$error,
    stringsAsFactors = FALSE)
}

method.keys <- c("cc", "emle_binomial", "emle_multinomial", "wakefield",
                 "wmcem", "wmle_Nx", "mcrake", "survey_main_X",
                 "survey_main_YX", "survey_joint_X")
result.table <- do.call(rbind, lapply(results[method.keys], method.rows))
fmt <- function(x) ifelse(is.finite(x), sprintf("%.4f", x), "NA")
status.summary <- do.call(rbind, lapply(results[method.keys], function(z) {
  data.frame(method = z$name, status = z$status,
             elapsed = z$elapsed,
             warnings = paste(z$warnings, collapse = " | "),
             error = z$error, stringsAsFactors = FALSE)
}))
status.lines <- apply(status.summary, 1, function(z) paste0(
  "| ", z[["method"]], " | ", z[["status"]], " | ", z[["elapsed"]],
  " | ", ifelse(nzchar(z[["warnings"]]), z[["warnings"]], "None"), " | ",
  ifelse(nzchar(z[["error"]]), z[["error"]], "None"), " |"))
estimate.lines <- apply(result.table[result.table$status == "ok", ], 1,
  function(z) paste0("| ", z[["method"]], " | `", z[["coefficient"]],
    "` | ", fmt(as.numeric(z[["estimate"]])), " | ",
    fmt(as.numeric(z[["SE"]])), " | ", fmt(as.numeric(z[["beta_N"]])),
    " | ", fmt(as.numeric(z[["difference"]])), " |"))

report <- c(
  "# SINASC 2024 RS: three-predictor Paper 1 illustration",
  "",
  paste0("The application uses singleton term births and TLBW, with maternal ",
         "age, three-category maternal education and prenatal consultations. ",
         "The first acceptable 100-case plus 100-control sample used seed `",
         bundle$metadata$selected_seed, "`, attempt `",
         bundle$metadata$selected_attempt, "`. No repeated simulation was run."),
  "",
  "## Population and sample",
  "",
  paste0("The complete-case population has `N = ", sum(Nx), "`, `N1 = ",
         bundle$population$N1, "`, and `J = ", length(Nx),
         "` joint covariate profiles. The population and sample use the same ",
         "complete-case population as the earlier four-predictor analysis."),
  "",
  paste0("Categories are maternal age `<20`, `20-34` and `35+`; education ",
         "SINASC codes `0-2`, `3` and `4-5`; and prenatal consultations ",
         "`0-3`, `4-6` and `7+`. Reference categories are `20-34`, education ",
         "code `3`, and `7+` consultations."),
  "",
  "## Method status",
  "",
  "eMLE computation times include generation of the 10,000 proposal tables.",
  "",
  "| Method | Status | Time (s) | Warnings | Failure/diagnosis |",
  "|---|---|---:|---|---|",
  status.lines,
  "",
  "## Descriptive coefficient comparison",
  "",
  "| Method | Coefficient | Estimate | SE | beta_N | Estimate - beta_N |",
  "|---|---|---:|---:|---:|---:|",
  estimate.lines,
  "",
  "## Summary",
  "",
  paste0("The table above gives the requested descriptive comparison with ",
         "the complete-population coefficient vector. Methods marked `ok` ",
         "completed on this single sample. wMCEM and MCrake were not altered ",
         "to force execution, and no repeated simulations were run.")
)
  if(!is.null(output.dir)) {
    write.csv(result.table,paper1.output.path(output.dir,"sinasc_rs_3predictor_results.csv"),
      row.names=FALSE,na="")
    writeLines(report,paper1.output.path(output.dir,"sinasc_rs_3predictor_report.md"))
    tex <- c("\\begin{longtable}{llrrrrl}",
      "Method & Coefficient & Estimate & SE & $\\beta_N$ & Difference & Status \\\\")
    for(i in seq_len(nrow(result.table))) {
      z <- result.table[i,]
      values <- c(z$method,z$coefficient,fmt(z$estimate),fmt(z$SE),fmt(z$beta_N),
        fmt(z$difference),z$status)
      values <- gsub("_","\\_",values,fixed=TRUE)
      tex <- c(tex,paste0(paste(values,collapse=" & ")," \\\\"))
    }
    writeLines(c(tex,"\\end{longtable}"),paper1.output.path(output.dir,"sinasc_rs_3predictor_results.tex"))
  }
  invisible(list(result_table=result.table,status=status.summary,report=report))
}

# Historical full/readable boxplot layouts; beta_N replaces the generating target.
# Also handles both coefficients and all eleven methods in the 2 x 2 x 2 family.
paper1.output.boxplots <- function(data,output.dir,formats=c("pdf","png")) {
  if(!all(formats %in% c("pdf","png"))) stop("Use pdf and/or png")
  if(length(data$missing)) warning("Boxplots omit missing scenarios: ",paste(data$missing,collapse=", "))
  boxes <- data$boxplot.data
  keys <- unique(boxes[,c("family","scenario","coefficient")])
  paths <- character(0)
  for(i in seq_len(nrow(keys))) {
    key <- keys[i,]
    a <- boxes[boxes$family==key$family & boxes$scenario==key$scenario &
      boxes$coefficient==key$coefficient,]
    methods <- paper1.output.methods(key$family)
    values <- lapply(methods,function(m) a$estimate[a$method==m & is.finite(a$estimate)])
    names(values) <- methods; truth <- unique(a$betaN)
    for(style in c("historical_extension_full","readable")) for(ext in formats) {
      range.values <- if(style=="readable")
        unlist(lapply(values,function(x) boxplot.stats(x)$stats)) else unlist(values)
      limits <- range(c(range.values,truth),finite=TRUE)
      pad <- if(style=="readable") diff(limits)*.08 else .05
      if(!is.finite(pad) || pad==0) pad <- .1
      limits <- limits+c(-pad,pad)
      name <- paste(key$family,key$scenario,key$coefficient,style,"betaN",sep="_")
      path <- paper1.output.path(output.dir,paste0(name,".",ext))
      if(ext=="pdf") pdf(path,width=11,height=6) else png(path,width=2200,height=1200,res=200)
      tryCatch({
        par(mar=c(8,4,2,1),cex=.8)
        boxplot(values,ylim=limits,las=2,ylab=key$coefficient,
          main=paste(key$family,key$scenario,if(style=="readable") "(central range)" else ""))
        abline(h=truth,col="#0072B2",lwd=2,lty=2)
        legend("topright",expression(beta[N]),col="#0072B2",lty=2,bty="n")
      },finally=dev.off())
      paths <- c(paths,path)
    }
  }
  invisible(paths)
}
