paper1.original.application.sampler <- function(source.file=NULL) {
  if(is.null(source.file)) {
    if(!exists("code.path",envir=.GlobalEnv,inherits=FALSE)) stop("Call paper1.setup(root) first")
    source.file <- file.path(get("code.path",envir=.GlobalEnv),"R","functions_01.R")
  }
  if(!file.exists(source.file)) stop("Missing unchanged original sampler source: ",source.file)
  definitions <- Filter(function(e) is.call(e) && identical(e[[1]],as.name("<-")) &&
    identical(e[[2]],as.name("N1j.IS")),as.list(parse(source.file)))
  if(length(definitions)!=1L) stop("Expected exactly one original N1j.IS definition")
  # Extract this definition only: never source the original research script.
  fn <- eval(definitions[[1]][[3]],envir=new.env(parent=.GlobalEnv))
  if(!is.function(fn) || "max.zero.rounds" %in% names(formals(fn)))
    stop("The supplied source is not the recorded original application sampler")
  list(fun=fn,md5=unname(tools::md5sum(source.file)),source=normalizePath(source.file,winslash="/"))
}

paper1.applications <- function(raw_zip,output.dir,resume=FALSE) {
  if(dir.exists(output.dir) && !resume) stop("Choose a new output directory")
  invisible(paper1.original.application.sampler()) # preflight before national import
  applications <- if(resume) readRDS(file.path(output.dir,"application_checkpoint.rds"))$samples else
    paper1.application.samples(raw_zip)
  paper1.fit.applications(applications,output.dir,resume=resume)
}

paper1.fit.applications <- function(applications,output.dir,resume=FALSE) {
  if(dir.exists(output.dir) && !resume) stop("Choose a new output directory")
  original.sampler <- paper1.original.application.sampler()
  stopifnot("LBW" %in% names(applications),all(names(applications) %in% c("LBW","TLBW")))
  for(a in applications) stopifnot(all(colSums(a$observed$nyx)==c(250,250)),
                                  sum(a$observed$Nx)==sum(a$observed$Ny))
  # Same RNG convention as the original frozen-application workflow; do not
  # inherit a L'Ecuyer stream left by the simulation runners in this session.
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  if(!dir.exists(output.dir)) dir.create(output.dir,recursive=TRUE)
  if(!resume) saveRDS(applications,file.path(output.dir,"sinasc_M1_fixed_application.rds"))
  results <- list()
  seeds <- matrix(c(2026091801L,2026091802L,2026091803L,2026091804L),2,2,byrow=TRUE,
                  dimnames=list(c("LBW","TLBW"),c("binomial","multinomial")))
  settings <- list(s=10000,seeds=seeds,samplers=list(
    LBW=list(eMLE_b=list(implementation="unchanged original R/N1j.IS",md5=original.sampler$md5),
             eMLE_m="existing embedded N1j.IS; max.zero.rounds=3"),
    TLBW="existing embedded N1j.IS; max.zero.rounds=3"))
  methods <- c("cc","eMLE_b","eMLE_m","Wake_b","wMCEM","wMLE_Nx","MCrake_wMLE","svy","svyx","svyyx")
  if(resume) {
    previous <- readRDS(file.path(output.dir,"application_checkpoint.rds"))
    if(!identical(previous$samples,applications) || !identical(previous$settings,settings))
      stop("Application checkpoint samples/settings/sampler provenance differ. Preserve historical outputs and use a new directory; do not relabel an old checkpoint.")
    results <- previous$results
    final <- file.path(output.dir,"application_results.rds")
    if(file.exists(final) && all(vapply(names(applications),function(n)
      all(methods %in% names(results[[n]])),logical(1)))) return(invisible(readRDS(final)$results))
  }
  variables <- c("nyx","x","J","y","Nx","Ny","parp")
  present <- vapply(variables,exists,logical(1),envir=.GlobalEnv,inherits=FALSE)
  previous <- mget(variables[present],.GlobalEnv,inherits=FALSE)
  on.exit({rm(list=intersect(variables[!present],ls(.GlobalEnv)),envir=.GlobalEnv);list2env(previous,.GlobalEnv)},add=TRUE)
  for(outcome in names(applications)) {
    o <- applications[[outcome]]$observed
    keep <- o$Nx>0
    Nx <- o$Nx[keep]; x <- o$x[keep,,drop=FALSE]; Ny <- o$Ny; nyx <- o$nyx[keep,,drop=FALSE]
    parp <- applications[[outcome]]$beta_N
    param <- applications[[outcome]]$estimates$beta_CC
    param[1] <- param[1]-log(Ny[1]/Ny[2])
    list2env(list(x=x,nyx=nyx,Nx=Nx,Ny=Ny,parp=parp,J=length(Nx),y=0:1),.GlobalEnv)
    ISb <- wtb <- wake <- NULL
    current <- results[[outcome]]
    if(is.null(current)) current <- list()
    cached <- file.path(output.dir,paste(outcome,"binomial","proposal.rds",sep="_"))
    if(resume && file.exists(cached)) {q <- readRDS(cached);ISb <- q$proposal;wtb <- q$weights}
    if(!is.null(current$Wake_b)) wake <- current$Wake_b$value
    for(method in methods) {
      if(method %in% names(current)) next
      current[[method]] <- run.method({
        if(method=="cc") {
          a <- applications[[outcome]]$estimates
          cbind(Coef=a$beta_CC,SE=a$SE_CC,Cover=NA_real_)
        } else if(method %in% c("eMLE_b","eMLE_m")) {
          distr <- if(method=="eMLE_b") "binomial" else "multinomial"
          # Restore the approved LBW binomial source only; all other samplers remain unchanged.
          sampler <- if(outcome=="LBW" && distr=="binomial") original.sampler$fun else N1j.IS
          cached <- file.path(output.dir,paste(outcome,distr,"proposal.rds",sep="_"))
          if(resume && file.exists(cached)) {stored <- readRDS(cached);q <- stored$proposal;wt <- stored$weights}
          else {
            set.seed(seeds[outcome,distr])
            q <- sampler(s=10000,N1_=Ny[2],N_jk=Nx,nij=nyx,p1.j=p1gx.logis(param,x),distr=distr)
            wt <- (1/q$di)/sum(1/q$di)
          }
          if(method=="eMLE_b") {ISb <- q;wtb <- wt}
          if(!file.exists(cached)) saveRDS(list(proposal=q,weights=wt,seed=seeds[outcome,distr],
            param=param,p1.j=p1gx.logis(param,x),sampler=settings$samplers[[outcome]]),cached)
          fit <- eMLE(param,x,Ny,Nx,nyx,q$N1j,10000,wt=wt)
          diagnostics <- tryCatch(l_hat(fit[,"Coef"],x,Ny,Nx,nyx,q$N1j,wt=wt,
                                        deriv=TRUE,corrected_var=TRUE),error=conditionMessage)
          saveRDS(diagnostics,file.path(output.dir,paste(outcome,distr,"inference.rds",sep="_")))
          fit
        } else if(method=="Wake_b") {
          wake <- ATRUE2JK(param=param,x=x,Ni=Ny,nijk=nyx,Nj=Nx,apprx="binom")
          wake
        } else if(method=="wMCEM") {
          if(is.null(ISb)||is.null(wake)) stop("Required binomial sample or Wakefield initialisation failed")
          fit.wMCEM(param,parp,x,Ny,nyx,ISb,wtb,10000,wake)
        } else if(method=="wMLE_Nx") fit.wMLE.Nx(param,parp,x,0:1,Ny,Nx,nyx)
        else if(method=="MCrake_wMLE") {
          if(any(rowSums(nyx)==0 & Nx>0)) stop("Infeasible IS calibration: positive profile totals in empty sample profiles ",paste(which(keep)[rowSums(nyx)==0],collapse=", "))
          stop("Current multi-category application calibration fit has no validated general wrapper")
        } else {
          a <- svy2JK(x,Ny,nyx,Nx)
          columns <- switch(method,svy=1:3,svyx=4:6,svyyx=7:9)
          result <- a[,columns,drop=FALSE];colnames(result)<-c("Coef","SE","Cover");result
        }
      })
      results[[outcome]] <- current
      saveRDS(list(samples=applications,results=results,settings=settings),
              file.path(output.dir,"application_checkpoint.rds"))
    }
    results[[outcome]] <- current
  }
  saveRDS(list(samples=applications,results=results,settings=settings,sessionInfo=sessionInfo()),
          file.path(output.dir,"application_results.rds"))
  invisible(results)
}

paper1.verify.application <- function(input.dir=NULL,output.dir,results.file=NULL,refit.sample=TRUE) {
  if(dir.exists(output.dir)) stop("Choose a new output directory")
  fitted <- if(is.null(results.file)) NULL else readRDS(results.file)
  if(is.null(input.dir)) {
    if(is.null(fitted)) stop("Supply fresh results.file or an explicit historical input.dir")
    application <- fitted$samples
    saved <- list()
  } else {
    application <- readRDS(file.path(input.dir,"sinasc_M1_fixed_application.rds"))
    saved <- readRDS(file.path(input.dir,"sinasc_M1_corrected_results.rds"))
  }
  all.rows <- list();support <- list();checks <- list()
  for(outcome in names(application)) {
    a <- application[[outcome]]; o <- a$observed
    stopifnot(all(colSums(o$nyx)==250),length(o$Nx)==27,ncol(o$x)==6,sum(o$Nx)==sum(o$Ny))
    sample <- o$sample_data
    if(!is.null(sample)) {
      expected <- cbind(noncases=as.numeric(table(sample[sample$Y==0,c("educ_3","age_cat","parity_cat")])),
                        cases=as.numeric(table(sample[sample$Y==1,c("educ_3","age_cat","parity_cat")])))
      stopifnot(identical(unname(expected),unname(o$nyx)))
    } else if(refit.sample) stop("Individual sample rows are unavailable; refit.sample must be FALSE for grouped saved summaries")
    if(refit.sample) {
      fit <- glm(Y~educ_3+age_cat+parity_cat,data=sample,family=binomial(),control=glm.control(maxit=50))
      checks[[outcome]] <- c(sample_coefficient_difference=max(abs(coef(fit)-a$estimates$beta_CC)),
         sample_SE_difference=max(abs(sqrt(diag(vcov(fit)))-a$estimates$SE_CC)))
    } else checks[[outcome]] <- list(sample_counts_checked=TRUE,GLM_refit_performed=FALSE,
      individual_rows_checked=!is.null(sample),
      note="No GLM refit; grouped-only saved summaries cannot verify individual rows")
    cc <- a$estimates
    z <- data.frame(outcome=outcome,method="cc",term=cc$term,beta_N=cc$beta_N,
                    estimate=cc$beta_CC,SE=cc$SE_CC)
    if(!is.null(saved[[outcome]])) z <- rbind(z,saved[[outcome]][,c("outcome","method","term","beta_N","estimate","SE")])
    absent <- setdiff(c("eMLE_b","eMLE_m","Wake_b","wMCEM","MCrake_wMLE"),unique(z$method))
    for(method in absent) z <- rbind(z,data.frame(outcome=outcome,method=method,term=cc$term,
      beta_N=cc$beta_N,estimate=NA_real_,SE=NA_real_))
    z$elapsed_seconds <- NA_real_
    z$fit_status <- "saved result"
    z$warnings <- z$error_message <- ""
    if(!is.null(fitted)) {
      stopifnot(identical(fitted$samples[[outcome]],a))
      for(method in names(fitted$results[[outcome]])) {
        run <- fitted$results[[outcome]][[method]]
        mapped <- switch(method,svyx="svy_X",svyyx="svy_YX",method)
        index <- which(z$method==mapped)
        if(!length(index)) {
          add <- z[z$method=="cc",]; add$method <- mapped
          add$estimate <- add$SE <- NA_real_
          z <- rbind(z,add);index <- which(z$method==mapped)
        }
        value <- run$value
        if(!is.null(value)) {
          se.name <- intersect(c("SE","SEu"),colnames(value))[1]
          stopifnot(nrow(value)==length(cc$term),!is.na(se.name))
          # The saved weighted/survey estimates are retained when the repeated
          # method fails. Successful recomputations are checked against them.
          old <- z$estimate[index]
          if(all(is.finite(old)) && mapped!="cc" &&
             max(abs(old-value[,"Coef"]))>1e-5)
            warning(outcome," ",mapped,": recomputed coefficients differ from saved input")
          z$estimate[index] <- value[,"Coef"]
          z$SE[index] <- value[,se.name]
        }
        z$elapsed_seconds[index] <- run$elapsed
        z$fit_status[index] <- run$status
        if(!is.null(run$current_status)) z$fit_status[index] <- run$current_status
        z$warnings[index] <- run$warnings
        z$error_message[index] <- run$error_message
      }
    }
    z$CI_low <- z$estimate-1.96*z$SE;z$CI_high <- z$estimate+1.96*z$SE
    z$CI_width <- z$CI_high-z$CI_low;z$absolute_deviation <- abs(z$estimate-z$beta_N)
    z$contains_beta_N <- z$CI_low<=z$beta_N & z$CI_high>=z$beta_N
    z$OR <- exp(z$estimate);z$OR_low <- exp(z$CI_low);z$OR_high <- exp(z$CI_high)
    z$comparison_valid <- z$term!="(Intercept)" | z$method!="cc"
    z$contains_beta_N[!z$comparison_valid] <- NA
    z$status <- ifelse(is.finite(z$estimate)&is.finite(z$SE),
      "Numerical result returned; diagnostics in saved object","Estimate or inference unavailable")
    is.mc <- z$method %in% c("eMLE_b","eMLE_m","wMCEM") & is.finite(z$estimate)
    z$status[is.mc] <- "IS numerical result; Monte Carlo stability/inference not established"
    z$status[z$method=="MCrake_wMLE"] <- "Infeasible: empty profiles with positive population totals"
    all.rows[[outcome]] <- z
    bad <- which(o$Nx>0 & rowSums(o$nyx)==0)
    support[[outcome]] <- cbind(outcome=outcome,profile=bad,o$profile_grid[bad,,drop=FALSE],Nx=o$Nx[bad],
                                controls=o$nyx[bad,1],cases=o$nyx[bad,2])
  }
  dir.create(output.dir,recursive=TRUE)
  rows <- do.call(rbind,all.rows)
  write.csv(rows,file.path(output.dir,"LBW_TLBW_diagnostics.csv"),row.names=FALSE,na="")
  write.csv(rows[rows$outcome=="LBW",],file.path(output.dir,"LBW_diagnostics.csv"),row.names=FALSE,na="")
  write.csv(do.call(rbind,support),file.path(output.dir,"calibration_infeasible_profiles.csv"),row.names=FALSE)
  saveRDS(checks,file.path(output.dir,"sample_verification.rds"))
  for(outcome in names(application)) {
    d <- rows[rows$outcome==outcome & rows$term!="(Intercept)",]
    destination <- output.dir
    if(outcome=="TLBW") {
      destination <- file.path(output.dir,"internal_reference")
      dir.create(destination,showWarnings=FALSE)
    }
    label <- if(outcome=="LBW") "tab:lbw-application" else "tab:tlbw-internal-reference"
    tex <- c("\\begin{table*}[htbp]","\\centering",
      paste0("\\caption{",outcome," application with the frozen 250-case/250-control sample. Numerical estimates and 95\\% Wald intervals; unavailable computations are shown as dashes.}"),
      paste0("\\label{",label,"}"),"\\resizebox{\\textwidth}{!}{%","\\begin{tabular}{lcccccc}","\\hline",
      "Method & \\shortstack{Education\\\\primary or less} & \\shortstack{Education\\\\higher} & \\shortstack{Maternal age\\\\$<20$} & \\shortstack{Maternal age\\\\$35+$} & \\shortstack{Previous live births\\\\1--2} & \\shortstack{Previous live births\\\\$3+$} \\\\","\\hline")
    fmt <- function(x) if(is.finite(x)) sprintf("%.4f",x) else "--"
    terms <- application[[outcome]]$estimates$term[-1]
    reference <- application[[outcome]]$beta_N[-1]
    tex <- c(tex,paste0(paste(c("$\\widehat\\beta_N$",vapply(reference,fmt,character(1))),collapse=" & ")," \\\\"),"\\hline")
    order <- c("cc","eMLE_b","eMLE_m","Wake_b","wMCEM","wMLE_Nx","MCrake_wMLE","svy","svy_X","svy_YX")
    for(method in order[order %in% d$method]) {
      a <- d[d$method==method,];a <- a[match(terms,a$term),]
      cells <- vapply(seq_len(nrow(a)),function(i) {
        if(!is.finite(a$estimate[i])) return("--")
        ci <- if(is.finite(a$CI_low[i])&&is.finite(a$CI_high[i]))
          paste0("$[",fmt(a$CI_low[i]),",",fmt(a$CI_high[i]),"]$") else "--"
        paste0("\\shortstack{$",fmt(a$estimate[i]),"$\\\\$(",fmt(a$SE[i]),")$\\\\",ci,"}")
      },character(1))
      tex <- c(tex,paste0(paste(c(gsub("_","\\_",method,fixed=TRUE),cells),collapse=" & ")," \\\\"))
    }
    tex <- c(tex,"\\hline","\\end{tabular}}",
      "\\par\\smallskip\\begin{minipage}{\\textwidth}\\footnotesize Each cell gives estimate, (SE), and [95\\% Wald CI] on the coefficient scale. References: secondary education, age 20--34, no previous live births. The estimated-likelihood and wMCEM outputs are retained as numerical results; Monte Carlo stability and reliable inference have not been established. Narrow intervals alone do not establish precision. Dashes indicate unavailable or not recomputed results, not zero effects.\\end{minipage}",
      "\\end{table*}")
    writeLines(tex,file.path(destination,paste0("SINASC_",outcome,"_application.tex")))
  }
  invisible(list(diagnostics=rows,checks=checks,support=support))
}

