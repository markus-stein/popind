# Input adapter for the existing case-control table methods.
prepare.casecontrol <- function(data,outcome,covariates,Ny,case="1",
  categorical=character(),references=list(),information=c("outcome","joint","separate","partial"),
  profiles=NULL,Nx=NULL,margins=NULL,margin.variable=NULL,complete.categories=FALSE,max.profiles=100) {
  information <- match.arg(information)
  if(!is.data.frame(data) || !nrow(data) || anyDuplicated(names(data))) stop("Supply a nonempty data frame with unique column names")
  if(length(outcome)!=1L || !outcome %in% names(data) || !length(covariates) ||
     anyDuplicated(covariates) || any(!covariates %in% names(data)) || outcome %in% covariates)
    stop("Select one outcome and distinct covariates")
  if(any(!categorical %in% covariates)) stop("Categorical variables must be selected covariates")
  y <- as.character(data[[outcome]])
  if(anyNA(y) || any(!nzchar(trimws(y))) || length(unique(y))!=2L || !case %in% y)
    stop("The outcome must contain exactly two complete categories; explicitly identify the case category")
  y <- as.integer(y==case)
  if(!is.numeric(Ny) || length(Ny)!=2L || any(!is.finite(Ny)) || any(Ny!=floor(Ny)) ||
     any(Ny<c(sum(y==0),sum(y==1))) || sum(Ny)>2^53)
    stop("Ny must give compatible integer non-case/case totals")
  if(!is.null(profiles) && (!is.data.frame(profiles) || !nrow(profiles) || anyDuplicated(names(profiles)) ||
     any(!covariates %in% names(profiles)))) stop("Profile CSV must contain every selected covariate exactly once")
  if(!is.null(margins)) {
    if(!is.data.frame(margins) || anyDuplicated(names(margins)) || !all(c("variable","category","total") %in% names(margins)))
      stop("Marginal CSV requires variable, category, total")
    margins$variable <- as.character(margins$variable); margins$category <- as.character(margins$category)
    margins$total <- suppressWarnings(as.numeric(margins$total))
    if(anyNA(margins) || any(!margins$variable %in% covariates) ||
       any(!is.finite(margins$total) | margins$total<0 | margins$total!=floor(margins$total)))
      stop("Margins require selected variable names and nonnegative integer totals")
  }
  convert <- function(v,nm) {
    if(nm %in% categorical) v <- as.character(v) else v <- suppressWarnings(as.numeric(as.character(v)))
    if(anyNA(v) || (is.numeric(v) && any(!is.finite(v))) || any(!nzchar(trimws(as.character(v)))))
      stop("Missing or invalid values in ",nm,"; no records are silently dropped or imputed")
    v
  }
  levels <- vector("list",length(covariates)); names(levels) <- covariates
  for(nm in covariates) {
    data[[nm]] <- convert(data[[nm]],nm)
    values <- data[[nm]]
    if(!is.null(profiles)) {profiles[[nm]] <- convert(profiles[[nm]],nm);values <- c(values,profiles[[nm]])}
    if(!is.null(margins)) {
      i <- margins$variable==nm
      values <- c(values,convert(margins$category[i],nm))
      margins$category[i] <- as.character(convert(margins$category[i],nm))
    }
    levels[[nm]] <- sort(unique(values))
    if(length(levels[[nm]])<2L) stop("Covariate ",nm," has fewer than two categories/values")
  }
  if(information %in% c("separate","partial")) {
    if(length(covariates)!=2L) stop("General incomplete-margin fitting currently supports two discrete covariates only")
    if(is.null(margins)) stop("Supply the known covariate margins")
    if(information=="separate") {
      if(!setequal(unique(margins$variable),covariates))stop("Separate margins must cover both covariates")
      group <- covariates[1]
    } else {
      if(is.null(margin.variable) || !margin.variable %in% covariates ||
         !identical(unique(margins$variable),margin.variable))stop("Partial margins must cover exactly the selected known-margin variable")
      if(!isTRUE(complete.categories))
        stop("Declare the complete population category lists or supply a category dictionary")
      group <- margin.variable
    }
    order <- c(group,setdiff(covariates,group))
  } else order <- covariates
  if(information=="joint" && "Nx" %in% covariates)stop("Nx is reserved for profile totals; use a different covariate column name")
  supplied.joint <- information=="joint" && !is.null(profiles) && "Nx" %in% names(profiles)
  if(supplied.joint) {
    grid <- profiles[,covariates,drop=FALSE]
    Nx <- suppressWarnings(as.numeric(profiles$Nx))
  } else {
    if(prod(lengths(levels))>max.profiles)stop("Too many covariate profiles for this interactive interface; no categories are combined automatically")
    grid <- expand.grid(levels[rev(order)],KEEP.OUT.ATTRS=FALSE,stringsAsFactors=FALSE)
    grid <- grid[,covariates,drop=FALSE]
    if(information=="joint" && !isTRUE(complete.categories))stop("Confirm that the declared categories exhaust the population before entering Nx in preview order")
  }
  J <- nrow(grid)
  if(J<2L || J>max.profiles) stop("The interface requires 2 to ",max.profiles," profiles")
  mapping <- grid
  observed <- data[,covariates,drop=FALSE]
  for(nm in covariates) {mapping[[nm]]<-as.character(mapping[[nm]]);observed[[nm]]<-as.character(observed[[nm]])}
  mapping$allowed <- lapply(as.character(seq_len(J)),function(v)v)
  alignment <- check.alignment(observed,covariates,as.character(seq_len(J)),mapping)
  if(any(alignment$records$status!="unique"))stop("Every sampled profile must match exactly one supplied population profile")
  index <- alignment$records$mapping.row
  nyx <- cbind(controls=tabulate(index[y==0],J),cases=tabulate(index[y==1],J))
  N_j <- N_k <- K <- NULL
  if(information=="joint") {
    if(!is.numeric(Nx) || length(Nx)!=J || any(!is.finite(Nx)) || any(Nx<rowSums(nyx)) ||
       any(Nx!=floor(Nx)) || sum(Nx)!=sum(Ny))stop("Nx must give one integer total per previewed profile, contain the sample, and sum to N0+N1")
  } else Nx <- NULL
  if(information %in% c("separate","partial")) {
    get.margin <- function(nm) {
      d <- margins[margins$variable==nm,]
      if(anyDuplicated(d$category) || !setequal(d$category,as.character(levels[[nm]])))
        stop("Margin categories do not match the complete category list for ",nm)
      v <- d$total[match(as.character(levels[[nm]]),d$category)]
      lower <- tabulate(match(as.character(data[[nm]]),as.character(levels[[nm]])),length(v))
      if(sum(v)!=sum(Ny) || any(v<lower))stop("Incompatible population total or sample lower bound for ",nm)
      v
    }
    N_j <- get.margin(order[1]);K <- rep(length(levels[[order[2]]]),length(N_j))
    if(information=="separate") N_k <- get.margin(order[2])
  }
  contrasts <- list()
  for(nm in categorical) {
    lev <- as.character(levels[[nm]])
    ref <- references[[nm]]
    if(is.null(ref))ref <- lev[1]
    if(!ref %in% lev)stop("Unknown reference category for ",nm)
    lev <- c(ref,setdiff(lev,ref))
    grid[[nm]] <- factor(grid[[nm]],levels=lev)
    contrasts[[nm]] <- stats::contr.treatment(lev,base=1)
  }
  rhs <- Reduce(function(a,b)call("+",a,b),lapply(covariates,as.name))
  formula <- stats::as.formula(call("~",rhs))
  X <- stats::model.matrix(formula,grid,contrasts.arg=if(length(contrasts))contrasts else NULL)
  if(qr(X)$rank<ncol(X))stop("The declared profile design is rank deficient")
  list(outcome=outcome,case=case,noncase=unique(as.character(data[[outcome]]))[unique(as.character(data[[outcome]]))!=case],
    covariates=covariates,categorical=categorical,references=lapply(grid[categorical],function(v)levels(v)[1]),
    profiles=grid,x=X[,-1,drop=FALSE],terms=colnames(X),nyx=nyx,Ny=as.numeric(Ny),Nx=Nx,
    N_j=N_j,N_k=N_k,K=K,information=information,group.order=order,
    sample.rank=qr(X[index,,drop=FALSE])$rank,alignment=alignment$audit)
}

# Applicability is determined by the existing routines, not by imputing margins.
casecontrol.methods <- function(inputs,research.source=NULL) {
  if(is.null(research.source))research.source <- file.path(dirname(system.file(package="popind")),"methods.R")
  joint <- inputs$information=="joint"
  x <- inputs$x; p <- ncol(x)+1L
  one <- ncol(x)==1L
  key <- apply(x,1,paste0,collapse="")
  safe.keys <- !anyDuplicated(key)
  research <- file.exists(research.source)
  names <- c("IPW","wMLENX","True MLE","eMLEb","eMLEm","Wakeb","wMCEM","MCrake_wMLE","svyx","svyyx")
  available <- c(inputs$sample.rank==p && safe.keys,joint && safe.keys,inputs$information!="outcome",
    joint,joint,joint && research && !p %in% c(4L,5L),inputs$information!="outcome" && research && (!joint || !p %in% c(4L,5L)),
    joint && research && one && identical(as.numeric(x[,1]),as.numeric(seq_len(nrow(x)))),
    joint && research && one,joint && research && one)
  reason <- c("Outcome-stratified weighted likelihood; sample design must be full rank and legacy profile keys unambiguous",
    "Requires a supplied joint profile margin and unambiguous legacy profile keys",
    "Complete bounded enumeration with observed-information inference; no Monte Carlo correction",
    "Existing binomial importance sampler requires a fixed complete joint margin",
    "Existing multinomial importance sampler requires a fixed complete joint margin",
    "Fixed joint margin only; original Wakeb reserves 4/5-parameter branches for a different formulation",
    "Corrected MCEM/Louis information: joint margin uses the binomial bank and Wakeb start; incomplete margin uses all enumerated tables and the entered start",
    "Original corrected cell calibration currently requires one numeric score x=1,...,J and a fixed joint margin",
    "Existing survey covariate calibration wrapper supports a single model score and a fixed joint margin",
    "Existing survey outcome/covariate calibration wrapper supports a single model score and a fixed joint margin")
  reason[!research & names %in% c("Wakeb","wMCEM","MCrake_wMLE","svyx","svyyx")] <- "Companion R/methods.R definitions are unavailable"
  data.frame(method=names,available=available,implementation=reason,stringsAsFactors=FALSE)
}

.casecontrol.environment <- function(nyx,research.source) {
  env <- new.env(parent=asNamespace("popind")); env$nyx <- nyx
  if(file.exists(research.source)) {
    wanted <- c("MCEM2way_cc","ell.table","ell.EM","minus.ell.EM","paper1.mcem.information",
      "fit.wMCEM","ATRUE2JK","AloglikNEW","AloglikNEW.setK","maxAlikNEW",
      "fit.MCrake","paper1.cell.calibration.weights","fit.svy.calibrated")
    for(e in parse(research.source))
      if(is.call(e) && identical(e[[1]],as.name("<-")) && is.symbol(e[[2]]) &&
         as.character(e[[2]]) %in% wanted && is.call(e[[3]]) && identical(e[[3]][[1]],as.name("function")))eval(e,envir=env)
  }
  original.lt <- lt
  # The unchanged Paper 2 zero-profile mask: 0 log(0)=0, with no discarded table.
  env$lt <- function(param,x,Ny,Nx,nyx,N1x,log.scale=TRUE,deriv=FALSE) {
    if(is.null(dim(N1x)))N1x <- matrix(N1x,1L)
    if(is.null(dim(Nx)))Nx <- matrix(Nx,nrow(N1x),ncol(N1x),byrow=TRUE)
    if(is.null(dim(x)))x <- matrix(x,ncol=1)
    mask <- apply(Nx>0,1,paste0,collapse="");s <- nrow(Nx);p <- length(param)
    ans <- list(fn=numeric(s))
    if(deriv){ans$dfn<-matrix(0,s,p);ans$d2fn<-matrix(0,s,p*p)}
    for(m in unique(mask)) {
      ix<-which(mask==m);keep<-Nx[ix[1],]>0
      z<-original.lt(param,x[keep,,drop=FALSE],Ny,Nx[ix,keep,drop=FALSE],nyx[keep,,drop=FALSE],N1x[ix,keep,drop=FALSE],log.scale,deriv)
      ans$fn[ix]<-z$fn
      if(deriv){ans$dfn[ix,]<-z$dfn;ans$d2fn[ix,]<-z$d2fn}
    }
    ans
  }
  for(nm in c("l_hat","minusl_hat")) {fun<-get(nm,envir=asNamespace("popind"));environment(fun)<-env;assign(nm,fun,env)}
  if(exists("ell.table",env,inherits=FALSE)) {
    original.ell <- env$ell.table
    # Same masking and full-bank normaliser as R/run_existing_methods.R.
    env$ell.table <- function(param,x,Nx,N1x,deriv=FALSE) {
      if(is.null(dim(N1x)))N1x<-matrix(N1x,1L)
      if(is.null(dim(Nx)))Nx<-matrix(Nx,nrow(N1x),ncol(N1x),byrow=TRUE)
      if(is.null(dim(x)))x<-matrix(x,ncol=1)
      s<-nrow(Nx);p<-length(param);mask<-apply(Nx>0,1,paste0,collapse="")
      ans<-list(fn=numeric(s));if(deriv){ans$dfn<-matrix(0,s,p);ans$d2fn<-matrix(0,s,p*p)}
      for(m in unique(mask)) {
        ix<-which(mask==m);keep<-Nx[ix[1],]>0
        local.env<-new.env(parent=env);local.env$nyx<-env$nyx[keep,,drop=FALSE]
        fun<-original.ell;environment(fun)<-local.env
        z<-fun(param,x[keep,,drop=FALSE],Nx[ix,keep,drop=FALSE],N1x[ix,keep,drop=FALSE],deriv)
        z$fn<-z$fn+rowSums(Nx[ix,,drop=FALSE])*log(sum(Nx[ix,,drop=FALSE])/sum(Nx))
        ans$fn[ix]<-z$fn
        if(deriv){ans$dfn[ix,]<-z$dfn;ans$d2fn[ix,]<-z$d2fn}
      }
      ans
    }
  }
  env
}

fit.casecontrol <- function(inputs,methods=c("IPW"),param=rep(0,length(inputs$terms)),s=1000,
  p1.j=NULL,seed=1234,max.zero.rounds=3,max.candidates=10000,max.entries=1000000,research.source=NULL) {
  if(is.null(research.source))research.source <- file.path(dirname(system.file(package="popind")),"methods.R")
  if(length(param)!=length(inputs$terms) || any(!is.finite(param)))stop("Supply one finite starting value per displayed model coefficient")
  allowed <- casecontrol.methods(inputs,research.source)
  if(!length(methods) || any(!methods %in% allowed$method[allowed$available]))stop("Select only methods available for these inputs")
  x <- inputs$x;nyx <- inputs$nyx;Ny <- inputs$Ny;Nx <- inputs$Nx
  if(!is.null(Nx)) {
    keep<-Nx>0;x<-x[keep,,drop=FALSE];nyx<-nyx[keep,,drop=FALSE];Nx<-Nx[keep]
  }
  if(qr(cbind(1,x))$rank<length(param))stop("The active population design is rank deficient")
  env <- .casecontrol.environment(nyx,research.source);env$parp<-rep(NA_real_,length(param))
  tables <- binomial <- multinomial <- wake <- NULL
  get.tables <- function() {
    if(is.null(tables))tables<<-compatible.tables(nyx,Ny,Nx=Nx,N_j=inputs$N_j,N_k=inputs$N_k,K=inputs$K,
      max.candidates=max.candidates,max.entries=max.entries)
    if(!tables$feasible)stop("No admissible complete population table exists")
    tables
  }
  get.bank <- function(distr) {
    previous<-if(distr=="binomial")binomial else multinomial
    if(!is.null(previous))return(previous)
    probability<-if(is.null(p1.j))p1gx.logis(param,x) else p1.j
    if(!is.null(inputs$Nx) && !is.null(p1.j) && length(p1.j)==length(inputs$Nx))probability<-p1.j[inputs$Nx>0]
    z<-fit.eMLE.IS(param,x,Ny,Nx,nyx,s,probability,distr,max.zero.rounds,seed,fit=FALSE)
    if(distr=="binomial")binomial<<-z else multinomial<<-z
    z
  }
  get.wake <- function() {
    if(is.null(wake))wake<<-env$ATRUE2JK(param=param,x=x,Ni=Ny,nijk=nyx,Nj=Nx,apprx="binom")
    wake
  }
  results<-list();fits<-list();diagnostics<-list()
  for(method in methods) {
    warnings<-character();started<-proc.time()["elapsed"]
    value<-tryCatch(withCallingHandlers({
      info<-list();fit<-NULL;reported.ci<-NULL
      if(method %in% c("IPW","wMLENX")) {
        ix<-if(method=="IPW")rowSums(nyx)>0 else rep(TRUE,nrow(nyx))
        xx<-x[ix,,drop=FALSE];if(ncol(xx)==1L)xx<-drop(xx)
        nn<-nyx[ix,,drop=FALSE]
        margin<-if(method=="IPW")NULL else Nx[ix]
        units<-data.to.units(x=xx,Ny=Ny,nyx=nn)
        aux<-stats::nlm(minuslw,p=param,x=xx,Ny=Ny,Nx=margin,nyx=nn,data_svy=units,deriv=TRUE,hessian=TRUE)
        covUw<-lw(param=aux$estimate,x=xx,Ny=Ny,Nx=margin,nyx=nn,data_svy=units,deriv=TRUE)$covU
        invinfo<-solve(aux$hessian);covariance<-invinfo%*%covUw%*%invinfo
        se<-sqrt(diag(covariance));ok<-aux$code %in% c(1,2) && all(eigen(aux$hessian,symmetric=TRUE,only.values=TRUE)$values>0)
        if(!ok)se[]<-NA_real_
        fit<-cbind(Coef=aux$estimate,SE=se)
        info<-list(code=aux$code,iterations=aux$iterations,gradient=aux$gradient,
          covariance=covariance,information=aux$hessian,inference_valid=ok)
      } else if(method %in% c("eMLEb","eMLEm")) {
        z<-get.bank(if(method=="eMLEb")"binomial" else "multinomial")
        fitted<-fit.eMLE(param,x,Ny,Nx,nyx,z$proposal$N1j,wt=z$weights)
        fit<-cbind(Coef=fitted$estimate,SE=fitted$SE);info<-fitted$diagnostics
        info$sampling<-z$rejection_info;info$proposal_ESS<-1/sum(z$weights^2);info$seed<-seed
        info$variance<-"Existing Monte Carlo-corrected covariance"
      } else if(method=="True MLE") {
        z<-get.tables()
        aux<-stats::nlm(env$minusl_hat,p=param,x=x,Ny=Ny,Nx=z$N_jk,nyx=nyx,Nt1x=z$N1j,wt=1)
        d<-env$l_hat(aux$estimate,x,Ny,z$N_jk,nyx,z$N1j,wt=1,deriv=TRUE)
        eig<-eigen(d$info,symmetric=TRUE,only.values=TRUE)$values
        ok<-aux$code %in% c(1,2) && all(is.finite(eig)) && all(eig>0)
        se<-if(ok)sqrt(diag(solve(d$info))) else rep(NA_real_,length(param))
        fit<-cbind(Coef=aux$estimate,SE=se)
        info<-list(code=aux$code,iterations=aux$iterations,gradient=d$score,information=d$info,
          logLik=d$fn+log(z$n.tables),tables=z$n.tables,inference_valid=ok,
          variance="Inverse observed information of the complete finite sum; no Monte Carlo correction")
      } else if(method=="Wakeb") {
        fit<-get.wake();info<-list(approximation="Existing fixed-joint-margin binomial hybrid likelihood")
      } else if(method=="wMCEM") {
        if(!is.null(Nx)) {
          z<-get.bank("binomial");bank<-z$proposal;wt<-z$weights
          initial<-get.wake()
          info<-list(bank="Shared binomial IS bank",seed=seed,proposal_ESS=1/sum(wt^2),initialisation="Existing Wakeb fit")
        } else {
          z<-get.tables();bank<-list(N_jk=z$N_jk,N1j=z$N1j);wt<-rep(1/z$n.tables,z$n.tables)
          initial<-cbind(Coef=param)
          info<-list(bank="All enumerated compatible tables; no sampling",initialisation="Explicit user-entered starting coefficients; no joint margin assumed")
        }
        fit<-env$fit.wMCEM(param,rep(NA_real_,length(param)),x,Ny,nyx,bank,wt,nrow(bank$N1j),initial)
        info<-c(info,attr(fit,"inference"));info$variance<-"Original corrected Louis observed information; no additional Monte Carlo correction"
      } else if(method=="MCrake_wMLE") {
        z<-get.bank("binomial")
        fit<-env$fit.MCrake(param,rep(NA_real_,length(param)),drop(x),0:1,Ny,nyx,z$proposal,z$weights,inference=TRUE)
        info<-list(variance="Existing fixed-weight sandwich calculation",seed=seed)
      } else if(method %in% c("svyx","svyyx")) {
        fit<-env$fit.svy.calibrated(rep(NA_real_,length(param)),drop(x),Ny,Nx,nyx,
          calibration=if(method=="svyx")"X" else "YX")
        reported.ci<-matrix(NA_real_,length(param),2L)
        info<-list(variance="Existing survey-calibration SEs",
          confidence_intervals="The original wrapper does not retain confint endpoints; they are not replaced by 1.96*SE")
      }
      if(is.null(fit) || nrow(fit)!=length(param))stop("The existing routine did not return the expected coefficient vector")
      se.name<-intersect(c("SE","SEu"),colnames(fit))[1]
      if(is.na(se.name))stop("The routine did not return standard errors")
      list(fit=fit,info=info,se=fit[,se.name],reported.ci=reported.ci)
    },warning=function(w)warnings<<-c(warnings,conditionMessage(w))),error=function(e)e)
    elapsed<-unname(proc.time()["elapsed"]-started)
    if(inherits(value,"error")) {
      results[[method]]<-data.frame(method=method,term=inputs$terms,estimate=NA_real_,SE=NA_real_,
        CI_low=NA_real_,CI_high=NA_real_,OR=NA_real_,OR_low=NA_real_,OR_high=NA_real_,
        elapsed_seconds=elapsed,status=if(grepl("^Infeasible",conditionMessage(value)))"Infeasible calibration" else "Failed",
        warnings=paste(unique(warnings),collapse=" | "),error=conditionMessage(value))
    } else {
      b<-value$fit[,"Coef"];se<-value$se
      ci<-if(is.null(value$reported.ci))cbind(b-1.96*se,b+1.96*se) else value$reported.ci
      results[[method]]<-data.frame(method=method,term=inputs$terms,estimate=b,SE=se,
        CI_low=ci[,1],CI_high=ci[,2],OR=exp(b),OR_low=exp(ci[,1]),OR_high=exp(ci[,2]),
        elapsed_seconds=elapsed,status=if(all(is.finite(b)) && all(is.finite(se)))"Numerical result returned" else "Estimate or inference unavailable",
        warnings=paste(unique(warnings),collapse=" | "),error="")
      fits[[method]]<-value$fit;diagnostics[[method]]<-value$info
    }
  }
  list(results=do.call(rbind,results),fits=fits,diagnostics=diagnostics,inputs=inputs,
    tables=tables,banks=list(binomial=binomial,multinomial=multinomial),settings=list(param=param,s=s,seed=seed,
      max.zero.rounds=max.zero.rounds,max.candidates=max.candidates,max.entries=max.entries),
    limitations=c("Numerical convergence does not prove a finite MLE or Monte Carlo accuracy.",
      "General separation detection, large incomplete-margin IS, and arbitrary coarsened constraints are not implemented.",
      "All sample records must have complete covariates; no missing-data imputation is performed."))
}
