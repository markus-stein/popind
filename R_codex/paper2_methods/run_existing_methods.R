# Separate, scoped Paper 2 comparison. Parked Paper 1 and all inputs are read-only.
# Rscript --vanilla run_existing_methods.R <paper1.R> <paper2.R> <final.rds> <new-output-dir> <wmcem|ipf|wake>
# No sampler is called. Repeated calls resume only this output's completed keys.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=5L) stop("Supply paper1.R, paper2.R, final results RDS, output directory, method")
files <- normalizePath(args[1:3],winslash="/",mustWork=TRUE)
out <- normalizePath(args[4],winslash="/",mustWork=FALSE)
stage <- match.arg(args[5],c("wmcem","ipf","wake"))
for(p in c("MASS","matrixStats","survey")) if(!requireNamespace(p,quietly=TRUE)) stop("Missing package: ",p)
suppressPackageStartupMessages({library(MASS);library(matrixStats);library(survey)})
hashes <- tools::md5sum(files)
if(!dir.exists(out)) dir.create(out,recursive=TRUE)
checkpoint <- file.path(out,"completed_methods.rds")
old <- if(file.exists(checkpoint)) readRDS(checkpoint) else list(hashes=hashes,runs=list())
stopifnot(identical(old$hashes,hashes))
saved <- readRDS(files[3]);base <- saved$base$objects
n <- base$nyx_live;N <- 9592L;ages <- c(4771L,3691L,1130L);totals <- c(111L,223L,446L,891L)
x <- as.matrix(expand.grid(zika_positive=0:1,age_score=1:3))
stopifnot(identical(as.integer(n),c(34L,0L,20L,0L,8L,0L,9L,10L,6L,3L,3L,0L)))
# Load definitions only, never source or execute a research workflow.
p1 <- new.env(parent=.GlobalEnv)
for(e in as.list(parse(files[1]))) if(is.call(e) && identical(e[[1]],as.name("<-")) &&
  is.symbol(e[[2]]) && is.call(e[[3]]) && identical(e[[3]][[1]],as.name("function"))) eval(e,p1)
p1$nyx <- n;p1$parp <- rep(NA_real_,3L)
original.lt <- p1$lt;original.ell <- p1$ell.table
stopifnot(all(c("MCEM2way_cc","fit.wMCEM","paper1.mcem.information","fit.wMLE.2x2x2","ipf_2way") %in% ls(p1)))

# Existing Paper 2 empty-profile mask convention, applied to the two unchanged
# Paper 1 evaluators in this private environment only. No tables are discarded.
p1$lt <- function(param,x,Ny,Nx,nyx,N1x,log.scale=TRUE,deriv=FALSE) {
  if(is.null(dim(N1x))) N1x <- matrix(N1x,1L)
  if(is.null(dim(Nx))) Nx <- matrix(Nx,nrow(N1x),ncol(N1x),byrow=TRUE)
  mask <- apply(Nx>0,1,paste0,collapse="");s <- nrow(Nx);p <- length(param)
  ans <- list(fn=numeric(s))
  if(deriv) {ans$dfn<-matrix(0,s,p);ans$d2fn<-matrix(0,s,p*p)}
  for(m in unique(mask)) {
    ix <- which(mask==m);keep <- Nx[ix[1],]>0
    z <- original.lt(param,x[keep,,drop=FALSE],Ny,Nx[ix,keep,drop=FALSE],
      nyx[keep,,drop=FALSE],N1x[ix,keep,drop=FALSE],log.scale,deriv)
    ans$fn[ix]<-z$fn
    if(deriv){ans$dfn[ix,]<-z$dfn;ans$d2fn[ix,]<-z$d2fn}
  }
  ans
}
p1$ell.table <- function(param,x,Nx,N1x,deriv=FALSE) {
  if(is.null(dim(N1x))) N1x<-matrix(N1x,1L)
  if(is.null(dim(Nx))) Nx<-matrix(Nx,nrow(N1x),ncol(N1x),byrow=TRUE)
  s<-nrow(Nx);p<-length(param);mask<-apply(Nx>0,1,paste0,collapse="")
  ans<-list(fn=numeric(s));if(deriv){ans$dfn<-matrix(0,s,p);ans$d2fn<-matrix(0,s,p*p)}
  for(m in unique(mask)) {
    ix<-which(mask==m);keep<-Nx[ix[1],]>0
    local.env<-new.env(parent=p1);local.env$nyx<-n[keep,,drop=FALSE]
    fun<-original.ell;environment(fun)<-local.env
    z<-fun(param,x[keep,,drop=FALSE],Nx[ix,keep,drop=FALSE],N1x[ix,keep,drop=FALSE],deriv)
    # Preserve ell.table's original full-bank normaliser sum(Nx), even when
    # evaluating by masks. This adjustment is independent of coefficients.
    z$fn<-z$fn+rowSums(Nx[ix,,drop=FALSE])*log(sum(Nx[ix,,drop=FALSE])/sum(Nx))
    ans$fn[ix]<-z$fn
    if(deriv){ans$dfn[ix,]<-z$dfn;ans$d2fn[ix,]<-z$d2fn}
  }
  ans
}
lse <- function(v){a<-max(v);if(!is.finite(a))a else a+log(sum(exp(v-a)))}
initial <- function(N1,total) {
  ref<-if(N1==31L)base$n1_31_joint_method_results else base$n1_89_joint_method_results
  ref<-ref[ref$method=="Wakeb" & ref$N_Z1==if(is.na(total))446L else total,]
  if(nrow(ref)!=1L || any(!is.finite(unlist(ref[c("beta0","beta_Z","beta_A")])))) stop("Saved Wakeb initialisation unavailable")
  as.numeric(ref[1,c("beta0","beta_Z","beta_A")])
}
bank <- function(setting,N1,total) {
  if(setting!="joint") {
    f<-saved$scenario_fits[[paste(setting,N1,if(is.na(total))"NA" else total,"eMLEb",sep="_")]]
    return(list(Nx=f$Nx,N1x=f$N1x,wt=f$weights,seed=f$seed,ref=f))
  }
  if(N1==31L) {
    f<-base$n1_31_emle[[paste(total,1510373112L,sep="_")]]
    return(list(Nx=f$proposal$N_jk,N1x=f$proposal$N1j,wt=f$weights,seed=f$inputs$seed,ref=f$fit))
  }
  ii<-which(vapply(base$emle_runs,function(f)f$N_Z1==total,logical(1)))
  stopifnot(length(ii)==1L);f<-base$emle_runs[[ii]]
  list(Nx=matrix(base$joint_margins[[as.character(total)]],nrow(f$allocations),6,byrow=TRUE),
    N1x=f$allocations,wt=f$normalized_weights,seed=f$seed,ref=f)
}
commit <- function(key,run) {
  old$runs[[key]]<<-run
  saveRDS(old,checkpoint)
  rows<-lapply(old$runs,`[[`,"summary")
  columns<-unique(unlist(lapply(rows,names)))
  rows<-lapply(rows,function(d){for(k in setdiff(columns,names(d)))d[[k]]<-NA;d[,columns,drop=FALSE]})
  write.csv(do.call(rbind,rows),file.path(out,"method_comparison.csv"),row.names=FALSE,na="")
  print(run$summary,row.names=FALSE,digits=8);flush.console()
}
if(stage=="wmcem") for(setting in c("joint","separate","age_only")) for(N1 in c(31L,89L))
  for(total in if(setting=="age_only")NA_integer_ else totals) {
    key<-paste(setting,N1,total,"wMCEM",sep="_");if(!is.null(old$runs[[key]]))next
    b<-bank(setting,N1,total);s<-nrow(b$Nx);Ny<-c(N-N1,N1);start<-initial(N1,total)
    stopifnot(s==length(b$wt),all(rowSums(b$Nx)==N),all(rowSums(b$N1x)==N1),
      all(sweep(b$N1x,2,n[,2],"-")>=0),all(sweep(b$Nx-b$N1x,2,n[,1],"-")>=0),
      all(b$wt>0),abs(sum(b$wt)-1)<1e-10)
    # Boundaries use the saved complete bank; do not generate or replace tables.
    run<-p1$run.method(p1$fit.wMCEM(start,rep(NA_real_,3),x,Ny,n,
      list(N_jk=b$Nx,N1j=b$N1x),b$wt,s,cbind(Coef=start)))
    row<-data.frame(setting=setting,N1=N1,N_Z1=total,method="wMCEM",seed=b$seed,
      retained=s,proposal_ESS=1/sum(b$wt^2),elapsed_seconds=run$elapsed,
      status=run$status,error=run$error_message,warnings=run$warnings,
      beta0=NA_real_,beta_Z=NA_real_,beta_A=NA_real_,SE_beta_Z=NA_real_,OR=NA_real_,CI_low=NA_real_,CI_high=NA_real_,
      initialisation="Saved joint Wakeb coefficients; age-only uses 446 tuning start only")
    if(!is.null(run$value)) {
      f<-run$value;inf<-attr(f,"inference");bb<-f[,"Coef"];se<-f[,"SE"]
      row$beta0<-bb[1];row$beta_Z<-bb[2];row$beta_A<-bb[3];row$SE_beta_Z<-se[2]
      row$OR<-exp(bb[2]);row$CI_low<-exp(bb[2]-1.96*se[2]);row$CI_high<-exp(bb[2]+1.96*se[2])
      row$convergence<-inf$code;row$EM_iterations<-inf$number.iterations;row$parameter_change<-inf$tolerance
      row$conditional_ESS<-inf$ESS;row$max_score<-max(abs(inf$score));row$information_min<-min(eigen(inf$information,symmetric=TRUE,only.values=TRUE)$values)
      row$logLik<-lse(log(b$wt)+p1$lt(bb,x,Ny,b$Nx,n,b$N1x)$fn)-log(s)
      row$eMLEb_beta_Z<-b$ref$estimate[2];row$eMLEb_SE_beta_Z<-b$ref$SE[2]
      row$eMLEb_OR<-exp(b$ref$estimate[2]);row$eMLEb_logLik<-b$ref$logLik
      row$logLik_difference<-row$logLik-row$eMLEb_logLik
    }
    commit(key,list(summary=row,run=run,bank_source=files[3],bank_key=key,
      initial=start,variance="Existing corrected Paper 1 Louis observed information; no extra MC correction"))
  }
if(stage=="ipf") for(N1 in c(31L,89L)) for(total in totals) {
  key<-paste("separate",N1,total,"wMLE_IPF",sep="_");if(!is.null(old$runs[[key]]))next
  Nx<-c(p1$ipf_2way(obscol=ages,obsrow=c(N-total,total))$fitted.table)
  stopifnot(max(abs(colSums(matrix(Nx,2,3))-ages))<1e-8,
    max(abs(rowSums(matrix(Nx,2,3))-c(N-total,total)))<1e-8)
  p1$nyx<-n
  design<-x;colnames(design)<-c("x","z")
  run<-p1$run.method(p1$fit.wMLE.2x2x2(initial(N1,total),rep(NA_real_,3),design,c(N-N1,N1),Nx,n,calib=FALSE))
  row<-data.frame(setting="separate",N1=N1,N_Z1=total,method="wMLE_IPF",elapsed_seconds=run$elapsed,
    status=run$status,error=run$error_message,warnings=run$warnings,beta0=NA_real_,beta_Z=NA_real_,beta_A=NA_real_,SE_beta_Z=NA_real_,OR=NA_real_,CI_low=NA_real_,CI_high=NA_real_)
  if(!is.null(run$value)){bb<-run$value[,"Coef"];se<-run$value[,"SE"];row$beta0<-bb[1];row$beta_Z<-bb[2];row$beta_A<-bb[3];row$SE_beta_Z<-se[2];row$OR<-exp(bb[2]);row$CI_low<-exp(bb[2]-1.96*se[2]);row$CI_high<-exp(bb[2]+1.96*se[2])}
  commit(key,list(summary=row,run=run,IPF_margin=Nx,variance="Existing Paper 1 fixed-margin sandwich",assumption="Uniform IPF start gives independence; no summation over margins"))
}
if(stage=="wake") {
  # Vectorised evaluation of the unchanged AloglikNEW fixed-margin expression.
  # No approximation is added to the outer separate-margin sum.
  for(N1 in c(31L,89L)) for(total in totals) {
    key<-paste("separate",N1,total,"Wakeb",sep="_");if(!is.null(old$runs[[key]]))next
    started<-proc.time()[["elapsed"]];Nx<-base$separate_N1_31_candidates[[as.character(total)]]
    M<-sweep(Nx,2,rowSums(n),"-");Nstar<-N-sum(n);R<-N1-sum(n[,2]);nj<-rowSums(n)
    constant<-lfactorial(Nstar)-rowSums(lfactorial(M))+lfactorial(sum(nj))-sum(lfactorial(nj))-
      dhyper(sum(n[,2]),N1,N-N1,sum(n),log=TRUE)
    for(j in 1:6) {nz<-M[,j]>0;constant[nz]<-constant[nz]+(M[nz,j]+nj[j])*log(M[nz,j]/Nstar);if(nj[j]>0)constant[!nz]<- -Inf}
    objective<-function(beta) {
      prob<-drop(plogis(cbind(1,x)%*%beta));mu<-drop(M%*%prob)
      lse(constant+dbinom(R,Nstar,mu/Nstar,log=TRUE))+sum(dbinom(n[,2],nj,prob,log=TRUE))
    }
    start<-initial(N1,total)
    idx<-unique(c(1L,as.integer(nrow(M)/2),nrow(M)))
    conditional.error<-max(vapply(idx,function(i){
      raw<-p1$AloglikNEW(start,x,c(N-N1,N1)-colSums(n),n,M[i,],"binom",NULL)$logL
      prob<-drop(plogis(cbind(1,x)%*%start));vec<-constant[i]+dbinom(R,Nstar,sum(M[i,]*prob)/Nstar,log=TRUE)+sum(dbinom(n[,2],nj,prob,log=TRUE))
      if(is.infinite(raw)&&is.infinite(vec)&&sign(raw)==sign(vec))0 else abs(raw-vec)
    },numeric(1)))
    stopifnot(is.finite(conditional.error),conditional.error<1e-7)
    timing<-system.time(value<-objective(start))[["elapsed"]]
    cat(key,':',nrow(Nx),'margins; objective seconds',timing,'; conditional expression error',conditional.error,'\n');flush.console()
    if(timing>2)stop("Wakeb objective too slow for a minor adaptation; discuss before a larger calculation")
    run<-p1$run.method(nlm(function(b)-objective(b),p=start,hessian=TRUE))
    row<-data.frame(setting="separate",N1=N1,N_Z1=total,method="Wakeb",margins=nrow(Nx),
      elapsed_seconds=proc.time()[["elapsed"]]-started,status=run$status,error=run$error_message,warnings=run$warnings,
      conditional_expression_error=conditional.error,beta0=NA_real_,beta_Z=NA_real_,beta_A=NA_real_,SE_beta_Z=NA_real_,OR=NA_real_,CI_low=NA_real_,CI_high=NA_real_)
    if(!is.null(run$value)) {
      f<-run$value;bb<-f$estimate;ev<-eigen(f$hessian,symmetric=TRUE,only.values=TRUE)$values
      se<-if(f$code%in%c(1,2)&&all(ev>0))sqrt(diag(solve(f$hessian))) else rep(NA_real_,3)
      row$beta0<-bb[1];row$beta_Z<-bb[2];row$beta_A<-bb[3];row$SE_beta_Z<-se[2];row$OR<-exp(bb[2]);row$CI_low<-exp(bb[2]-1.96*se[2]);row$CI_high<-exp(bb[2]+1.96*se[2]);row$convergence<-f$code;row$iterations<-f$iterations;row$max_score<-max(abs(f$gradient));row$information_min<-min(ev);row$logLik<- -f$minimum
    }
    commit(key,list(summary=row,run=run,approximation="Original fixed-margin AloglikNEW binomial contribution, summed before maximisation"))
  }
  cat("Wakeb age-only not attempted: about 19.36 billion joint margins; substantial outer-sum computation requires discussion.\n")
}
coefficient.rows <- list();reference.rows <- list()
for(key in names(old$runs)) {
  r<-old$runs[[key]];f<-r$run$value;if(is.null(f))next
  if(r$summary$method=="Wakeb") {
    b<-f$estimate;ev<-eigen(f$hessian,symmetric=TRUE,only.values=TRUE)$values
    se<-if(f$code%in%c(1,2)&&all(ev>0))sqrt(diag(solve(f$hessian)))else rep(NA_real_,3)
  }else{b<-f[,"Coef"];se<-f[,"SE"]}
  coefficient.rows[[key]]<-data.frame(key=key,setting=r$summary$setting,N1=r$summary$N1,N_Z1=r$summary$N_Z1,
    method=r$summary$method,term=c("(Intercept)","zika_positive","age_score"),estimate=b,SE=se,
    CI_lower=b-1.96*se,CI_upper=b+1.96*se,OR=exp(b),OR_lower=exp(b-1.96*se),OR_upper=exp(b+1.96*se),
    elapsed_seconds=r$summary$elapsed_seconds,row.names=NULL)
  if(r$summary$method=="wMCEM") {
    ref<-bank(r$summary$setting,r$summary$N1,r$summary$N_Z1)$ref
    ci<-if(!is.null(ref$OR_CI))ref$OR_CI else exp(ref$confint[2,])
    reference.rows[[key]]<-data.frame(setting=r$summary$setting,N1=r$summary$N1,N_Z1=r$summary$N_Z1,
      seed=r$summary$seed,retained=r$summary$retained,eMLEb_beta_Z=ref$estimate[2],eMLEb_SE_beta_Z=ref$SE[2],
      eMLEb_OR=exp(ref$estimate[2]),eMLEb_CI_low=ci[1],eMLEb_CI_high=ci[2],
      wMCEM_beta_Z=b[2],wMCEM_SE_beta_Z=se[2],wMCEM_OR=exp(b[2]),wMCEM_CI_low=exp(b[2]-1.96*se[2]),
      wMCEM_CI_high=exp(b[2]+1.96*se[2]),logLik_difference=r$summary$logLik_difference)
  }
}
if(length(coefficient.rows)) write.csv(do.call(rbind,coefficient.rows),file.path(out,"coefficients_and_intervals.csv"),row.names=FALSE,na="")
if(length(reference.rows)) write.csv(do.call(rbind,reference.rows),file.path(out,"same_bank_eMLEb_comparison.csv"),row.names=FALSE,na="")
# Targeted evaluator checks: one saved positive table and one saved boundary
# table. Only likelihood/derivative evaluation, never fitting or new sampling.
test<-bank("separate",31L,111L)
ii<-c(which(rowSums(test$Nx==0)==0)[1],which(rowSums(test$Nx==0)>0)[1])
nx<-test$Nx[ii,,drop=FALSE];tt<-test$N1x[ii,,drop=FALSE];b<-initial(31L,111L)
adapt.lt<-p1$lt(b,x,c(N-31L,31L),nx,n,tt,deriv=TRUE)
adapt.ell<-p1$ell.table(b,x,nx,tt,deriv=TRUE)
errors<-numeric(2)
for(i in 1:2) {
  keep<-nx[i,]>0
  a<-original.lt(b,x[keep,,drop=FALSE],c(N-31L,31L),nx[i,keep],n[keep,,drop=FALSE],tt[i,keep],deriv=TRUE)
  env<-new.env(parent=p1);env$nyx<-n[keep,,drop=FALSE];fun<-original.ell;environment(fun)<-env
  c<-fun(b,x[keep,,drop=FALSE],nx[i,keep],tt[i,keep],deriv=TRUE)
  errors[i]<-max(abs(c(adapt.lt$fn[i]-a$fn,adapt.lt$dfn[i,]-a$dfn,adapt.lt$d2fn[i,]-a$d2fn,
    adapt.ell$fn[i]-(c$fn-N*log(2)),adapt.ell$dfn[i,]-c$dfn,adapt.ell$d2fn[i,]-c$d2fn)))
}
stopifnot(all(is.finite(errors)),max(errors)<1e-7,identical(tools::md5sum(files),hashes))
write.csv(data.frame(configuration=c("Positive profile table","Empty profile table"),maximum_difference=errors),
  file.path(out,"boundary_adapter_checks.csv"),row.names=FALSE)
write.csv(data.frame(check=c("Parked Paper 1 source unchanged","Paper 2 source unchanged","Original saved result RDS unchanged"),
  passed=unname(tools::md5sum(files)==hashes)),file.path(out,"source_preservation.csv"),row.names=FALSE)
cat("Stage complete. Input/source hashes unchanged. Output:",out,"\n")
