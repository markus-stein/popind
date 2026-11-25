# Application adapter: retain the original eMLE optimisation and corrected variance.
# No simulation coverage, parp, table generation or weight normalisation.
fit.eMLE <- function(param, x, Ny, Nx, nyx, Nt1x, wt=1){
  if(!is.matrix(nyx) || !is.numeric(nyx) || ncol(nyx)!=2 ||
     nrow(nyx)<2 || any(!is.finite(nyx)) || any(nyx<0) ||
     any(nyx!=floor(nyx))) stop("nyx must be a J by 2 nonnegative integer matrix, J >= 2.")
  J <- nrow(nyx)
  if(!is.numeric(Ny) || !is.null(dim(Ny)) || length(Ny)!=2 ||
     any(!is.finite(Ny)) || any(Ny<0) || any(Ny!=floor(Ny)) ||
     sum(Ny)<=0 || any(Ny<colSums(nyx)))
    stop("Ny must contain compatible integer outcome totals, ordered Y=0, Y=1.")
  if(sum(Ny)>2^53) stop("Population total exceeds exact integer representation.")
  if(!is.matrix(Nt1x) || !is.numeric(Nt1x) || ncol(Nt1x)!=J ||
     nrow(Nt1x)<2 || any(!is.finite(Nt1x)) || any(Nt1x<0) ||
     any(Nt1x!=floor(Nt1x)))
    stop("Nt1x must have at least two integer table rows and J columns.")
  s <- nrow(Nt1x)
  if(!is.numeric(Nx) || any(!is.finite(Nx)) || any(Nx<=0) ||
     any(Nx!=floor(Nx)))
    stop("Nx must contain positive integer profile totals; zero profiles are unsupported by lt.")
  if(is.null(dim(Nx))){
    if(length(Nx)!=J || sum(Nx)!=sum(Ny)) stop("Nx must have J entries summing to sum(Ny).")
    Ntx <- matrix(Nx,nrow=s,ncol=J,byrow=TRUE)
  } else{
    if(!is.matrix(Nx) || !identical(dim(Nx),dim(Nt1x)) ||
       any(rowSums(Nx)!=sum(Ny))) stop("Matrix Nx must match Nt1x and each row must sum to sum(Ny).")
    Ntx <- Nx
  }
  if(any(rowSums(Nt1x)!=Ny[2]) ||
     any(Nt1x<matrix(nyx[,2],nrow=s,ncol=J,byrow=TRUE)) ||
     any(Ntx-Nt1x<matrix(nyx[,1],nrow=s,ncol=J,byrow=TRUE)))
    stop("Nt1x contains inadmissible tables: outcome totals or sample lower bounds disagree.")
  if(!is.numeric(x) || any(!is.finite(x)) ||
     (!is.null(dim(x)) && !is.matrix(x))) stop("x must be a finite numeric vector or matrix.")
  if((is.null(dim(x)) && length(x)!=J) ||
     (!is.null(dim(x)) && (nrow(x)!=J || ncol(x)<1)))
    stop("x must have one row or value per profile.")
  X <- cbind(1,x)
  if(!is.numeric(param) || !is.null(dim(param)) || length(param)!=ncol(X) ||
     any(!is.finite(param))) stop("param must be a finite coefficient vector matching cbind(1,x).")
  if(qr(X)$rank<ncol(X)) stop("The coefficient design matrix is rank deficient.")
  if(!is.numeric(wt) || !is.null(dim(wt)) || !(length(wt) %in% c(1,s)) ||
     any(!is.finite(wt)) || any(wt<0) || !any(wt>0))
    stop("wt must be a nonnegative finite scalar or one weight per table, with positive mass.")
  initial <- l_hat(param,x,Ny,Nx,nyx,Nt1x,wt,deriv=TRUE)
  if(!is.finite(initial$fn) || any(!is.finite(initial$score)) ||
     any(!is.finite(initial$info))) stop("Initial likelihood or derivatives are not finite.")
  aux <- nlm(minusl_hat,p=param,x=x,Ny=Ny,Nx=Nx,nyx=nyx,Nt1x=Nt1x,wt=wt)
  fn <- l_hat(aux$estimate,x,Ny,Nx,nyx,Nt1x,wt,deriv=TRUE)
  if(any(!is.finite(aux$estimate)) || !is.finite(fn$fn) ||
     any(!is.finite(fn$score)) || any(!is.finite(fn$info)))
    stop("Fitted likelihood or derivatives are not finite.")
  if(!isTRUE(all.equal(fn$info,t(fn$info),tolerance=1e-8,check.attributes=FALSE)))
    stop("Observed information is not symmetric.")
  information.eigenvalues <- eigen(fn$info,symmetric=TRUE,only.values=TRUE)$values
  if(any(information.eigenvalues<=0)) stop("Observed information is singular or not positive definite.")
  corrected <- tryCatch(l_hat(aux$estimate,x,Ny,Nx,nyx,Nt1x,wt,
                             deriv=TRUE,corrected_var=TRUE),
                        error=function(e) stop(paste("Corrected covariance failed:",conditionMessage(e)),call.=FALSE))
  covariance <- corrected$cvar
  if(!is.matrix(covariance) || any(dim(covariance)!=length(param)) ||
     any(!is.finite(covariance)) ||
     !isTRUE(all.equal(covariance,t(covariance),tolerance=1e-8,check.attributes=FALSE)))
    stop("Corrected covariance is invalid or not symmetric.")
  covariance.eigenvalues <- eigen(covariance,symmetric=TRUE,only.values=TRUE)$values
  if(any(covariance.eigenvalues<=0)) stop("Corrected covariance is singular or not positive definite.")
  converged <- aux$code %in% c(1,2)
  se <- sqrt(diag(covariance))
  ci <- cbind(lower=aux$estimate-1.96*se,upper=aux$estimate+1.96*se)
  if(!converged){se[] <- NA_real_; ci[,] <- NA_real_}
  list(estimate=aux$estimate,SE=se,covariance=covariance,confint=ci,
       logLik=corrected$fn,
       diagnostics=list(code=aux$code,converged=converged,iterations=aux$iterations,
         gradient=aux$gradient,score=corrected$score,
         information=corrected$info,information_eigenvalues=information.eigenvalues,
         covariance_eigenvalues=covariance.eigenvalues,n.tables=s,
         inference_valid=converged,
         message=if(converged) "nlm converged (code 1 or 2)." else
           "nlm did not converge; standard errors and confidence intervals withheld.",
         weights_normalised=FALSE),optimisation=aux)
}
