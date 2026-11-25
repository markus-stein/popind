###############################################################################
#
# log-likelihood function for 2way tables - case-control (only logistic model?)
# 
# For population likelihood use true      Nyx
# For weighted   likelihood use estimated Nyx
# For sample     likelihood use sample    nyx
# For unit-level likelihood use           Iyx
#
###############################################################################


#' log-likelihood function 2way table - linear logistic model
#' @param param The logistic parameters
#' @param x The X levels (categories), it can be a combination of levels 
#' @param Ny The Y margin (column), optional for simple random, but needed in case-control
#' @param Nx The X margin (row), optional
#' @param N1x Population number of cases, optional, a vector for one table, and a matrix 'ncol=length(x)' for more tables
#' 
ell.table <- function(param, x, Nx, N1x, deriv=FALSE)
{
  # initial values  
  J <- nrow(nyx)          # number of covariate levels
  npar <- length(param)   # number of parameters
  N <- sum(Nx)            # Population size
  
  # consistency checks
  if(!is.numeric(Nx)) stop("Nx must be numeric!!!")
  if(is.null(dim(Nx)) && is.null(dim(N1x))){
    if(length(Nx) != J || length(N1x) != J) stop("Nx and N1x vectors must be length J!!!")
    Nx <- matrix(Nx, nrow=1, ncol=J, byrow=T)
    N1x <- matrix(N1x, nrow=1, ncol=J, byrow=T)
  } else{
    #    print("Nx and N1x are matrix but with different dimensions, recycling rule applied!!!")
    if(is.null(dim(Nx))){S <- dim(N1x)[1]; Nx <- matrix(rep(Nx, length=S*J), nrow=S, ncol=J, byrow=T)}
    if(is.null(dim(N1x))){S <- dim(Nx)[1]; N1x <- matrix(rep(N1x, length=S*J), nrow=S, ncol=J, byrow=T)}
  }
  
  # initial conditional probabilities
  p1gx <- p1gx.logis(param=param, x=x) 

  # # a slower attempt to calculate likelihood without a 'for' looping
  # mp1gx <- matrix(p1gx, ncol=ncol(N1x), nrow=nrow(N1x), byrow=TRUE)
  # ellw <- rowSums( N1x * log(mp1gx) + (Nx - N1x) * log(1 - mp1gx) + Nx * log(Nx/N) )
    
  # summation over X levels
  ell <- 0
  for(j in 1:J){
    ell <- ell + N1x[,j] * log(p1gx[j]) + (Nx[,j] - N1x[,j]) * log(1 - p1gx[j]) + Nx[,j] * log(Nx[,j]/N)
  }

  # to calculate first and second derivatives
  if(deriv!=FALSE){
    deriv_ell <- deriv.ell(param=param, x=x, Nx=Nx, N1x=N1x, hessian=TRUE)
    return( list( fn = c(ell, use.names=FALSE), 
                  dfn = deriv_ell$gradient, 
                  d2fn = deriv_ell$hessian))   # log.scale = FALSE
  } else{
    return( list( fn = c(ell, use.names=FALSE)))   # log.scale = FALSE
  }
}


#' negative of 'ell.table' for minimisation problem
#' 
minus.ell.table <- function(param, x, Nx=NULL, N1x=NULL, deriv=FALSE){
  fn <- ell.table(param=param, x=x, Nx=Nx, N1x=N1x, deriv=deriv)   # individual likelihoods
  negfn <- -1 * fn$fn
  if(deriv!=FALSE){
    attr(negfn, "gradient") <- -1 * fn$dfn        # gradient    
    # attr(negfn, "hessian") <- -1 * fn$d2fn        # hessian    
  }
  return(negfn)
}


#' estimated log-likelihood function
#' @param deriv to return first and second derivatives
#' @param GT Geyer and Thompson's (1992) EM importance sampling approximation - w_t^{-1} = L^c (theta_0, )
#' 
ell.EM <- function(param, x, Nx, N1x, wt=NULL, deriv=FALSE, GT=FALSE){ #, corrected_var=FALSE){
  if(is.null(dim(N1x))) s <- 1 else s <- nrow(N1x)    # num. of provided tables
  npar <- length(param)                                 # number of parameters
  ellt <- ell.table(param=param, x=x, Nx=Nx, N1x=N1x, deriv=deriv)  # indiv. log-liks
  
  if(GT){
    if(is.null(wt)) stop("In approximation `GT=TRUE` the importance weights were not found!!!")
    ell <- (1/s) * sum( exp( ellt$fn - wt))
  } else{
    if(is.null(wt)) wt <- rep(1/s, s) else wt <- wt / sum(wt)   # weights
    ell <- sum(ellt$fn * wt)                          # estimated likelihood
  }
  
  if(deriv==TRUE){# || corrected_var==TRUE){
    if(GT){
      score <- colSums( ellt$dfn * exp( ellt$fn - wt))  # est. score
    } else{
      score <- colSums( ellt$dfn * wt)                  # est. score
    }
  #   info <- (matrix(score, ncol=1) %*% score) -           # est. obs. information
  #     matrix(colMeans((fn$d2fn / estL) * wt), nrow=npar, ncol=npar)
  #   if(corrected_var==TRUE){
  #     Vhat <- cov(fn$dfn * wt)/(s * estL^2)             # covariance of individual scores
  #     invInfo <- solve(info)                            # inverse of info matrix
  #     cvar <- invInfo + invInfo %*% Vhat %*% invInfo    # corrected estimated covar. matrix
  #     # print("")
  #     # print(invInfo)
  #     # print(invInfo %*% Vhat %*% invInfo)
  #     return(list(fn=log(estL), score=score, info=info, cvar=cvar))
  #   } else{
    
        # ### or... from the psimulation file
    # # data_svy <- counts.to.svy(x=x, Ny=Ny, nyx=nyx)
    # # aux <- nlm(minus.ell.table, p=param, x=x, Ny=Ny, data_svy = data_svy, deriv=TRUE, hessian=TRUE)
    # auxEM2 <- nlm(minus.ell.EM, p=param, x=x, Nx=N1x_gen_ISb$N_jk, N1x=N1x_gen_ISb$N1j,
    #               deriv=TRUE, hessian=TRUE)
    # # wt=1/N1x_gen_ISb$di, deriv=TRUE, hessian=TRUE)
    # 
    # # dell <- ell.table( param=auxEM2$estimate, x=x, Nx=N1x_gen_ISb$N_jk, N1x=N1x_gen_ISb$N1j, deriv=TRUE)$dfn
    # # cov_dell <- matrix( rowSums(apply(dell, 1, function(xx) matrix(xx, nrow=2) %*% xx)), nrow=2)
    # # inv_cov_dell <- solve(cov_dell)
    # 
    # # covUw <- cov( dell)# * (1/N1x_gen_ISb$di))
    # invinfoEM2 <- solve( auxEM2$hessian)
    # # sandcov <- invinfoEM2 %*% covUw %*% invinfoEM2
    # # print(seEM2 <-  sqrt( diag( sandcov)))
    # print(seEM2 <- sqrt( diag( invinfoEM2)))
    # errorEM2 <- 1.96 * seEM2
    # coverEM2 <- (parp >= auxEM2$estimate - errorEM2 & parp <= auxEM2$estimate + errorEM2)
    # try.EM2 <- try( EM2 <- cbind(Coef = auxEM2$estimate, SE = seEM2, Cover = coverEM2))
    # if( any( class( try.EM2) == "try-error")) EM2 <- matrix( NA, nrow=nrow(full), 
    #                                                          ncol=ncol(full))
    
      return(list(fn=ell, dfn=score))#, info=info))
  #   }
  } else{
    return(list(fn=ell))
  }
}


#' negative of 'ell.EM' for minimisation problem
#' 
minus.ell.EM <- function(param, x, Nx=NULL, N1x=NULL, wt=1, deriv=FALSE, ...){
  fn <- ell.EM(param=param, x=x, Nx=Nx, N1x=N1x, wt=wt, deriv=deriv, ...)   # individual likelihoods
  negfn <- -1 * fn$fn
  if(deriv!=FALSE){
    attr(negfn, "gradient") <- -1 * fn$dfn        # gradient    
    # attr(negfn, "hessian") <- -1 * fn$d2fn        # hessian    
  }
  return(negfn)
}


#' Iterative fitting for EM in case-control design
#' @param GT Geyer and Thompson's (1992) EM importance sampling approximation - w_t^{-1} = L^c (theta_0, )
#'
MCEM2way_cc <- function(param, x, Ny, Nx=NULL, N1x=NULL, wt=NULL, nyx, s=1, tol=1.0e-4, 
                        maxiter=1000, distr="binomial", IS=TRUE, GT=FALSE, ...){
  # obscol, obsrow: vectors of observed row and column margins;
  # tol: tolerance for fitted values
  # maxiter: maximum of iterations

  # checking inputs
  if(is.null(Nx)) stop("to allow for by-column 'multinomial' population generation!!!")
  # if(!is.null(obsrow) && (sum(obscol) != sum(obsrow))) stop("Sum of margins must be equal!!!")
  # if(any(c(obscol,obsrow)==0)) stop("Observed margins can not contain zeros!!!")

  # initial values
  iter <- 0 #; rowcheck <- 1; colcheck <- 1;
  checkparam <- 1
  param_new <- param_hist <- param
  
  if(GT){
    auxEM2 <- nlm( minus.ell.EM, p=param_new, x=x, Nx=Nx, N1x=N1x, wt=wt, 
                   GT=TRUE, hessian=TRUE)
  } else {
    while(iter < maxiter && checkparam > tol){
      
      if(IS){
        # initialise weights
        ell0 <- ell.table(param=param, x=x, Nx=Nx, N1x=N1x) #???
        
        # step 1: importance weights
        ellt <- ell.table(param=param_new, x=x, Nx=Nx, N1x=N1x)
        # wt <- exp(ellt$fn) / exp(ell0$fn)   # generating N1jk's
        wt <- ellt$fn / ell0$fn               # generating N1jk's
        # print(ellt$fn - ell0$fn)
        # print(wt)
        
        # step 2: maximisation
        auxEM2 <- nlm(minus.ell.EM, p=param_new, x=x, Nx=Nx, N1x=N1x, wt=wt, 
                      deriv=TRUE, hessian=TRUE)
      } else{
        # step 1: pop generation and average
        p1x <- c(plogis(cbind(1,x) %*% param_new))    # estimated vector p1|x
        N1x_gen <- N1j.IS(s=s, N1_=Ny[2], N_jk=Nx, nij=nyx, p1.j=p1x, distr=distr)  # generating N1jk's
        
        # step 2: maximisation
        auxEM2 <- nlm(minus.ell.EM, p=param_new, x=x, Nx=N1x_gen$N_jk, N1x=N1x_gen$N1j,
                      deriv=TRUE, hessian=TRUE)
        # wt=1/N1x_gen$di, deriv=TRUE, hessian=TRUE)
      }
      
      checkparam <- max(abs(param_new - auxEM2$estimate))
      iter <- iter + 1
      param_new <- auxEM2$estimate
      param_hist <- rbind(param_hist, param_new)
      if(iter==maxiter) print("MCEM: Maximum of iterations reached!!!")
    }
    
    # print(paste0("MCEM ", iter, " iterations."))
    # plot(1:(iter+1), param_hist[,2], type="l")
    # abline(h=parp[2])
    # abline(h=full[2,1])
    # abline(h=cc[2,1])
    # abline(h=true[2,1])
  }  
  
  if(IS | GT){
    return(c(auxEM2, list(number.iterations=iter, tolerance=checkparam)))    
  } else{
    return(c(auxEM2, N1x_gen, list(number.iterations=iter, tolerance=checkparam)))
  }
}



#' #' first derivative of lw with respect to p(1|j)
#' #' 
#' dell.table_dp <- function(p1gx, Nx, N1x){        # new version of dLi_dp
#'   # p1gx: conditional probabilities, vector of length J;
#'   # Nx: matrix with pop X margins in each row;
#'   # N1x: matrix with pop cases in each row;
#' 
#'   if(is.null(dim(Nx)) || is.null(dim(N1x))) stop("Nx and N1x must be matrices!!!")
#'   mpi1s <- matrix(p1gx, nrow=nrow(N1x), ncol=ncol(N1x), byrow=T)  # p1gj's in matrix form
#'   return( (N1x / mpi1s) - ((Nx - N1x) / (1 - mpi1s)) )            # matrix with dLi/dpis
#' }
#' 
#' 
#' scorelw <- function(param, x, Nx, N1x){
#'   # initial conditional probabilities
#'   addpar <- c(cbind(1,x) %*% param)
#'   epar <- exp(addpar)
#'   p1gx <- epar/(1+epar)
#'   p1gx[epar==Inf] <- 1
#'   
#'   dlw_dpi <- dlw_dp(p1gx=p1gx, Nx=Nx, N1x=N1x)    # derivative of lw with respect to pi
#'   dpi_dtheta <- dp_dtheta(param=param, x=x)       # derivative of pi with respect to theta
#'   dlw_dpi %*% dpi_dtheta                          # first derivative of Lw
#' }
#' 
#' 
#' 
#' #' second derivative of lw with respect to pi(i|j)
#' #' 
#' d2lw_dp2 <- function(p1gx, Nx, N1x, ...){
#'   
#'   if(is.null(dim(Nx)) || is.null(dim(N1x))) stop("Nx and N1x must be matrices!!!")
#'   d2lw_dp = NULL
#'   for(j in 1:length(p1gx)){     # would 'apply' improve it????????????
#'     d2lw = ( N1x[,j] / p1gx[j] - (Nx[,j] - N1x[,j]) / (1 - p1gx[j]) ) * dlw_dp(p1gx, Nx, N1x)
#'     d2lw[,j] = ( (N1x[,j] / p1gx[j] - (Nx[,j] - N1x[,j]) / (1 - p1gx[j]))^2 -
#'                    N1x[,j] / p1gx[j]^2 - (Nx[,j] - N1x[,j]) / (1 - p1gx[j])^2 ) 
#'     d2lw_dp = cbind(d2lw_dp, d2lw)
#'   }
#'   return(d2lw_dp)     # result
#' }

# ell.c <- function(param, x, Nx, N1x, wt=NULL, deriv=FALSE){ #, corrected_var=FALSE){
#     if(is.null(dim(N1x))) s <- 1 else s <- nrow(N1x)    # num. of provided tables
#     npar <- length(param)                                 # number of parameters
#     fn <- ell.table(param=param, x=x, Nx=Nx, N1x=N1x, deriv=deriv)  # indiv. log-liks
#     if(is.null(wt)) wt <- rep(1/s, s) else wt <- wt / sum(wt)   # weights
#     ell <- sum(fn$fn * wt)                          # estimated likelihood
#     if(deriv==TRUE){# || corrected_var==TRUE){
#       score <- colSums(fn$dfn * wt)                 # est. score
#       #   info <- (matrix(score, ncol=1) %*% score) -           # est. obs. information
#       #     matrix(colMeans((fn$d2fn / estL) * wt), nrow=npar, ncol=npar)
#       #   if(corrected_var==TRUE){
#       #     Vhat <- cov(fn$dfn * wt)/(s * estL^2)             # covariance of individual scores
#       #     invInfo <- solve(info)                            # inverse of info matrix
#       #     cvar <- invInfo + invInfo %*% Vhat %*% invInfo    # corrected estimated covar. matrix
#       #     # print("")
#       #     # print(invInfo)
#       #     # print(invInfo %*% Vhat %*% invInfo)
#       #     return(list(fn=log(estL), score=score, info=info, cvar=cvar))
#       #   } else{
#       return(list(fn=ell, dfn=score))#, info=info))
#       #   }
#     } else{
#       return(list(fn=ell))
#     }
#     
# }