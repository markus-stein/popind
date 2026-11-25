# original R/weighted_loglik.R:400 -- p1gx.logis
p1gx.logis <- function(param, x, intercept=TRUE){
  if(intercept) addpar <- c(cbind(1,x) %*% param) else addpar <- c(x %*% param)
  epar <- exp(addpar)
  p1gx <- epar/(1+epar)
  p1gx[epar==Inf] <- 1
  return(p1gx)
}

# original R/weighted_loglik.R:455 -- data.to.units
data.to.units <- function(y=c(0,1), x=NULL, Ny, Nx=NULL, Nyx=NULL, nyx, R=1){

  # initial checks
  if(length(y) != 2) stop("Update function 'data.to.units' for 'y' not binary!!!") # and for y constant??? needed???
  if(is.null(x)) stop("Update function 'data.to.units' for 'x=NULL'!!!")  # to repeat only y variable???
  if(!is.null(Nx)) stop("Design weights do not use X margin, only case-control built in already!!!")
  if(R != 0 && R != 1) stop("'R' must be either 0 or 1!!!")
  if(R == 0 && is.null(Nyx)) stop("If 'R=0' then 'Nyx' must be given!!!")

  ## data in svy format
  J <- nrow(nyx)                # number cross-class levels in x
  ny <- colSums(nyx)            # case and control sample size
  wu <- Ny/ny                   # case and control weights
  data_svy <- cbind( x, nyx)    # data in svy format (the last two columns is nyx)
  dim_colx <- ncol(data_svy)-2  # dimension of column space of x
  cases_samp <- cbind( data_svy[rep( 1:J, nyx[,2]), 1:dim_colx], y=y[2], w=wu[2], R=1)
  contr_samp <- cbind( data_svy[rep( 1:J, nyx[,1]), 1:dim_colx], y=y[1], w=wu[1], R=1)
  data_samp <- rbind( cases_samp, contr_samp)   # sampled units
  data_units <- data_samp
  
  if(!is.null(Nyx) ||  R == 0){
    cases_nsamp <- cbind( data_svy[rep( 1:J, Nyx[,2] - nyx[,2]), 1:dim_colx], y=y[2], w=wu[2], R=0)
    contr_nsamp <- cbind( data_svy[rep( 1:J, Nyx[,1] - nyx[,1]), 1:dim_colx], y=y[1], w=wu[1], R=0)
    data_nsamp <- rbind( cases_nsamp, contr_nsamp)   # not sampled units
    rownames(data_nsamp) <- 1:nrow(data_nsamp)
    if(R == 0) return(data_nsamp)
    data_units <- rbind( data_units, data_nsamp)
  }

  # print(colnames(data_units)[1:J])
  # print(paste0("x", colnames(x)))
  # colnames(data_units)[1:J] <- paste0("x", colnames(x))
  # data_units$y <- factor(data_units$y, levels=y)
  # data_svy$x <- factor(data_svy$x, levels=x) ???
  if(is.null(dim(x)) || dim_colx == 1) colnames(data_units)[1] <- "x"
  rownames(data_units) <- 1:nrow(data_units)
  return(data_units)
}

# original R/weighted_loglik.R:500 -- data.to.counts
data.to.counts <- function(y=c(0,1), x=NULL, Ny, Nx=NULL, Nyx=NULL, nyx, R=1){
  
  ## initial checks 
  # to bring checks from function above!!!
  # if(!is.null(dim(x))) stop("update the 'data.to.counts' function for 'x' matrix!!!")
  if(!is.null(Nx)) stop("Design weights do not use X margin, only case-control built in already!!!")
  if(R != 0 && R != 1) stop("'R' must be 0 or 1!!!")
  if(R == 0 && is.null(Nyx)) stop("If 'R=0' then 'Nyx' must be given!!!")
  
  ## data in svy format
  # xy <- allcomb(list(x, y))
  ny <- colSums(nyx)   
  
  ### cases
  wu1 <- Ny[2]/ny[2]
  if(R == 1) counts1 <- nyx[,2]
    else counts1 <- Nyx[,2] - nyx[,2]
  cases <- cbind(x=x, y=y[2], counts=counts1, w=wu1, #wuv1=wu1 * (Ny[2]-1)/(ny[2]-1), 
                      R=R)
  # cases <- cbind(x=apply(x, 2, function(xx) rep(xx, nyx[,2])), y=1, w=wucase, wuv=wucase * (Ny[2]-1)/(ny[2]-1), R=1)
  # if(is.vector(x)) colnames(cases)[1] <- "x"
    # else 
      
  ### controls
  wu0 <- Ny[1]/ny[1]
  if(R == 1) counts0 <- nyx[,1]
    else counts0 <- Nyx[,1] - nyx[,1]
  controls <- cbind(x=x, y=y[1], counts=counts0, w=wu0, #wuv=wu0 * (Ny[1]-1)/(ny[1]-1), 
                         R=R)
  # controls <- cbind(x=apply(x, 2, function(xx) rep(xx, nyx[,1])), y=0, w=wucontrol, wuv=wucontrol * (Ny[1]-1)/(ny[1]-1), R=1)
  # if(is.integer(x)) colnames(controls) <- colnames(cases)

  ## cases and controls together
  data_svy <- data.frame( rbind(cases, controls))
  data_svy$y <- factor(data_svy$y, levels=y)
  if(is.vector(x)) data_svy$x <- factor(data_svy$x, levels=x)
  rownames(data_svy) <- 1:nrow(data_svy)
  
  return(data_svy)
}

# original R/weighted_loglik.R:578 -- vec.to.binmatrix
vec.to.binmatrix <- function(vec, label=NULL) {
  if(!is.vector(vec) & is.vector(label)) stop("If 'vec' is a vector then 'label' must be a list with levels per covariate!!!")

  if(is.null(dim(vec))){
    
    ## 'x' vector
    if(is.null(label)) label <- sort(unique(vec))
    M <- matrix( 0, nrow = length(vec), ncol = length(label), 
                dimnames = list( NULL, paste0( "x", label)))
    M[cbind(seq_len(length(vec)), match(vec, label))] <- 1L
  } else{
    
    ## 'x' matrix
    vec_names <- colnames(vec)
    nvar <- ncol(vec)
    # first variable
    label <- list(x = sort( unique( vec[,1])))
    M <- matrix( 0, nrow = nrow(vec), ncol = length(label[[1]]),
                 dimnames = list(NULL, paste0( vec_names[1], label[[1]])))
    M[cbind(seq_len(nrow(vec)), match( vec[,1], label[[1]]))] <- 1L
    for(ii in 2:ncol(vec)){
      label[[ii]] <- sort( unique( vec[,ii]))
      Maux <- matrix( 0, nrow = nrow(vec), ncol = length(label[[ii]]), 
                   dimnames = list(NULL, paste0( vec_names[ii], label[[ii]])))
      Maux[cbind(seq_len(nrow(vec)), match(vec[,ii], label[[ii]]))] <- 1L
      M <- cbind(M, Maux)
    }
  }
  return(M)
}

# original R/weighted_loglik.R:616 -- calib.X
calib.X <- function(x, Nx, data_svy){

n <- nrow(data_svy)     # total sample size
dim_colx <- NCOL(x)
J <- NROW(x)

if(dim_colx == 1){
  Ixx <- vec.to.binmatrix(data_svy[,1], x) 
} else if(dim_colx == 2){
  xbin <- vec.to.binmatrix(data_svy[,1:dim_colx])
  Ixx <- cbind( xbin[,1:2] * xbin[,3], xbin[,1:2] * xbin[,4])
} else{
  stop("Num. of variables in 'x' must be 1 or 2.  Under construction for more than 2 variables!!!") 
}
Nxest <- colSums(Ixx * data_svy[,"w"])     # recycling w into the sum
Ixx2 <- ALLcombsPROD(Ixx, 2)
lambdax <- (Nx - Nxest) %*% chol2inv( matrix( colSums( data_svy[,"w"] * Ixx2), ncol=J, nrow=J, byrow=T)) #solve( matrix( colSums( data_svy[,"w"] * Ixx2 ), ncol=J, nrow=J, byrow=T ) )
cw <- data_svy[,"w"] * (1 + rowSums( matrix( lambdax, nrow=n, ncol=J, byrow=TRUE) * Ixx)) # calibrated weights
return(cw)
}

# original R/weighted_loglik.R:215 -- lw
lw <- function(param, y=0:1, x, Ny, Nx=NULL, nyx, data_svy, deriv=FALSE, calib=FALSE, ...){

  ## initial values
  npar <- length(param)    # number of parameters
  if(is.null(dim(x))){
    J <- length(x)         # covariate(s) # of levels
    dim_colx <- 1          # dimension of x column space
    vec_covar <- data_svy[,1:dim_colx] # X covariate/design matrix 
    label_covar <- x                   # labels of X matrix
  } else{
    J <- nrow(x)           # covariate(s) # of levels
    dim_colx <- ncol(x)  # dimension of x column space
    vec_covar <- apply( data_svy[,1:dim_colx], 1, function(xx) 
      paste0(xx, collapse=""))  # X covariate/design matrix 
    label_covar <- apply(x, 1, function(xx) 
      paste0(xx, collapse=""))  # labels of X matrix                  
  }

  N <- sum(Ny)       # population size
  ny <- colSums(nyx) # strata sample sizes
  n <- sum(ny)       # total sample size

  ## consistency checks
  if(!is.null(dim(Nx))) stop("Update 'lw' function for 'Nx' matrix!!!")
  if(!is.null(Nx)) Nx <- matrix(Nx, nrow=1, ncol=J)

  # if(!is.numeric(Ny) || !is.numeric(Nx))
  #   stop("Ny and Nx must be numeric!!!")
  # if(is.null(dim(Nx)) && is.null(dim(N1x))){
  #   if(length(Nx) != J || length(N1x) != J) stop("Nx and N1x vectors must be length J!!!")
  #   Nx <- matrix(Nx, nrow=1, ncol=J, byrow=T)
  #   N1x <- matrix(N1x, nrow=1, ncol=J, byrow=T)
  # } else{
  #   #    print("Nx and N1x are matrix but with different dimensions, recycling rule applied!!!")
  #   if(is.null(dim(Nx))){S <- dim(N1x)[1]; Nx <- matrix(rep(Nx, length=S*J), nrow=S, ncol=J, byrow=T)}
  #   if(is.null(dim(N1x))){S <- dim(Nx)[1]; N1x <- matrix(rep(N1x, length=S*J), nrow=S, ncol=J, byrow=T)}
  # }
  if( calib==TRUE && is.null(Nx)) stop("If 'calib=TRUE' then 'Nx' must be provided!!!") # otherwise use the real NX as calibration??? simulation suggests better improvement

  ## initial conditional probabilities
  p1gx <- p1gx.logis(param=param, x=x)

  I0x <- I1x <- Ix <- matrix( rep(0, J), nrow=n, ncol=J)
  N0xest <- N1xest <- Nxest <- matrix(rep(0, J), nrow=1, ncol=J)

  data_counts <- data.to.counts(y=y, x=x, Ny=Ny, Nx=NULL, nyx=nyx, R=1)
  N1xest[1,] <- rowProds( as.matrix(data_counts[data_counts$y==1,c("counts","w")]))
  N0xest[1,] <- rowProds( as.matrix(data_counts[data_counts$y==0,c("counts","w")]))
  Nxest[1,] <- N0xest[1,] +  N1xest[1,]

  ## calibrated weights (to X margin... or full covariates margin...)
  if(calib) data_svy[,"w"] <- calib.X(x=x, Nx = Nx, data_svy = data_svy)
    # data_svy$cw <- cw
    # print(ellw <- sum( N1xest * log(p1gx) + (Nxest - N1xest) * log(1-p1gx) + Nxest * log(Nxest/N) ) )

  ## summation over X levels
  I0x <- I1x <- Ix <- matrix(rep(0, J), nrow=n, ncol=J)
  # N0xest <- N1xest <- Nxest <- matrix(rep(0, J), nrow=1, ncol=J)
  
  Ix <- vec.to.binmatrix( vec_covar, label_covar)
  ellw <- 0
  for(j in 1:J){
    # Ix[,j]  <- compareToRow( as.matrix(data_svy[,1:dim_colx]), as.matrix(x)[j,]) # C function for matching rows, see the end of this file
    I1x[,j] <- (data_svy[,"y"] == 1) * Ix[,j]  # (data_svy[,j])
    I0x[,j] <- (data_svy[,"y"] == 0) * Ix[,j]  # (data_svy[,j])
    N1xest[,j] <- sum( I1x[,j] * data_svy[,"w"] * data_svy[,"R"])
    N0xest[,j] <- sum( I0x[,j] * data_svy[,"w"] * data_svy[,"R"])
    Nxest[,j] <- N1xest[,j] + N0xest[,j]
    if(is.null(Nx)) ellw <- ellw + N1xest[,j] * log(p1gx[j]) + N0xest[,j] * log(1 - p1gx[j]) + Nxest[,j] * log(Nxest[,j]/N)
    else ellw <- ellw + N1xest[,j] * log(p1gx[j]) + (Nx[,j] - N1xest[,j]) * log(1 - p1gx[j]) + Nx[,j] * log(Nx[,j]/N)
  }
  # if(is.null(Nx)) ellw <- sum(N1xest * log(p1gx) + N0xest * log(1 - p1gx) + Nxest * log(Nxest/N))
  # else ellw <- sum(N1xest * log(p1gx) + (Nx - N1xest) * log(1 - p1gx) + Nx * log(Nx/N))

  # to calculate first and second derivatives
  if(deriv!=FALSE){

    # first derivatives
    if(is.null(Nx)) derivs <- deriv.ell(param=param, x = x, Nx = Nxest, N1x = N1xest, hessian = TRUE)
    else derivs <- deriv.ell(param=param, x = x, Nx = Nx, N1x = N1xest, hessian = TRUE)

    # covariance of Uu
    Uu <- deriv.ell(param=param, x = x, Nx = Ix, N1x = I1x)$gradient

    # independent sampling
    UuUuT <- ALLcombsPROD(Uu, 2)
    covU <- matrix( colSums(  data_svy[,"w"] * (data_svy[,"w"] - 1) * UuUuT ), ncol=npar, nrow=npar, byrow=T )

    # output if deriv!=TRUE
    return( list(fn = c(ellw, use.names=FALSE),
                 dfn = derivs$gradient,
                 d2fn = derivs$hessian,
                 covU = covU) )
  } else{
    # output if deriv==FALSE
    return(list(fn = c(ellw, use.names=FALSE)))   # log.scale = FALSE
  }
}

# original R/weighted_loglik.R:326 -- minuslw
minuslw <- function(param, x, Ny, Nx=NULL, nyx, data_svy, deriv=FALSE, calib=FALSE, ...){
  fn <- lw(param=param, x=x, Ny=Ny, Nx=Nx, nyx=nyx, data_svy=data_svy, deriv=deriv, calib=calib)   # individual likelihoods
  negfn <- -1 * fn$fn
  if(deriv!=FALSE){
    attr(negfn, "gradient") <- -1 * fn$dfn        # gradient
    # attr(negfn, "hessian") <- -1 * fn$d2fn        # hessian
  }
  negfn
}

# original R/weighted_loglik.R:351 -- deriv.ell
deriv.ell <- function(param, x, Nx, N1x, gradient=TRUE, hessian=FALSE){
  
  # initial conditional probabilities
  p1gx <- p1gx.logis(param=param, x=x) 
  
  # first derivatives
  dell_dpi <- dell.dp(p1gx=p1gx, Nx=Nx, N1x=N1x)    # derivative of lw with respect to pi
  dpi_dtheta <- dp_dtheta(param=param, x=x)       # derivative of pi with respect to theta
  
  output <- list()
  if( gradient == TRUE ){ 
    output$gradient = dell_dpi %*% dpi_dtheta    # gradient
    output$dell_dpi = dell_dpi
    output$dpi_dtheta = dpi_dtheta
  }

  # second derivatives
  if( hessian == TRUE ){ 
    d2ell_dpi <- d2lw_dp2(p1gx, Nx, N1x)               # 2nd deriv of Li with respect of p1gjk's
    dp2_dtheta <- kronecker(dpi_dtheta, dpi_dtheta)  # prod of derivs of pi with respect to theta
    output$hessian = (d2ell_dpi %*% dp2_dtheta) + (dell_dpi %*% d2p_dtheta(param, x)) # hessian
    output$d2ell_dpi = d2ell_dpi
    output$dpi2_dtheta = dp2_dtheta 
  }  

  return(output)  
}

# original R/weighted_loglik.R:338 -- dell.dp
dell.dp <- function(p1gx, Nx, N1x){        # new version of dLi_dp
  # p1gx: conditional probabilities, vector of length J;
  # Nx: matrix with pop X margins in each row;
  # N1x: matrix with pop cases in each row;

  if(is.null(dim(Nx)) || is.null(dim(N1x))) stop("Nx and N1x must be matrices!!!")
  mpi1s <- matrix( p1gx, nrow=nrow(N1x), ncol=ncol(N1x), byrow=T) # p1gj's in matrix form
  return( (N1x / mpi1s) - ((Nx - N1x) / (1 - mpi1s)) )            # matrix with dLi/dpis
}

# original R/weighted_loglik.R:382 -- d2lw_dp2
d2lw_dp2 <- function(p1gx, Nx, N1x, ...){
  
  if(is.null(dim(Nx)) || is.null(dim(N1x))) stop("Nx and N1x must be matrices!!!")
  d2lw_dp = NULL
  for(j in 1:length(p1gx)){     # would 'apply' improve it????????????
    d2lw = ( N1x[,j] / p1gx[j] - (Nx[,j] - N1x[,j]) / (1 - p1gx[j]) ) * dell.dp(p1gx, Nx, N1x)
    d2lw[,j] = ( (N1x[,j] / p1gx[j] - (Nx[,j] - N1x[,j]) / (1 - p1gx[j]))^2 -
                   N1x[,j] / p1gx[j]^2 - (Nx[,j] - N1x[,j]) / (1 - p1gx[j])^2 ) 
    d2lw_dp = cbind(d2lw_dp, d2lw)
  }
  return(d2lw_dp)     # result
}
