# original R/functions_01.R:132 -- ALLcombsPROD
ALLcombsPROD <- function(matriz, MARGIN){    # computes FUN of all rows/columns cobinations 2by2
# ALLcombsFUN <- function(matriz, MARGIN, FUN){    # computes FUN of all rows/columns cobinations 2by2
  if(is.null(dim(matriz))) stop("matriz must be a matrix!!!")
  if(MARGIN!=1 && MARGIN!=2) stop("MARGING=1 for rows and MARGIN=2 for columns!!!")
#   if(!is.function(FUN)) stop("FUN must be a function!!!")
  if(MARGIN==1){
    nrows <- nrow(matriz)
    allcombs <- expand.grid(1:nrows,1:nrows)
    result <- apply(allcombs, 1, function(xx) matriz[xx[2],]*matriz[xx[1],])
    return(matrix(result, nrow=nrows^2, ncol=ncol(matriz),byrow=TRUE))
  } else{
    ncols <- ncol(matriz)
    allcombs <- expand.grid(1:ncols,1:ncols)
    return(apply(allcombs, 1, function(xx) matriz[,xx[2]]*matriz[,xx[1]]))
  }
#   return(apply(allcombs, 1, function(xx) eval(parse(text=paste(FUN,"(matriz[,xx[1]],matriz[,xx[2]])", sep="")))))
}

# original R/functions_01.R:185 -- all2xJ
all2xJ <- function(seqs, N1_=NULL){
  nseq = unlist(lapply(seqs, length)) # number of values for each row 
  row2 = rep.int(seqs[[2]], rep.int(nseq[1],nseq[2]))
  ctab = cbind(row1 = seqs[[1]], row2)   # current table
  if(length(seqs) == 2) {
    if(is.null(N1_)){
      return( ctab ) 
    } else{
      return( cbind(ctab, row3 = N1_ - rowSums(ctab)) )
    }
  } else{
    #     for(i in 3:(length(seq)-1)){
    for(i in 3:length(seqs)){
      crow = rep.int(seqs[[i]], rep.int(nrow(ctab),nseq[i]))
      ctab = cbind(ctab[rep(1:nrow(ctab), nseq[i]),], crow)
    }
  }
  if(is.null(N1_)){
    return(ctab)
  } else{
    result = cbind(ctab, N1_ - rowSums(ctab))
    colnames(result) = paste("row",1:(length(seqs)+1), sep="")
    return(result)
  }
}

# canonical R/importance_sampling.R -- N1j.IS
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
  
  if(!is.matrix(nij) || !is.numeric(nij) || ncol(nij)!=2 ||
     any(!is.finite(nij)) || any(nij<0) || any(nij!=floor(nij)))
    stop("nij must contain nonnegative integer sample counts in two columns")
  if(length(N1_)!=1 || !is.numeric(N1_) || !is.finite(N1_) ||
     N1_<0 || N1_!=floor(N1_)) stop("N1_ must be a nonnegative integer case total")
  if(N1_ < sum(nij[,2])) stop("N1_ is smaller than the observed sample case total")

  #-- generating pop table candidates
  J <- nrow(nij)
  
  if(is.null(dim(N_jk)) && !is.list(N_jk)){
    di.N_jk <- rep(1, s)
    N_jk <- matrix(N_jk, ncol=J, nrow=s, byrow=T)
  } else{
    di.N_jk <- N_jk[["di"]]
    N_jk <- N_jk[["Njk"]]
  }
  
  if(!is.matrix(N_jk) || !is.numeric(N_jk) || nrow(N_jk)!=s || ncol(N_jk)!=J ||
     any(!is.finite(N_jk)) || any(N_jk<0) || any(N_jk!=floor(N_jk)))
    stop("N_jk must contain compatible nonnegative integer profile totals")
  if(any(N_jk < matrix(rowSums(nij), nrow=s, ncol=J, byrow=TRUE)) ||
     any(rowSums(N_jk)-N1_ < sum(nij[,1])))
    stop("Population margins cannot contain the observed sample")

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
  
  if(N1_ - sum(nij[,2]) == 0){       # unique case allocation when N1+ = n1+
    N1j.gen <- matrix(nij[,2], nrow=s, ncol=J, byrow=T)
    N0j.gen <- N_jk - N1j.gen
    di.gen <- rep(1, s)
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
  initial.rejected <- sum(!all.constr)
  replacement.candidates <- 0L
  replacement.rejected <- 0L
  accepted.generated <- sum(all.constr)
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
      replacement.candidates <- replacement.candidates + snew
      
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
      max.Bin <- pmin(N_jk.genadd, matrix(N1_ - sum(nij[,2]) + nij[,2], nrow = snew, ncol=J, byrow=TRUE))   # maximum limits for N1j
      constr <- cbind( N1j.genadd >= matrix(rep(nij[,2], snew), nrow=snew, byrow=T),
                       N1j.genadd <= max.Bin,
                       N0j.genadd >= matrix(rep(nij[,1], snew), nrow=snew, byrow=T))
      all.constr <- apply(constr, 1, function(x) all(x == TRUE))
      replacement.rejected <- replacement.rejected + sum(!all.constr)
      accepted.generated <- accepted.generated + sum(all.constr)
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
          rejected_candidates=snew,
          all_rejected_candidates=initial.rejected+replacement.rejected,
          accepted_candidates=accepted.generated,
          total_candidates=s+replacement.candidates,
          rejection_rate=(initial.rejected+replacement.rejected)/
            (s+replacement.candidates)),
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
    rejection.info <- list(replacement_rounds=replacement.rounds,
                           max_consecutive_zero_rounds=max.zero.observed,
                           max_zero_rounds=max.zero.rounds)
    # Keep the historical zero-rejection return structure unchanged.
    if(initial.rejected+replacement.rejected>0L) {
      rejection.info$rejected_candidates_total <- initial.rejected+replacement.rejected
      rejection.info$accepted_candidates <- accepted.generated
      rejection.info$total_candidates <- s+replacement.candidates
      rejection.info$rejection_rate <- (initial.rejected+replacement.rejected)/
        (s+replacement.candidates)
    }
    return(list(N1j = matrix(N1j.gen, nrow=s),
                N_jk = matrix(N_jk.gen, nrow=s),
                di = di.N_jk.gen*di.gen,
                rejection_info=rejection.info))
  }
}

# original R/functions_01.R:817 -- lt
lt <- function(param, x, Ny, Nx, nyx, N1x, log.scale=TRUE, deriv=FALSE){
  # initial values  
  J <- nrow(nyx)          # number of covariates levels
  npar <- length(param)   # number of parameters
  N <- sum(Ny)            # Population size
  
  # consistency checks
  if(!is.numeric(Ny) || !is.numeric(Nx) || !is.numeric(nyx) || !is.numeric(N1x)) 
    stop("Ny, Nx, N1x, and nyx must be numeric!!!")
  if(is.null(dim(Nx)) && is.null(dim(N1x))){
    if(length(Nx) != J || length(N1x) != J) stop("Nx and N1x vectors must be length J!!!")
    Nx <- matrix(Nx, nrow=1, ncol=J, byrow=T)
    N1x <- matrix(N1x, nrow=1, ncol=J, byrow=T)
  } else{
    #    print("Nx and N1x are matrix but with different dimensions, recycling rule applied!!!")
    if(is.null(dim(Nx))){S <- dim(N1x)[1]; Nx <- matrix(rep(Nx, length=S*J), nrow=S, ncol=J, byrow=T)}
    if(is.null(dim(N1x))){S <- dim(Nx)[1]; N1x <- matrix(rep(N1x, length=S*J), nrow=S, ncol=J, byrow=T)}
  }
  
  # initial conditional probabilities logistic model
  p1gx <- p1gx.logis(param=param, x=x) 

  # calculation of lt's
  prod.num <- 0
  # js0 <- seq(1, S*J, by=J)
  for(j in 1:J){
    prod.num <- prod.num + Nx[,j] * log(Nx[,j]/N) + Nx[,j] * log(1 - p1gx[j]) +
      N1x[,j] * log(p1gx[j]) - N1x[,j] * log(1-p1gx[j]) -
      lfactorial(Nx[,j] - N1x[,j] - nyx[j,1]) - lfactorial(N1x[,j] - nyx[j,2]) -
      lfactorial(nyx[j,1]) - lfactorial(nyx[j,2])
    # js <- js0 + (j-1)
    # prod.num <- prod.num + Nx[js] * log(Nx[js]/N) + Nx[js] * log(1 - p1gj[j]) + 
    #     N1x[js] * log(p1gj[j]) - N1x[js] * log(1-p1gj[j]) - 
    #     lfactorial(Nx[js] - N1x[js] - nyx[j,1]) - lfactorial(N1x[js] - nyx[j,2]) - 
    #     lfactorial(nyx[j,1]) - lfactorial(nyx[j,2])
  }
  logLt <- prod.num + lfactorial(N) - lchoose(Ny[2], sum(nyx[,2])) - 
    lchoose(Ny[1], sum(nyx[,1]))           # individual log likelihoods
  Lt <- exp(logLt)                                # individual likelihoods
  
  # to calculate first and second derivatives
  if(deriv!=FALSE){
    # first derivatives
    dLt_dpi <- dLt_dp(p1gx, Nx, N1x, Lt)  # {dLt/dp1j}'s 
    dpi_dtheta <- dp_dtheta(param, x)     # {dp1j/dtheta}'s
    divLt <- dLt_dpi %*% dpi_dtheta       # first derivative of Lt
    divlt <- divLt/Lt
    
    # second derivatives 
    d2Lt_dp <- d2Lt_dpjk(p1gx, Nx, N1x, Lt)                     # 2nd deriv of Li with respect of p1gjk's
    #   dp2_dtheta <- ALLcombsPROD(ALLcombsPROD(dpi_dtheta, 1), 2)  # prod of derivs of pi with respect to theta
    dp2_dtheta <- kronecker(dp_dtheta(param, x), dp_dtheta(param, x))  # prod of derivs of pi with respect to theta
    div2Lt <- (d2Lt_dp %*% dp2_dtheta) + (dLt_dpi %*% d2p_dtheta(param, x))
    
    # output if deriv!=TRUE
    if(log.scale == FALSE) return(list(fn = c(Lt, use.names=FALSE), dfn = divLt, d2fn = div2Lt))   # log.scale = FALSE
    else return(list(fn = c(logLt, use.names=FALSE), dfn = divlt, d2fn = ( div2Lt / Lt ) - ALLcombsPROD(divlt, 2)))   # log.scale =TRUE
  } else{
    # output if deriv==FALSE
    if(log.scale == FALSE) return(list(fn = c(Lt, use.names=FALSE)))   # log.scale = FALSE
    else return(list(fn = c(logLt, use.names=FALSE)))                  # log.scale =TRUE
  }
}

# original R/functions_01.R:897 -- l_hat
l_hat <- function(param, x, Ny, Nx, nyx, Nt1x, wt=1, deriv=FALSE, corrected_var=FALSE){
  if(is.null(dim(Nt1x))) s <- 1 else s <- nrow(Nt1x)    # num. of simulated tabs
  npar <- length(param)                                 # number of parameters
  fn <- lt(param=param, x=x, Ny=Ny, Nx=Nx, nyx=nyx, N1x=Nt1x, 
           log.scale=FALSE, deriv=TRUE)                 # indiv. log-liks
  estL <- mean(fn$fn * wt)                              # est. likelihood
  if(deriv==TRUE || corrected_var==TRUE){
    score <- colMeans(fn$dfn * wt) / estL                 # est. score
    info <- (matrix(score, ncol=1) %*% score) -           # est. obs. information
      matrix(colMeans((fn$d2fn / estL) * wt), nrow=npar, ncol=npar)
    if(corrected_var==TRUE){
      Vhat <- cov(fn$dfn * wt)/(s * estL^2)             # covariance of individual scores
      invInfo <- solve(info)                            # inverse of info matrix
      cvar <- invInfo + invInfo %*% Vhat %*% invInfo    # corrected estimated covar. matrix
      # print("")
      # print(invInfo)
      # print(invInfo %*% Vhat %*% invInfo)
      return(list(fn=log(estL), score=score, info=info, cvar=cvar))
    } else{
      return(list(fn=log(estL), score=score, info=info))
    }
  } else{
    return(list(fn=log(estL)))
  }
}

# original R/functions_01.R:926 -- minusl_hat
minusl_hat <- function(param, x, Ny, Nx, nyx, Nt1x, wt=1){
  fn <- l_hat(param=param, x=x, Ny=Ny, Nx=Nx, nyx=nyx, Nt1x=Nt1x, wt=wt, deriv=TRUE) # est. log-lik
  estL <- -1 * fn$fn                        # estimated likelihood
  attr(estL,"gradient") <- -1 * fn$score    # gradient
  attr(estL,"hessian") <- fn$info           # hessian
  return(estL)
}

# original R/functions_01.R:943 -- dLt_dp
dLt_dp <- function(p1gx, Nx, N1x, Lt){        # new version of dLi_dp
  # p1gx: conditional probabilities, vector of length J; 
  # Nx: matrix with pop X margins in each row;
  # N1x: matrix with pop cases in each row;
  # Li: vector of individual likelihoods.
  
  if(is.null(dim(Nx)) || is.null(dim(N1x))) stop("Nx and N1x must be matrices!!!")
  mpi1s <- matrix(p1gx, nrow=nrow(N1x), ncol=ncol(N1x), byrow=T)                         # p1gj's in matrix form
  # if(is.null(dim(N_j))) N_j <- matrix(N_j, ncol=length(N_j), nrow=nrow(N1j), byrow=T)  # N_j in matrix form
  ( (N1x / mpi1s) - ((Nx - N1x) / (1 - mpi1s)) ) * Lt                                    # matrix with dLi/dpis
}

# original R/functions_01.R:959 -- dp_dtheta
dp_dtheta <- function(param, x){             
  # param: vector of parameters; 
  # x: levels of X covariate.
  X <- cbind(1,x)
  dp_da <- c(dlogis(X %*% param))     # vector dpis/da
  #   cbind(a = dp_da, b = dp_da * x)     # matrix dpis/dtheta
  return(dp_da * X)
}

# original R/functions_01.R:1004 -- d2Lt_dpjk
d2Lt_dpjk <- function(p1gx, Nx, N1x, Lt, ...){     # new version of d2Li_dpjk
  
  if(is.null(dim(Nx)) || is.null(dim(N1x))) stop("Nx and N1x must be matrices!!!")
  d2Lt_dp = NULL
  for(j in 1:length(p1gx)){     # would 'apply' improve it????????????
    d2Lt = ( N1x[,j] / p1gx[j] - (Nx[,j] - N1x[,j]) / (1 - p1gx[j]) ) * dLt_dp(p1gx, Nx, N1x, Lt)
    d2Lt[,j] = ( (N1x[,j] / p1gx[j] - (Nx[,j] - N1x[,j]) / (1 - p1gx[j]))^2 -
                   N1x[,j] / p1gx[j]^2 - (Nx[,j] - N1x[,j]) / (1 - p1gx[j])^2 ) * Lt 
    d2Lt_dp = cbind(d2Lt_dp, d2Lt)
  }
  return(d2Lt_dp)     # result
}

# original R/functions_01.R:1021 -- d2p_dtheta
d2p_dtheta <- function(param, x){             # param: parameters; x: covariate
  X <- cbind(1,x)
  prodallXcol <- ALLcombsPROD(X, 2)   # comb of all X columns 2by2
  d2p_da <- c(dlogis(X %*% param)) * (1 - 2 * c(plogis(X %*% param)))
  return(d2p_da * prodallXcol)
}

# original R/functions_01.R:3113 -- eMLE
eMLE <- function(param, x, Ny, Nx, nyx, Nt1x, s.mult, wt=NULL, ...){

  if(max(s.mult) > nrow(Nt1x)) stop("max(s.mult) must be smaller than or equal to the number of generated tables")
  results <- NULL
  if(is.null(wt)) wt <- rep(1, max(s.mult))
  for(s in s.mult){
    aux <- nlm(minusl_hat, p=param, x=x, Ny=Ny, Nx=Nx, nyx=nyx, Nt1x=Nt1x[1:s,], wt=wt[1:s])#, hessian=TRUE)
    aux2 <- l_hat(param=aux$estimate, x=x, Ny=Ny, Nx=Nx, nyx=nyx, Nt1x=Nt1x[1:s,], wt=wt[1:s], deriv=TRUE, corrected_var=TRUE)
    corrected_se <- sqrt(diag(aux2$cvar))
    # print("")
    # print(sqrt(diag(solve(aux$hessian))))
    # print(sqrt(diag(solve(aux2$info))))
    # print(corrected_se)
    error <- 1.96 * corrected_se
    cover <- (parp >= aux$estimate - error & parp <= aux$estimate + error)
    results <- cbind(results, cbind(Coef = aux$estimate, SE = corrected_se, Cover = cover))
  }
  return(results)
}

# original R/functions_01.R:2522 -- svy2JK
svy2JK <- function(xz, Ni, nijk, Nj, Nk=NULL, k=NULL, ...){ 
#  if(is.null(dim(xz))) stop("calibration for 2way tables under construction...")
  
  # if(is.null(ncol(xz))) stop("'xz' argument must be a column vector or a matrix!!! ")
  results <- NULL
  # Model-matrix path: calibrate on main design columns, optionally also Y.
  if(!is.null(dim(xz)) && ncol(xz) > 2){
    data_svy <- as.data.frame(data.to.units(x=xz, Ny=Ni, nyx=nijk))
    covar <- make.names(colnames(xz))
    colnames(data_svy)[1:ncol(xz)] <- covar
    model_formula <- reformulate(covar, "y")
    formula_X <- reformulate(covar)
    formula_YX <- reformulate(c(covar, "yf"))
    data_svy$yf <- factor(data_svy$y, levels=0:1)
    d_data <- svydesign(id=~1, strata=~yf, weights=~w, data=data_svy)
    vec <- c(sum(Nj), colSums(xz * Nj))
    names(vec) <- colnames(model.matrix(formula_X, data=data_svy))
    calpopYX <- c(vec, yf1=unname(Ni[2]))
    for(ii in 1:3){
      design <- d_data
      if(ii==2) design <- calibrate(design=d_data, formula=formula_X,
                                    population=vec, bounds=c(1e-4,Inf))
      if(ii==3) design <- calibrate(design=d_data, formula=formula_YX,
                                    population=calpopYX, bounds=c(1e-4,Inf))
      wr <- svyglm(model_formula, design=design, family=quasibinomial)
      confint_wr <- confint(wr)
      coverwr <- (parp >= confint_wr[,1] & parp <= confint_wr[,2])
      wr <- cbind(summary(wr)$coefficients[,1:2], Cover=coverwr)
      results <- cbind(results, wr)
    }
    colnames(results) <- rep(c("Coef", "SEu", "Cover"), 3)
    return(results)
  }

  #-- Populational information
  n1_ <- sum(nijk[,2])          # cases sample total, n1+
  n0_ <- sum(nijk[,1])          # controls sample total, n0+

  #-- survey approach
  # cases <- cbind(x=apply(xz, 2, function(xx) rep(xx, nijk[,2])), y=1, w=Ni[2]/n1_)
  # colnames(cases)[1] <- "x"
  # controls <- cbind(x=apply(xz, 2, function(xx) rep(xx, nijk[,1])), y=0, w=Ni[1]/n0_)
  # colnames(controls) <- colnames(cases)
  # data_svy <- data.frame(rbind(cases, controls))
  data_svy <- as.data.frame( data.to.units( x=xz, Ny=Ni, nyx=nijk))
  yf <- factor(data_svy$y)                     # y as a factor
  xf <- factor(data_svy$x)                     # x as a factor
  data_svy <- cbind(data_svy, yf, xf)
  if(!is.null(dim(xz))){
    if(ncol(xz)==2){
      zf <- factor(data_svy$z)                 # z as a factor
      data_svy <- cbind(data_svy, zf)
    }
  }
  d_data <- svydesign(id=~1, strata=~yf, weights=~w, data=data_svy)   # survey object

  if(is.null(dim(xz))){
    try.wr <- try(wr <- svyglm(y ~ x, design = d_data, family=quasibinomial))
    if(any(class(try.wr)=="try-error")){
      wr <- cbind(Coef = rep(NA, 2), SEu = rep(NA, 2), Cover = rep(NA, 2))    
      } else{
      confint_wr <- confint(wr)                                           # confidence interval 95%
      coverwr <- (parp >= confint_wr[,1] & parp <= confint_wr[,2])        # coverage
      wr <- cbind(summary(wr)$coefficients[,1:2], Cover = coverwr)
      }
  } 
  else if(ncol(xz)==2){
    try.wr <- try(wr <- svyglm(y ~ x + z, design = d_data, family=quasibinomial))
    if(any(class(try.wr)=="try-error")){ 
      wr <- cbind(Coef = rep(NA, 3), SEu = rep(NA, 3), Cover = rep(NA, 3))
    } else{
      confint_wr <- confint(wr)                                           # confidence interval 95%
      coverwr <- (parp >= confint_wr[,1] & parp <= confint_wr[,2])        # coverage
      wr <- cbind(summary(wr)$coefficients[,1:2], Cover = coverwr)
    }
  } 
  else stop("Survey methods for tables higher than 3way under construction...")
  results <- cbind(results, wr)

  #-- Calibration 
  if(is.null(dim(xz))) pop_x <- data.frame(xf = unique(xz), Freq=Nj) else pop_x <- data.frame(xf = unique(xz[,"x"]), Freq=Nj)
  pop_y <- data.frame(yf = c(0,1), Freq=Ni)
  if(!is.null(Nk)) pop_z <- data.frame(zf = unique(xz[,"z"]), Freq=Nk)

  if(is.null(dim(xz))){
    # calibration only on X
    vec <- pop_x[,2]
    names(vec) <- paste(colnames(pop_x)[1],pop_x[,1],sep="")
    vec[1] <- sum(vec)
    names(vec)[1] <- "(Intercept)"
    try_calibX <- try( cd_dataX <- calibrate(design = d_data, formula = ~ xf, 
                                             population = vec, bounds=c(1e-4,Inf)))     # calibrating only on X
    
    if(any(class(try_calibX)=="try-error")) cwrX <- cbind(Coef = rep(NA, 2), SEu = rep(NA, 2), Cover = rep(NA, 2))
    else{ try.cwrX <- try(cwrX <- svyglm(y ~ x, design = cd_dataX, family=quasibinomial))      # calibrated weighted reg
      if(any(class(try.cwrX)=="try-error")) cwrX <- cbind(Coef = rep(NA, 2), SEu = rep(NA, 2), Cover = rep(NA, 2))
      else{
        confint_cwrX <- confint(cwrX)                                                             # confidence interval 95%
        covercwrX <- (parp >= confint_cwrX[,1] & parp <= confint_cwrX[,2])                             # coverage
        cwrX <- cbind(summary(cwrX)$coefficients[,1:2], Cover = covercwrX)
      }
    }
    results <- cbind(results, cwrX)
    
    # Calibration on X and Y
    vec2 <- pop_y[,2]
    names(vec2) <- paste(colnames(pop_y)[1],pop_y[,1],sep="")
    vec2[1] <- sum(vec2)
    names(vec2)[1] <- "(Intercept)"
    calpopYX <- c(vec, vec2[-1]) # calibration population
    try_calibYX <- try( cd_dataYX <- calibrate(design = d_data, formula = ~ xf + yf, population = calpopYX, bounds=c(1e-4,Inf)))   # calibrating on both X and Y
    
    if(any(class(try_calibYX)=="try-error")) cwrYX <- cbind(Coef = rep(NA, 2), SEu = rep(NA, 2), Cover = rep(NA, 2))
    else{ try.cwrYX <- try(cwrYX <- svyglm(y ~ x, design = cd_dataYX, family=quasibinomial))  # calibrated weighted reg
      if(any(class(try.cwrYX)=="try-error")) cwrYX <- cbind(Coef = rep(NA, 2), SEu = rep(NA, 2), Cover = rep(NA, 2))
        else{
          confint_cwrYX <- confint(cwrYX)                                                                 # confidence interval 95%
          covercwrYX <- (parp >= confint_cwrYX[,1] & parp <= confint_cwrYX[,2])                             # coverage
          cwrYX <- cbind(summary(cwrYX)$coefficients[,1:2], Cover = covercwrYX)
        }
      }      
    results <- cbind(results, cwrYX)
  }
  else if(ncol(xz)==2){
    # calibration only on X
    vec <- pop_x[,2]
    names(vec) <- paste(colnames(pop_x)[1],pop_x[,1],sep="")
    vec[1] <- sum(vec)
    names(vec)[1] <- "(Intercept)"
    cd_dataX <- calibrate(design = d_data, formula = ~ xf, population = vec, bounds=c(1e-4,Inf))     # calibrating only on X
    
    try.cwrX <- try(cwrX <- svyglm(y ~ x + z, design = cd_dataX, family=quasibinomial))      # calibrated weighted reg
    if(any(class(try.cwrX)=="try-error")) cwrX <- cbind(Coef = rep(NA, 3), SEu = rep(NA, 3), Cover = rep(NA, 3))
    else{
      confint_cwrX <- confint(cwrX)                                                             # confidence interval 95%
      covercwrX <- (parp >= confint_cwrX[,1] & parp <= confint_cwrX[,2])                             # coverage
      cwrX <- cbind(summary(cwrX)$coefficients[,1:2], Cover = covercwrX)
    }
    results <- cbind(results, cwrX)
    
    # Calibration on X and Y
    vec2 <- pop_y[,2]
    names(vec2) <- paste(colnames(pop_y)[1],pop_y[,1],sep="")
    vec2[1] <- sum(vec2)
    names(vec2)[1] <- "(Intercept)"
    calpopYX <- c(vec, vec2[-1]) # calibration population
    cd_dataYX <- calibrate(design = d_data, formula = ~ xf + yf, population = calpopYX, bounds=c(1e-4,Inf))   # calibrating on both X and Y
    
    try.cwrYX <- try(cwrYX <- svyglm(y ~ x + z, design = cd_dataYX, family=quasibinomial))      # calibrated weighted reg
    if(any(class(try.cwrYX)=="try-error")) cwrYX <- cbind(Coef = rep(NA, 2), SEu = rep(NA, 2), Cover = rep(NA, 2))
    else{
      confint_cwrYX <- confint(cwrYX)                                                                 # confidence interval 95%
      covercwrYX <- (parp >= confint_cwrYX[,1] & parp <= confint_cwrYX[,2])                             # coverage
      cwrYX <- cbind(summary(cwrYX)$coefficients[,1:2], Cover = covercwrYX)
    }
    results <- cbind(results, cwrYX)
    
    # Calibration on X, Y and Z
    if(!is.null(Nk)){
      vec3 = pop_z[,2]
      names(vec3) = paste(colnames(pop_z)[1],pop_z[,1],sep="")
      vec3[1] = sum(vec3)
      names(vec3)[1] = "(Intercept)"
      
      calpop <- c(vec, vec2[-1], vec3[-1])
      cd_data <- calibrate(design = d_data, formula = ~ xf + yf + zf, population = calpop)   # on both X and Y
      try.cwrYXZ <- try(cwrYXZ <- svyglm(y ~ x + z, design = cd_data, family=quasibinomial))      # calibrated weighted reg
      if(any(class(try.cwrYXZ)=="try-error")) cwrYXZ <- cbind(Coef = rep(NA, 3), SEu = rep(NA, 3), Cover = rep(NA, 3))
      else{
        confint_cwrYXZ <- confint(cwrYXZ)                                                                 # confidence interval 95%
        covercwrYXZ <- (parp >= confint_cwrYXZ[,1] & parp <= confint_cwrYXZ[,2])                             # coverage
        cwrYXZ <- cbind(summary(cwrYXZ)$coefficients[,1:2], Cover = covercwrYXZ)
      }
      results <- cbind(results, cwrYXZ)
    }
  } 
  else stop("Survey methods for tables higher than 3way under construction...")
  
  # results
  return(results)
}
