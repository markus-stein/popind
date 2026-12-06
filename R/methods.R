paper1.2x2x2.methods <- function() c("cc","eMLE_b","eMLE_m","Wake_b","wMCEM",
  "wMLE_IPF_NxNz","wMLE_Nxz","MCrake_wMLE","svy_XZ",
  "svy_YXZ_joint","svy_YXZ_separate")

pop.gen <- function(JK, Njk=NULL, Pjk=NULL, ni=NULL, prob.real, N1j=NULL, alltabs=FALSE, 
                    machine=c("R","C"), file=FALSE, pop.not.sampled=FALSE, nijk=NULL, 
                    real.pop=NULL){
# J: number of rows; N_j: rows total; ni_: case/control sample size; prob.real: true probabilities
# IS real.pop making the same job as defining N1j???

  #-- Generating pop information if real.pop=NULL
  if(is.null(real.pop)){
    # generating pop margins
    if(is.null(Njk)){
      if(is.null(Pjk)) stop("If N+jk is NULL, Pjk must be given!!!")
      Njk <- c(rmultinom(1, N, Pjk))
    }

    # generating pop table
    if(is.null(N1j)){
        N1jk <- rbinom(JK, Njk, prob.real)
    }
    N0jk <- Njk - N1jk
    real <- cbind(N0=N0jk, N1=N1jk)
  } else{
    N0jk <- real.pop[,1]
    N1jk <- real.pop[,2]
    Njk <- N0jk + N1jk
    real <- real.pop
  }

  #-- Generating case-control data if nijk=NULL
  if(is.null(nijk)){
    pop.cases <- rep(1:JK, N1jk)
    n1jk <- 0
    if(ni[2] > length(pop.cases)){
      print("Total pop cases smaller than sample size, using whole population of cases!!!")
      n1jk <- table(factor(pop.cases, levels=1:JK))
    }else{
        n1jk <- table(factor(sample(pop.cases, ni[2], replace = FALSE), levels=1:JK))
    }
    n1 <- sum(n1jk)                 # sample total cases, n1+

    pop.controls <- rep(1:JK,N0jk)
    n0jk <- 0
    if(ni[1] > length(pop.controls)){
      print("Number pop controls smaller than sample size, using whole population of controls!!!")
      n0jk <- table(factor(pop.controls, levels=1:JK))
    }else{
        n0jk <- table(factor(sample(pop.controls, ni[1], replace = FALSE), levels=1:JK))
    }
    n0 <- sum(n0jk)               # sample total controls, n0+
  } else{
    n1jk <- nijk[,2]
    n1 <- sum(n1jk)
    n0jk <- nijk[,1]
    n0 <- sum(n0jk)
    
    # if case/control sample totals from 'nijk' differ from 'ni' vector 
    if(ni[1] != n0 && ni[2] != n1){
      
      # checking for cases
      if(n1 > ni[2]){
        warning("Number of sample cases in 'nijk' bigger than in 'ni' vector, using whole cases in 'nijk'!!!")
      } else{
        warning("Number of sample cases in 'nijk' smaller than in 'ni' vector, sampling additional cases to 'nijk'!!!")
        n1jk <- n1jk + table(factor(sample(rep(1:JK, N1jk - n1jk), ni[2] - n1, replace = FALSE), levels=1:JK))
        n1 <- sum(n1jk)
      }

      # checking for controls
      if(n0 > ni[1]){
        warning("Number of sample controls in 'nijk' bigger than in 'ni' vector, using whole controls in 'nijk'!!!")
      } else{
        warning("Number of sample controls in 'nijk' smaller than in 'ni' vector, sampling additional controls to 'nijk'!!!")
        n0jk <- n0jk + table(factor(sample(rep(1:JK, N1jk - n1jk), ni[1] - n0, replace = FALSE), levels=1:JK))
        n0 <- sum(n0jk)
      }
    }

  }

  #-- setting the correct observed pop information if pop.not.sample=TRUE
  if(pop.not.sampled==TRUE){
    N0jk <- N0jk - n0jk
    N1jk <- N1jk - n1jk
    Njk <- N0jk + N1jk
    n0jkOriginal <- n0jk 
    n1jkOriginal <- n1jk
    n0jk <- n1jk <- rep(0,JK)
    n1 <- 0
  }

  nrange <- sum(N1jk) - n1 + 1
  ncomb <- nrange^(JK-1)
  if(JK<=2){
    nrowout <- nrange
  } else{
    nrowout <- sum(choose((JK-2):(JK+nrange-3),0:(nrange-1)))
  }
  
  if(alltabs==TRUE){
    
    # maximum limits for N1jk
    max.Bin <- pmin(Njk, sum(N1jk) - n1 + n1jk)
    
    if(JK==2){
      seq1 <- seq(n1jk[2],max.Bin[2])
      all.tab <- cbind(sum(N1jk) - seq1, seq1)
    }else{
      
      # all tables
      if (machine == "R") {
        seqs = vecseq(n1jk, max.Bin, concat=FALSE)
        aux = all2xJ(seqs[-JK], sum(N1jk))
        constr <- cbind( aux >= matrix(rep(n1jk, nrow(aux)), nrow=nrow(aux), byrow=T),
                         aux <= matrix(rep(max.Bin, nrow(aux)), nrow=nrow(aux), byrow=T),
                         Njk - aux >= matrix(rep(n0jk, nrow(aux)), nrow=nrow(aux), byrow=T),
                         !is.na(aux) )
        all.constr <- apply(constr, 1, function(x) all(x == TRUE))
        # all possible tables  
        all.tab <- as.matrix(aux[all.constr, ])
      }
      if (machine == "C"){
        if(file){
          all2xJCfile(nij = cbind(n0jk, n1jk), N1_ = sum(N1jk), N_j = Njk, realS = nrowout)
          all.tab <- as.big.matrix(10,10,type="integer")   #???????????????????
        }
        else all.tab <- all2xJC(nij = cbind(n0jk, n1jk), N1_ = sum(N1jk), N_j = Njk, realS = nrowout)
        #       else all.tab <- as.big.matrix(all2xJC(nij = cbind(n0j, n1j), N1_ = sum(N1j), N_j = N_j, nrowout))
      }
      if(nrow(all.tab) != nrowout){
        print(cbind(n0jk,n1jk))
        print(real)
        print(nrow(all.tab))
        print(nrowout)
        print(all.tab[(nrow(all.tab)-20):nrow(all.tab),])
        print("check #R*, may be row margins are limiting!!!") #stop("check #R*") 
      }
      
    }
  }
  gc()
#   else return(list(dataset = dataset, real.N_j = N_j, real.Nij = real))
  if(alltabs==TRUE){
    if(pop.not.sampled==TRUE){
      return(list(Ni =  c(sum(N0jk),sum(N1jk)), nijk=cbind(n0jkOriginal,n1jkOriginal), real.pop = real, all.tab = all.tab, ntabs=nrow(all.tab)))
    }
    return(list(Ni = c(sum(N0jk),sum(N1jk)), nijk=cbind(n0jk,n1jk), real.pop = real, all.tab = all.tab, ntabs=nrow(all.tab)))
  }
  else{
    if(pop.not.sampled==TRUE){
      return(list(Ni =  c(sum(N0jk),sum(N1jk)), nijk=cbind(n0jkOriginal,n1jkOriginal), real.N_j = Njk, real.pop = real, ntabs=nrowout))
    }
    return(list(Ni = c(sum(N0jk),sum(N1jk)), nijk=cbind(n0jk,n1jk), real.N_j = Njk, real.pop = real, ntabs=nrowout))
  }
}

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

`cor2cov` <- function(cor.mat, sd, discrepancy=1e-5){
    if(dim(cor.mat)[1]!=dim(cor.mat)[2]) stop("'cor.mat' should be a square matrix")
    
    n<-sqrt(length(cor.mat))
    if(n!=length(sd)) stop("The length of 'sd' should be the same as the number of rows of 'cor.mat'")
    
    if(length(sd[sd>0])!= n) stop("The elements in 'sd' should all be non-negative")
    
    if(isSymmetric(cor.mat)) IS.symmetric <- TRUE 
    else IS.symmetric <- FALSE
    p <- dim(cor.mat)[1]
    q <- p*(p-1)/2
    if (isTRUE(all.equal(cor.mat[lower.tri(cor.mat)], rep(0,q))) || isTRUE(all.equal(cor.mat[upper.tri(cor.mat)], rep(0,q)))) 
      IS.triangular <- TRUE
    else IS.triangular <- FALSE
    if(!IS.symmetric & !IS.triangular)	stop("The object 'cor.mat' should be either a symmetric or a triangular matrix")
    
    cov.mat <- diag(sd)  %*% cor.mat  %*% diag(sd)
    colnames(cov.mat) <- rownames(cov.mat)<- colnames(cor.mat)
    return(cov.mat)
  }

MCEM2way_cc <- function(param, x, Ny, Nx=NULL, N1x=NULL, wt=NULL, nyx, s=1, tol=1.0e-4, 
                        maxiter=1000, distr="binomial", IS=TRUE, GT=FALSE, ...){
  # obscol, obsrow: vectors of observed row and column margins;
  # tol: tolerance for fitted values
  # maxiter: maximum of iterations

  # checking inputs
  if(is.null(Nx)) stop("to allow for by-column 'multinomial' population generation!!!")

  # initial values
  iter <- 0 #; rowcheck <- 1; colcheck <- 1;
  checkparam <- 1
  param_new <- param_hist <- param
  if(IS && !GT){
    n.tables <- if(is.null(dim(N1x))) 1L else nrow(N1x)
    if(is.null(N1x) || length(wt)!=n.tables || !length(wt) ||
       any(!is.finite(wt) | wt<0) || !any(wt>0))
      stop("MCEM requires one valid inverse-proposal weight per retained table")
    log.proposal.weights <- log(wt)
  }
  
  if(GT){
    auxEM2 <- nlm( minus.ell.EM, p=param_new, x=x, Nx=Nx, N1x=N1x, wt=wt, 
                   GT=TRUE, hessian=TRUE)
  } else {
    while(iter < maxiter && checkparam > tol){
      
      if(IS){
        # The fixed draws come from the proposal, so weight by L_t / q_t.
        ellt <- lt(param=param_new, x=x, Ny=Ny, Nx=Nx, nyx=nyx,
                   N1x=N1x, log.scale=TRUE)$fn
        log.weights <- log.proposal.weights + ellt
        if(anyNA(log.weights) || any(log.weights==Inf) ||
           !any(is.finite(log.weights)))
          stop("MCEM E-step has invalid log weights or no positive likelihood mass")
        weights <- exp(log.weights - max(log.weights))
        weights <- weights / sum(weights)
        
        # step 2: maximisation
        auxEM2 <- nlm(minus.ell.EM, p=param_new, x=x, Nx=Nx, N1x=N1x, wt=weights,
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
    
  }  
  
  if(IS | GT){
    return(c(auxEM2, list(number.iterations=iter, tolerance=checkparam)))    
  } else{
    return(c(auxEM2, N1x_gen, list(number.iterations=iter, tolerance=checkparam)))
  }
}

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
    Nx <- matrix(Nx, nrow=1, ncol=J, byrow=TRUE)
    N1x <- matrix(N1x, nrow=1, ncol=J, byrow=TRUE)
  } else{
    if(is.null(dim(Nx))){S <- dim(N1x)[1]; Nx <- matrix(rep(Nx, length=S*J), nrow=S, ncol=J, byrow=TRUE)}
    if(is.null(dim(N1x))){S <- dim(Nx)[1]; N1x <- matrix(rep(N1x, length=S*J), nrow=S, ncol=J, byrow=TRUE)}
  }
  
  # initial conditional probabilities
  p1gx <- p1gx.logis(param=param, x=x) 

  # # a slower attempt to calculate likelihood without a 'for' looping
    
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

  # colnames(data_units)[1:J] <- paste0("x", colnames(x))
  # data_units$y <- factor(data_units$y, levels=y)
  # data_svy$x <- factor(data_svy$x, levels=x) ???
  if(is.null(dim(x)) || dim_colx == 1) colnames(data_units)[1] <- "x"
  rownames(data_units) <- 1:nrow(data_units)
  return(data_units)
}

p1gx.logis <- function(param, x, intercept=TRUE){
  if(intercept) addpar <- c(cbind(1,x) %*% param) else addpar <- c(x %*% param)
  epar <- exp(addpar)
  p1gx <- epar/(1+epar)
  p1gx[epar==Inf] <- 1
  return(p1gx)
}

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

ALLcombsPROD <- function(matriz, MARGIN){    # computes FUN of all rows/columns cobinations 2by2
  if(is.null(dim(matriz))) stop("matriz must be a matrix!!!")
  if(MARGIN!=1 && MARGIN!=2) stop("MARGING=1 for rows and MARGIN=2 for columns!!!")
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
}

cc2JK <- function(parp, x, Ni, nijk, K=NULL, ...){
  
  if(is.null(dim(Ni))){
    
    #-- estimating parameters via GLM
    r1 <- glm(nijk[,2:1] ~ x, family=binomial)   # ??????????????????> Is it correct <????????????
    param <- r1$coefficients                   # vector (alpha, beta)
    param[1] <- param[1] - log(Ni[1]/Ni[2])    # correction applying an offset variable
    cc.se <-  sqrt(diag(summary(r1)$cov.scaled))      # Standard error GLM
    cc.error <- 1.96 * cc.se
    cc.cover <- (parp >= param - cc.error & parp <= param + cc.error)
    
  } else if(is.matrix(Ni)){
    
    # K sets of 2way tables
    nijk_glm <- do.call(rbind, nijk)
    dataset_cc <- data.frame(cases=nijk_glm[,2], controls = nijk_glm[,1], group=as.factor(rep(1:K, rep(nrow(nijk[[1]]),K))), x=x)
    cc <- glm(cbind(cases, controls) ~ . - cases - controls, data=dataset_cc, family=binomial)
    cc.coef <- coef(cc)
    param <- c((cc.coef[1] + c(0,cc.coef[2:K])) - log(Ni[,1]/Ni[,2]), cc.coef[(K+1):length(parp)])
    cc.var <- diag(summary(cc)$cov.scaled)
    cc.covintr <- summary(cc)$cov.scaled[,1]
    cc.se <- sqrt(c((cc.var[1] + c(0, cc.var[2:K])) - 2 * c(0,cc.covintr[2:K]),cc.var[(K+1):length(parp)]))
    cc.error <- 1.96 * cc.se
    cc.cover <- (parp >= param - cc.error & parp <= param + cc.error)
  }  
  else{     
    
    # 3way tables  
    stop("under construction...")    
    
  }
  return(cbind(Coef = param, SE = cc.se, Cover = cc.cover))
}

ATRUE2JK <- function(param, x, Ni, nijk, Nj, Nk=NULL, K=NULL, apprx="binom", ...){
  if(is.list(Nj)) stop("Nxz as a list... under construction...")
  if(!(apprx %in% c("binom", "norm", "pois", NA))){stop("approx must be either 'binom', 'norm', or 'pois'")}
  paramxz <- NULL
  
  if(is.null(K)){
    nj <- rowSums(nijk)
    ni <- colSums(nijk)
    
    #-- (X,Z) margin given - 2way tables
    # X margin
    if(is.null(dim(Nj))){
      N_jk <- Nj - nj #matrix(Nj, ncol=ncol(alltabs), nrow=nrow(alltabs), byrow=T)
    } else{
      N_jk <- Nj - matrix(nj, nrow=nrow(Nj), ncol=ncol(Nj), byrow=TRUE)
    }
    Ni <- Ni - ni
    
  } else if(length(K)==1 && is.matrix(Ni)){
    #-- K sets of 2way tables
    if(!is.null(nrow(Ni)) && nrow(Ni)!=K) stop("K does not match the number of rows in Ni!!!")
    N_jk <- list()
    for(k in 1:K){
      nj <- rowSums(nijk[[k]])
      ni <- colSums(nijk[[k]])
      
      if(is.null(dim(Nj))){
        N_jk[[k]] <- Nj - nj#matrix(Nj, ncol=ncol(alltabs), nrow=nrow(alltabs), byrow=T)
      } else{
        N_jk[[k]] <- Nj[k,] - nj
      }
      Ni[k,] <- Ni[k,] - ni
    }
  } else if(length(K)>1){
    #-- 2 x J table with coarsened X margin
    if(length(Ni)!=2) stop("Ni must be of length 2!!!")
    if(is.null(dim(x))) stop("under construction...")
    ni <- colSums(nijk)
    nxz <- rowSums(nijk)
    nyx <- aggregate(nijk,list(x[,1]),sum)[,-1]
    nx <- rowSums(nyx)
    nyz <- aggregate(nijk,list(x[,2]),sum)[,-1]
    nz <- rowSums(nyz)
    Ni <- Ni - ni
    nx0 <- nxz[x[,2]==0]
    nx1 <- nxz[x[,2]==1]
    if(!is.null(Nk)){
      paramxz <- coef(glm(cbind(nx1,nx0) ~ 1, family=binomial))
      N_jk <- list(Nx = Nj - nx, Nz = Nk - nz)
    } else{
      paramxz <- coef(glm(cbind(nx1,nx0) ~ unique(xz[,1]), family=binomial))
      N_jk <- Nj - nx
    }
  } else{
    #-- 3way tables
    stop("3way under construction...")    
  }
  
  #-- approximated TRUE log likelihood maximization
  atrue <- nlm(maxAlikNEW, param, x, Ni, nij=nijk, Njk=N_jk, K=K, apprx=apprx, paramxz=paramxz, hessian=TRUE)#, print.level=2)
  npar <- ncol(cbind(1,x))                  # number of parameters of interest
  se <- sqrt(diag(solve(atrue$hessian[1:npar,1:npar])))
  error <- 1.96 * se
  cover <- (parp >= atrue$estimate[1:npar] - error & parp <= atrue$estimate[1:npar] + error)
  return(cbind(Coef = atrue$estimate[1:npar], SEu = se, Cover = cover))
}

minuslw <- function(param, x, Ny, Nx=NULL, nyx, data_svy, deriv=FALSE, calib=FALSE, ...){
  fn <- lw(param=param, x=x, Ny=Ny, Nx=Nx, nyx=nyx, data_svy=data_svy, deriv=deriv, calib=calib)   # individual likelihoods
  negfn <- -1 * fn$fn
  if(deriv!=FALSE){
    attr(negfn, "gradient") <- -1 * fn$dfn        # gradient
    # attr(negfn, "hessian") <- -1 * fn$d2fn        # hessian
  }
  negfn
}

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

  # } else{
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

  ## summation over X levels
  I0x <- I1x <- Ix <- matrix(rep(0, J), nrow=n, ncol=J)
  
  Ix <- vec.to.binmatrix( vec_covar, label_covar)
  ellw <- 0
  for(j in 1:J){
    I1x[,j] <- (data_svy[,"y"] == 1) * Ix[,j]  # (data_svy[,j])
    I0x[,j] <- (data_svy[,"y"] == 0) * Ix[,j]  # (data_svy[,j])
    N1xest[,j] <- sum( I1x[,j] * data_svy[,"w"] * data_svy[,"R"])
    N0xest[,j] <- sum( I0x[,j] * data_svy[,"w"] * data_svy[,"R"])
    Nxest[,j] <- N1xest[,j] + N0xest[,j]
    if(is.null(Nx)) ellw <- ellw + N1xest[,j] * log(p1gx[j]) + N0xest[,j] * log(1 - p1gx[j]) + Nxest[,j] * log(Nxest[,j]/N)
    else ellw <- ellw + N1xest[,j] * log(p1gx[j]) + (Nx[,j] - N1xest[,j]) * log(1 - p1gx[j]) + Nx[,j] * log(Nx[,j]/N)
  }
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

data.to.counts <- function(y=c(0,1), x=NULL, Ny, Nx=NULL, Nyx=NULL, nyx, R=1){
  
  ## initial checks 
  # to bring checks from function above!!!
  if(!is.null(Nx)) stop("Design weights do not use X margin, only case-control built in already!!!")
  if(R != 0 && R != 1) stop("'R' must be 0 or 1!!!")
  if(R == 0 && is.null(Nyx)) stop("If 'R=0' then 'Nyx' must be given!!!")
  
  ## data in svy format
  ny <- colSums(nyx)   
  
  ### cases
  wu1 <- Ny[2]/ny[2]
  if(R == 1) counts1 <- nyx[,2]
    else counts1 <- Nyx[,2] - nyx[,2]
  cases <- cbind(x=x, y=y[2], counts=counts1, w=wu1, #wuv1=wu1 * (Ny[2]-1)/(ny[2]-1), 
                      R=R)
    # else 
      
  ### controls
  wu0 <- Ny[1]/ny[1]
  if(R == 1) counts0 <- nyx[,1]
    else counts0 <- Nyx[,1] - nyx[,1]
  controls <- cbind(x=x, y=y[1], counts=counts0, w=wu0, #wuv=wu0 * (Ny[1]-1)/(ny[1]-1), 
                         R=R)

  ## cases and controls together
  data_svy <- data.frame( rbind(cases, controls))
  data_svy$y <- factor(data_svy$y, levels=y)
  if(is.vector(x)) data_svy$x <- factor(data_svy$x, levels=x)
  rownames(data_svy) <- 1:nrow(data_svy)
  
  return(data_svy)
}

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

eMLE <- function(param, x, Ny, Nx, nyx, Nt1x, s.mult, wt=NULL, ...){

  if(max(s.mult) > nrow(Nt1x)) stop("max(s.mult) must be smaller than or equal to the number of generated tables")
  results <- NULL
  if(is.null(wt)) wt <- rep(1, max(s.mult))
  for(s in s.mult){
    aux <- nlm(minusl_hat, p=param, x=x, Ny=Ny, Nx=Nx, nyx=nyx, Nt1x=Nt1x[1:s,], wt=wt[1:s])#, hessian=TRUE)
    aux2 <- l_hat(param=aux$estimate, x=x, Ny=Ny, Nx=Nx, nyx=nyx, Nt1x=Nt1x[1:s,], wt=wt[1:s], deriv=TRUE, corrected_var=TRUE)
    corrected_se <- sqrt(diag(aux2$cvar))
    error <- 1.96 * corrected_se
    cover <- (parp >= aux$estimate - error & parp <= aux$estimate + error)
    results <- cbind(results, cbind(Coef = aux$estimate, SE = corrected_se, Cover = cover))
  }
  return(results)
}

svy2JK <- function(xz, Ni, nijk, Nj, Nk=NULL, k=NULL, ...){ 
  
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
  # colnames(cases)[1] <- "x"
  # colnames(controls) <- colnames(cases)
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

ipf_2way <- function(init_tab=NULL, obscol, obsrow=NULL, tol=1.0e-4, maxiter=20){
  # init_tab: matrix with initial table
  # obscol, obsrow: vectors of observed row and column margins;
  # tol: tolerance for fitted values
  # maxiter: maximum of iterations
  
  # checking inputs
  if(!is.null(obsrow) && (sum(obscol) != sum(obsrow))) stop("Sum of margins must be equal!!!")
  if(any(c(obscol,obsrow)==0)) stop("Observed margins can not contain zeros!!!")
  
  # initial values
  iter <- 0; rowcheck <- 1; colcheck <- 1; checksum <- 1
  if(is.null(init_tab) || any(colSums(init_tab)==0) || any(rowSums(init_tab)==0))   # checking if initial table is given and for zero entries!!!
    init_tab <- matrix(1, nrow=length(obsrow), ncol=length(obscol))
  fit_tab <- init_tab
  
  while(iter < maxiter && checksum > tol){
    
    # step 1: X margin
    colcalib <- obscol/colSums(fit_tab)
    fit_tab <- sweep(fit_tab, 2, colcalib, FUN='*')
    
    # step 2: Z margin
    if(is.null(obsrow)) obsrow <- rowSums(fit_tab)
    rowcalib <- obsrow/rowSums(fit_tab)
    fit_tab <- sweep(fit_tab, 1, rowcalib, FUN='*')
    
    colcheck <- sum(abs(1-colcalib))
    rowcheck <- sum(abs(1-rowcalib))
    checksum <- max(colcheck, rowcheck)
    iter <- iter + 1
    
    if(iter==maxiter){
      print("IPF: Maximum of iterations reached!!!")      
      return(list(fitted.table=fit_tab, number.iterations=iter, tolerance=checksum))
    }
    
  }
  return(list(fitted.table=fit_tab, number.iterations=iter, tolerance=checksum))
}

minus.ell.EM <- function(param, x, Nx=NULL, N1x=NULL, wt=1, deriv=FALSE, ...){
  fn <- ell.EM(param=param, x=x, Nx=Nx, N1x=N1x, wt=wt, deriv=deriv, ...)   # individual likelihoods
  negfn <- -1 * fn$fn
  if(deriv!=FALSE){
    attr(negfn, "gradient") <- -1 * fn$dfn        # gradient    
    # attr(negfn, "hessian") <- -1 * fn$d2fn        # hessian    
  }
  return(negfn)
}

dell.dp <- function(p1gx, Nx, N1x){        # new version of dLi_dp
  # p1gx: conditional probabilities, vector of length J;
  # Nx: matrix with pop X margins in each row;
  # N1x: matrix with pop cases in each row;

  if(is.null(dim(Nx)) || is.null(dim(N1x))) stop("Nx and N1x must be matrices!!!")
  mpi1s <- matrix( p1gx, nrow=nrow(N1x), ncol=ncol(N1x), byrow=TRUE) # p1gj's in matrix form
  return( (N1x / mpi1s) - ((Nx - N1x) / (1 - mpi1s)) )            # matrix with dLi/dpis
}

dp_dtheta <- function(param, x){             
  # param: vector of parameters; 
  # x: levels of X covariate.
  X <- cbind(1,x)
  dp_da <- c(dlogis(X %*% param))     # vector dpis/da
  #   cbind(a = dp_da, b = dp_da * x)     # matrix dpis/dtheta
  return(dp_da * X)
}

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

d2p_dtheta <- function(param, x){             # param: parameters; x: covariate
  X <- cbind(1,x)
  prodallXcol <- ALLcombsPROD(X, 2)   # comb of all X columns 2by2
  d2p_da <- c(dlogis(X %*% param)) * (1 - 2 * c(plogis(X %*% param)))
  return(d2p_da * prodallXcol)
}

maxAlikNEW <- function(param, x, Ni, nijk, Njk, K, apprx, paramxz, ...){
  if(is.matrix(Ni)){
    # K sets of 2xJ tables
    K <- nrow(Ni)
    f <- AloglikNEW.setK(param, x, Ni, nijk, Njk, K=K, apprx, paramxz, ...)
  } else{
    # 2xJ tables
    f <- AloglikNEW(param, x, Ni, nijk, Njk, apprx, paramxz, ...)
  }
  lik <- -f$logL
  return(lik)
}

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

derivs <- function(param, x, Ni, nijk, Njk, N1jk, di=NULL, score=NULL, info=NULL, ...){
  #------------------------------------------------------------
  # par.L: logistic parameters
  # data.L: generated data
  
  # data info
  pis <- c(plogis(cbind(1,x) %*% param))  # conditional probabilities
  npar <- length(param)                   # num of parameters
  s <- nrow(N1jk)                         # num of tables
  logL <- loglik(param, x, Ni, nijk, Njk, N1jk, di=di, Li=TRUE) # likelihood values
  Liwi <- logL$Li * logL$wi               # weighted individual likelihood
  sumLiwi <- sum(logL$Li * logL$wi)       # weigthed sum of individual likelihoods
  
  # first derivatives and score function
  dLi_dpi <- dLi_dp(p1gj=pis, N_j=Njk, N1j=N1jk, Li=logL$Li) 
  dpi_dtheta <- dp_dtheta(param, x)                          
  divLi <- dLi_dpi %*% dpi_dtheta         # first derivatives of Li's
  #  # approximated score
  #                       loglik(param-hi*ei, x, Ni, nijk, Njk, N1jk, di=di, ...)$logL)/(2*hi)
  if(is.null(score)) score <- colSums(divLi * logL$wi) / sumLiwi
  
  # second derivatives and observed information
  d2Li_dp <- d2Li_dpjk(pis, Njk, N1jk, logL$Li) # 2nd deriv of Li with respect of p1gjk's   
  dp_dtheta <- ALLcombsPROD(dpi_dtheta, 1)      
  dp_dtheta <- ALLcombsPROD(dp_dtheta, 2)       # prod of derivs of pi with respect to theta
  div2Li <- (d2Li_dp %*% dp_dtheta) + (dLi_dpi %*% d2p_dtheta(param, x))
  d2 <- colSums(div2Li * logL$wi)               # 2nd deriv of Li with respect to theta
  deriv2 <- matrix(d2, ncol=npar, nrow=npar)    # second derivative of loglik
  if(is.null(info)) info <- ( matrix(score, ncol=1) %*% score ) - ( deriv2 / sumLiwi )  # info matrix
  #   # approximated information
  #                        scorefn(param-hi*ei, x, Ni, nijk, Njk, N1jk, di=di, ...))/(2*hi)
  
  ## corrected covariance
  inv_info <- solve(info)                     # inverse of obs information
  divLiwi <- divLi * logL$wi                  # weighted first derivatives of Li
  dist <- divLiwi - matrix(Liwi) %*% score
  sumdist <- rowSums(apply(dist, 1, function(x) matrix(x) %*% x))   # covariance of the score function
  covuhat <- matrix(sumdist, ncol=npar, nrow=npar) / ( (s-1) * s * (mean(Liwi)^2) )
  covcorr <- inv_info + inv_info %*% covuhat %*% inv_info
  
  return(list(score=score, info=info, covar=covcorr))
}

minusl_hat <- function(param, x, Ny, Nx, nyx, Nt1x, wt=1){
  fn <- l_hat(param=param, x=x, Ny=Ny, Nx=Nx, nyx=nyx, Nt1x=Nt1x, wt=wt, deriv=TRUE) # est. log-lik
  estL <- -1 * fn$fn                        # estimated likelihood
  attr(estL,"gradient") <- -1 * fn$score    # gradient
  attr(estL,"hessian") <- fn$info           # hessian
  return(estL)
}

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
      return(list(fn=log(estL), score=score, info=info, cvar=cvar))
    } else{
      return(list(fn=log(estL), score=score, info=info))
    }
  } else{
    return(list(fn=log(estL)))
  }
}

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
  #     matrix(colMeans((fn$d2fn / estL) * wt), nrow=npar, ncol=npar)
  #   } else{
    
        # ### or... from the psimulation file
    #               deriv=TRUE, hessian=TRUE)
    # # wt=1/N1x_gen_ISb$di, deriv=TRUE, hessian=TRUE)
    # 
    # 
    #                                                          ncol=ncol(full))
    
      return(list(fn=ell, dfn=score))#, info=info))
  } else{
    return(list(fn=ell))
  }
}

AloglikNEW.setK <- function(param, x, Ni, nij, Nj, K, apprx){
  if(is.matrix(Nj)) stop("under construction...")
  logL <- 0
  for(k in 1:K){
    # probabilities
    addpar <- c(cbind(1,x) %*% c(param[k], param[(K+1):length(param)]))
    epar <- exp(addpar)
    p1gj <- epar/(1+epar)         # cond probs
    p1gj[epar==Inf] <- 1
    p1 <- sum((Nj[[k]]/sum(Nj[[k]])) * p1gj)  # pop cases probability

    nj <- rowSums(nij[[k]])
    # Likelihood function
    logL <- logL + dbinom(Ni[k,2], sum(Ni[k,]), p1, log=TRUE) + sum(dbinom(nij[[k]][,2], nj, p1gj, log=TRUE))
  }
  
  # output
  return(list(logL = logL))
}

AloglikNEW <- function(param, x, Ni, nij, Nj, apprx, paramxz, ...){
  #------------------------------------------------------------------------------
  # param = (beta0, beta1, {pjk}): logistic and X margin params
  # x
  
  X <- cbind(1,x)
  if(length(param) < ncol(X)) stop("length param must be greater than or equal to ncol X!!!")
  N <- sum(Ni)             # Pop. total
  nj <- rowSums(nij)       # subsamp. row total
  
  # probabilities
  addpar <- c(X %*% param[1:ncol(X)])
  epar <- exp(addpar)
  p1gj <- epar/(1+epar)    # cond cases probs
  p1gj[epar==Inf] <- 1
  param <- c(param, paramxz)
  if(length(param) == 4){
    Nk <- Nj[["Nz"]]
    Nj <- Nj[["Nx"]]    
    epar2 <- exp(param[4])
    pk1gj0 <- epar2/(1+epar2)
    pk1gj0[epar2==Inf] <- 1
    pkgj0 <- c(1-pk1gj0, pk1gj0)
    Nj0z <- Nj[1] * pkgj0
    N_xz <- c(cbind(Nj0z, Nk-Nj0z))
  } else if(length(param) == 5){
    Nk <- NULL
    xonly <- cbind(1, unique(x[,1]))
    addpar2 <- c(xonly %*% param[4:5])
    epar2 <- exp(addpar2)
    pk1gj <- epar2/(1+epar2)
    pk1gj[epar2==Inf] <- 1
    Njk1 <- pk1gj * Nj
    N_xz <- c(rbind(Nj - Njk1, Njk1))
  }
  
  # likelihood function calculation
  if(is.null(dim(Nj))){
    
    if(length(Nj) < length(nj)){
      mu <- sum(N_xz * p1gj)        # expected value of N1+
      p1 <- mu/N                    # pop cases probability
      if(apprx=="binom"){
        approxs <- dbinom(Ni[2], N, p1, log=TRUE)
      } else if(apprx=="norm"){
        v <- sum(Nj * p1gj * (1-p1gj))
        approxs <- dnorm(Ni[2], mu, v)      
      } else if(apprx=="pois"){
        approxs <- dpois(Ni[2], mu)
      }
      N_xz[N_xz<0] <- 0
      
      logL <- approxs +                                   # aggregate likelihood 
        sum(dbinom(nij[,2], nj, p1gj, log=TRUE)) +        # individual likelihood
        dmultinom(x=nj, prob=N_xz/N, log=TRUE) #+         # sampled covariate margin
      #         dmultinom(x=N_xz, prob=N_xz/N, log=TRUE) #- 
      #         dhyper(x=sum(nij[,2]), m=Ni[2]+sum(nij[,2]), n=Ni[1]+sum(nij[,1]), k=sum(nij), log=TRUE)
      
    } else{
      mu <- sum(Nj * p1gj)          # expected value of N1+
      p1 <- mu/N                    # pop cases probability
      if(apprx=="binom"){
        approxs <- dbinom(Ni[2], N, p1, log=TRUE)
      } else if(apprx=="norm"){
        v <- sum(Nj * p1gj * (1-p1gj))
        approxs <- dnorm(Ni[2], mu, v)      
      } else if(apprx=="pois"){
        approxs <- dpois(Ni[2], mu)
      }
      logL <- approxs +                                   # aggregate likelihood 
        sum(dbinom(nij[,2], nj, p1gj, log=TRUE)) +  # individual likelihood
        dmultinom(x=Nj, prob=Nj/N, log=TRUE) +
        dmultinom(x=nj, prob=Nj/N, log=TRUE) - 
        dhyper(x=sum(nij[,2]), m=Ni[2]+sum(nij[,2]), n=Ni[1]+sum(nij[,1]), k=sum(nij), log=TRUE)
    }
  } else{
    stop("matrix Nxz... under construction...")
    approxs <- 0
    for(j in 1:ncol(Nj)){
      mu <- sum(Nj[,j] * p1gj[j])   # expected value of N1+
      p1 <- mu/N                    # pop cases probability
      if(apprx=="binom"){
        approxs <- approxs + dbinom(Ni[2], N, p1, log=TRUE)
      } else if(apprx=="norm"){
        v <- sum(Nj * p1gj * (1-p1gj))
        approxs <- approxs + dnorm(Ni[2], mu, v)      
      } else if(apprx=="pois"){
        approxs <- approxs + dpois(Ni[2], mu)
      }
      
    }
    logL <- log(sum(exp( dmultinomial(x=Nj, prob=Nj/N, log=TRUE) + 
                           dmultinomial(x=nj, prob=Nj/N, log=TRUE) +
                           approxs ))) +
      sum(dbinom(nij[,2], nj, p1gj, log=TRUE)) - 
      dhyper(x=sum(nij[,2]), m=Ni[2]+sum(nij[,2]), n=Ni[1]+sum(nij[,1]), k=sum(nij), log=TRUE)
  }
  # output
  return(list(logL = logL))
}

loglik <- function(param, x, Ni, nijk, Njk, N1jk, di=NULL, Li=FALSE, ...){
  #---------------------------------------
  # param: logistic parameters
  # x
  
  if(any(dim(Njk) != dim(N1jk))) stop("Nj and N1j must be matrices with same dimensions!!!")
  
  # probabilities
  addpar <- c(cbind(1,x) %*% param)
  epar <- exp(addpar)
  p1gj <- epar/(1+epar)
  p1gj[epar==Inf] <- 1

  if(is.null(di)) wi <- rep(1, nrow(N1jk)) else wi <- 1 / di        # weights
  wi <- wi / sum(wi)
  JK <- nrow(nijk)
  npar <- length(param)
  N <- sum(Njk[1,])
  
  # calculation of Li's
  prod.num <- 0
  for(jk in 1:JK){    
    prod.num <- prod.num + Njk[,jk] * log(Njk[,jk]/N) + Njk[,jk] * log(1 - p1gj[jk]) + 
                N1jk[,jk] * log(p1gj[jk]) - N1jk[,jk] * log(1-p1gj[jk]) - 
                lfactorial(Njk[,jk] - N1jk[,jk] - nijk[jk,1]) - lfactorial(N1jk[,jk] - nijk[jk,2]) - 
                lfactorial(nijk[jk,1]) - lfactorial(nijk[jk,2])

#                 lchoose(N1jk[,jk], nijk[jk,2]) + lchoose(Njk[,jk] - N1jk[,jk], nijk[jk,1])
  }
  logLis <- prod.num + lfactorial(N) - lchoose(Ni[2], sum(nijk[,2])) - lchoose(Ni[1], sum(nijk[,1]))
#             lchoose(Ni[2], sum(nijk[,2])) - lchoose(Ni[1], sum(nijk[,1]))
  Lis <- exp(logLis)
  
  # Likelihood function
  Liwi <- Lis * wi
  logL <- log(mean(Liwi))
  
#   # score function
#   #   attr(logL, "gradient") <- colSums(divLi * wi) / sumLiwi   # gradient
#   
#   # information matrix
#   
#   # rearranging the derivatives of pi with respect of theta   --->>> Generalize the full enumeration function and use it here!!!!!!!
#   
#   # first part - double summation
#   
#                    ncol = npar, nrow = npar)
#   # attr(logL, "hessian") <- ( deriv2 / sumLiwi ) - ( matrix(score) %*% score ) # hessian
#   
#   #   # corrected covariance
#   #   
#   # #   sumdist2 <- (divLiwi[1,] - score * Liwi[1]) %*% t(divLiwi[1,] - score * Liwi[1])
#   # #   for(ii in 2:s){
#   # #     sumdist2 <- (divLiwi[ii,] - score * Liwi[ii]) %*% t(divLiwi[ii,] - score * Liwi[ii])
#   # #   }
#   # #   print(sumdist)
#   # #   print(sumdist2)
#   #   
#   #   #   if(is.null(S)!=TRUE) covuhat = ( matrix(sumdi2, ncol=npar, nrow=npar) / (s-1) ) * ( (1 - s / S) / (s * (mean(Liwi)^2)) )
#   #   attr(logL, "cov.correct") <- covcorr
#   #   
#   
#   # output
  if((Li != FALSE)){                         
    return(list(Li = Lis, logL = logL, wi = wi))  # return Li's, logL and wi's
  } else{                                           
  return(list(logL = logL))
  }
}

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
    if(is.null(dim(Nx))){S <- dim(N1x)[1]; Nx <- matrix(rep(Nx, length=S*J), nrow=S, ncol=J, byrow=T)}
    if(is.null(dim(N1x))){S <- dim(Nx)[1]; N1x <- matrix(rep(N1x, length=S*J), nrow=S, ncol=J, byrow=T)}
  }
  
  # initial conditional probabilities logistic model
  p1gx <- p1gx.logis(param=param, x=x) 

  # calculation of lt's
  prod.num <- 0
  for(j in 1:J){
    prod.num <- prod.num + Nx[,j] * log(Nx[,j]/N) + Nx[,j] * log(1 - p1gx[j]) +
      N1x[,j] * log(p1gx[j]) - N1x[,j] * log(1-p1gx[j]) -
      lfactorial(Nx[,j] - N1x[,j] - nyx[j,1]) - lfactorial(N1x[,j] - nyx[j,2]) -
      lfactorial(nyx[j,1]) - lfactorial(nyx[j,2])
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

dLt_dp <- function(p1gx, Nx, N1x, Lt){        # new version of dLi_dp
  # p1gx: conditional probabilities, vector of length J; 
  # Nx: matrix with pop X margins in each row;
  # N1x: matrix with pop cases in each row;
  # Li: vector of individual likelihoods.
  
  if(is.null(dim(Nx)) || is.null(dim(N1x))) stop("Nx and N1x must be matrices!!!")
  mpi1s <- matrix(p1gx, nrow=nrow(N1x), ncol=ncol(N1x), byrow=T)                         # p1gj's in matrix form
  ( (N1x / mpi1s) - ((Nx - N1x) / (1 - mpi1s)) ) * Lt                                    # matrix with dLi/dpis
}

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

method.result <- function(replication, method, parp, fit, elapsed,
                          status="ok", error_message="", warnings=""){
  if(is.null(fit)){
    estimate <- se <- coverage <- rep(NA_real_, length(parp))
  } else{
    estimate <- fit[,"Coef"]
    se.name <- if("SE" %in% colnames(fit)) "SE" else "SEu"
    se <- fit[,se.name]
    coverage <- fit[,"Cover"]
  }

  data.frame(replication=replication,
             method=method,
             beta_index=seq_along(parp)-1,
             beta_true=parp,
             estimate=as.numeric(estimate),
             SE=as.numeric(se),
             coverage=as.numeric(coverage),
             elapsed_time=elapsed,
             status=status,
             error_message=error_message,
             warnings=warnings,
             stringsAsFactors=FALSE)
}

run.method <- function(expr){
  warnings <- character(0)
  error_message <- ""
  value <- NULL

  tt <- system.time({
    value <- tryCatch(
      withCallingHandlers(expr,
        warning=function(w){
          warnings <<- c(warnings, conditionMessage(w))
          invokeRestart("muffleWarning")
        }),
      error=function(e){
        error_message <<- conditionMessage(e)
        NULL
      })
  })

  list(value=value,
       elapsed=unname(tt["elapsed"]),
       status=if(length(error_message)==0 || error_message=="") "ok" else "error",
       error_message=error_message,
       warnings=paste(unique(warnings), collapse=" | "))
}

paper1.mcem.information <- function(beta, x, Ny, Nx, nyx, N1x, wt) {
  X <- cbind(1,x)
  N1x <- as.matrix(N1x)
  if(is.null(dim(Nx))) Nx <- matrix(Nx,nrow(N1x),ncol(N1x),byrow=TRUE)
  log.weight <- log(wt) + lt(beta,x,Ny,Nx,nyx,N1x,log.scale=TRUE)$fn
  if(anyNA(log.weight) || any(log.weight==Inf) || !any(is.finite(log.weight)))
    stop("Invalid final MCEM conditional weights")
  weight <- exp(log.weight-max(log.weight))
  weight <- weight/sum(weight)
  p <- drop(plogis(X %*% beta))
  score <- (N1x-sweep(Nx,2,p,"*")) %*% X
  mean.score <- drop(crossprod(weight,score))
  centered <- sweep(score,2,mean.score,"-")
  expected.info <- crossprod(X,X * (drop(crossprod(weight,Nx))*p*(1-p)))
  info <- expected.info-crossprod(centered,centered*weight)
  factor <- if(all(is.finite(info))) tryCatch(chol(info),error=function(e) NULL)
  condition <- if(is.null(factor)) NA_real_ else rcond(info)
  covariance <- if(is.finite(condition) && condition>sqrt(.Machine$double.eps))
    chol2inv(factor) else matrix(NA_real_,ncol(X),ncol(X))
  list(information=info,covariance=covariance,score=mean.score,
       reciprocal_condition=condition,weights=weight,ESS=1/sum(weight^2))
}

fit.wMCEM <- function(param, parp, x, Ny, nyx, ISb, wtb, s, wake){
  aux <- MCEM2way_cc(param=wake[,"Coef"], x=x, Ny=Ny,
                     Nx=ISb$N_jk, N1x=ISb$N1j, wt=wtb,
                     nyx=nyx, s=s)
  info <- tryCatch(
    paper1.mcem.information(aux$estimate,x,Ny,ISb$N_jk,nyx,ISb$N1j,wtb),
    error=function(e) {
      warning("MCEM inference failed: ",conditionMessage(e))
      NULL
    })
  se <- if(is.null(info)) rep(NA_real_,length(aux$estimate)) else sqrt(diag(info$covariance))
  if(!aux$code %in% c(1L,2L) || !is.finite(aux$tolerance) || aux$tolerance>1e-4) {
    warning("MCEM convergence check failed; standard errors withheld")
    se[] <- NA_real_
  } else if(!is.null(info) && anyNA(se)) warning("MCEM observed information is not numerically invertible")
  cover <- parp >= aux$estimate - 1.96*se &
           parp <= aux$estimate + 1.96*se
  fit <- cbind(Coef=aux$estimate, SE=se, Cover=cover)
  attr(fit,"inference") <- c(info[c("information","score","reciprocal_condition","ESS")],
                            aux[c("code","number.iterations","tolerance")])
  fit
}

fit.wMLE.Nx <- function(param, parp, x, y, Ny, Nx, nyx){
  data_svy <- data.to.units(y=y, x=x, Ny=Ny, nyx=nyx)
  aux <- nlm(minuslw, p=param, x=x, Ny=Ny, Nx=Nx, nyx=nyx,
             data_svy=data_svy, deriv=TRUE, hessian=TRUE)
  covUw <- lw(param=aux$estimate, x=x, Ny=Ny, Nx=Nx, nyx=nyx,
              data_svy=data_svy, deriv=TRUE)$covU
  invinfo <- solve(aux$hessian)
  sandcov <- invinfo %*% covUw %*% invinfo
  se <- sqrt(diag(sandcov))
  cover <- parp >= aux$estimate - 1.96*se &
           parp <= aux$estimate + 1.96*se
  cbind(Coef=aux$estimate, SE=se, Cover=cover)
}

paper1.cell.calibration.weights <- function(counts, target, cells){
  if(length(target)!=length(counts) ||
     any(!is.finite(target) | target<0))
    stop("Invalid IS calibration targets")
  supported <- counts>0
  infeasible <- !supported & target>0
  if(any(infeasible))
    stop("Infeasible IS calibration: positive target in empty cell(s): ",
         paste(cells[infeasible],collapse=", "))

  # For disjoint cell indicators the calibration system is diagonal.
  # Zero-target empty cells impose no constraint on sampled weights.
  weights <- numeric(length(counts))
  weights[supported] <- target[supported] / counts[supported]
  if(!isTRUE(all.equal(counts * weights, unname(target),
                       tolerance=1e-10, check.attributes=FALSE)))
    stop("IS calibration weights do not reproduce the target totals")
  weights
}

fit.MCrake <- function(param, parp, x, y, Ny, nyx, ISb, wtb,inference=TRUE){
  J <- length(x)
  data_svy <- data.to.units(y=y, x=x, Ny=Ny, nyx=nyx)
  data_svy_count <- data.to.counts(x=x, y=y, Ny=Ny, nyx=nyx)
  xy <- paste(data_svy_count$x, data_svy_count$y, sep="")
  NxyMC <- colSums(cbind(ISb$N1j, ISb$N_jk-ISb$N1j) * wtb)
  cw <- paper1.cell.calibration.weights(data_svy_count$counts,NxyMC,xy)

  cw_cases <- cw[data_svy_count$y==1]
  cw_controls <- cw[data_svy_count$y==0]
  data_svy_new <- as.data.frame(data_svy)
  data_svy_new[,"w"] <-
    c(cw_cases[data_svy_new$x[data_svy_new$y==1]],
      cw_controls[data_svy_new$x[data_svy_new$y==0]])

  aux <- nlm(minuslw, p=param, x=x, Ny=Ny, nyx=nyx,
             data_svy=data_svy_new, deriv=TRUE, hessian=TRUE)
  if(!inference) return(cbind(Coef=aux$estimate, SE=NA_real_, Cover=NA_real_))
  covUw <- lw(param=aux$estimate, x=x, Ny=Ny, nyx=nyx,
              data_svy=data_svy_new, deriv=TRUE)$covU
  invinfo <- solve(aux$hessian)
  sandcov <- invinfo %*% covUw %*% invinfo
  se <- sqrt(diag(sandcov))
  cover <- parp >= aux$estimate - 1.96*se &
           parp <= aux$estimate + 1.96*se
  cbind(Coef=aux$estimate, SE=se, Cover=cover)
}

fit.svy.calibrated <- function(parp, x, Ny, Nx, nyx, calibration=c("X","YX")){
  calibration <- match.arg(calibration)
  data_svy <- as.data.frame(data.to.units(x=x, Ny=Ny, nyx=nyx))
  data_svy$yf <- factor(data_svy$y)
  data_svy$xf <- factor(data_svy$x)
  design <- svydesign(id=~1, strata=~yf, weights=~w, data=data_svy)

  pop_x <- data.frame(xf=unique(x), Freq=Nx)
  vec <- pop_x[,2]
  names(vec) <- paste(colnames(pop_x)[1], pop_x[,1], sep="")
  vec[1] <- sum(vec)
  names(vec)[1] <- "(Intercept)"

  if(calibration=="X"){
    design_cal <- calibrate(design=design, formula=~xf,
                            population=vec, bounds=c(1e-4,Inf))
  } else{
    pop_y <- data.frame(yf=c(0,1), Freq=Ny)
    vec2 <- pop_y[,2]
    names(vec2) <- paste(colnames(pop_y)[1], pop_y[,1], sep="")
    vec2[1] <- sum(vec2)
    names(vec2)[1] <- "(Intercept)"
    design_cal <- calibrate(design=design, formula=~xf+yf,
                            population=c(vec,vec2[-1]), bounds=c(1e-4,Inf))
  }

  fit <- svyglm(y~x, design=design_cal, family=quasibinomial)
  ci <- confint(fit)
  cover <- parp >= ci[,1] & parp <= ci[,2]
  cbind(Coef=coef(fit), SE=summary(fit)$coefficients[,2], Cover=cover)
}

summarise.results <- function(results){
  keys <- unique(results[,c("method","beta_index","beta_true")])
  ans <- vector("list", nrow(keys))
  for(i in seq_len(nrow(keys))){
    take <- results$method==keys$method[i] &
      results$beta_index==keys$beta_index[i]
    z <- results[take,,drop=FALSE]
    ok.est <- is.finite(z$estimate)
    ok.se <- is.finite(z$SE)
    ans[[i]] <- data.frame(
      method=keys$method[i], beta_index=keys$beta_index[i],
      beta_true=keys$beta_true[i],
      mean_estimate=if(any(ok.est)) mean(z$estimate[ok.est]) else NA_real_,
      bias=if(any(ok.est)) mean(z$estimate[ok.est])-keys$beta_true[i] else NA_real_,
      empirical_SD=if(sum(ok.est)>1) sd(z$estimate[ok.est]) else NA_real_,
      mean_SE=if(any(ok.se)) mean(z$SE[ok.se]) else NA_real_,
      MSE=if(any(ok.est)) mean((z$estimate[ok.est]-keys$beta_true[i])^2) else NA_real_,
      coverage=if(any(is.finite(z$coverage)))
        mean(z$coverage[is.finite(z$coverage)]) else NA_real_,
      minimum=if(any(ok.est)) min(z$estimate[ok.est]) else NA_real_,
      maximum=if(any(ok.est)) max(z$estimate[ok.est]) else NA_real_,
      warning_count=sum(nzchar(z$warnings)),
      error_count=sum(z$status=="error"),
      mean_time=mean(z$elapsed_time, na.rm=TRUE),
      median_time=median(z$elapsed_time, na.rm=TRUE),
      finite_estimates=sum(ok.est), stringsAsFactors=FALSE)
  }
  do.call(rbind, ans)
}

