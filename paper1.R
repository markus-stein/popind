# Paper 1 -- review version, 18 November 2026.
# Parked 19 November 2026: saved LBW binomial and wMCEM results consolidated.
# LBW is the manuscript application; TLBW outputs are internal reference only.
# Original statistical routines are retained under their existing names.
# Sourcing defines functions only. All analysis starts through explicit calls.
# Fixed-weight MCrake sandwich is retained as prescribed; it omits target-estimation uncertainty.

# Retained from consolidated paper1.R: paper1.2x2x2.methods (source line 16)
paper1.2x2x2.methods <- function() c("cc","eMLE_b","eMLE_m","Wake_b","wMCEM",
  "wMLE_IPF_NxNz","wMLE_Nxz","MCrake_wMLE","svy_XZ",
  "svy_YXZ_joint","svy_YXZ_separate")

# Retained from consolidated paper1.R: pop.gen (source line 27)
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
#      N1jk <- N0jk <- rep(0,JK)
#       while(any(N1jk==0) || any(N0jk==0)){
        N1jk <- rbinom(JK, Njk, prob.real)
#       }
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
#     n1jk <- rmvhyper(N1jk, ni)     # sampling from cases
    pop.cases <- rep(1:JK, N1jk)
    n1jk <- 0
    if(ni[2] > length(pop.cases)){
      print("Total pop cases smaller than sample size, using whole population of cases!!!")
      n1jk <- table(factor(pop.cases, levels=1:JK))
    }else{
#       while(any(n1jk==0)){
        n1jk <- table(factor(sample(pop.cases, ni[2], replace = FALSE), levels=1:JK))
#       }
    }
    n1 <- sum(n1jk)                 # sample total cases, n1+
#     if(n1 != ni || n1 > sum(N1jk)) stop("invalid case sample size generated")  # checking if sum(n1j)==ni_

#     n0jk <- rmvhyper(N0jk, ni)     # sampling from controls
    pop.controls <- rep(1:JK,N0jk)
    n0jk <- 0
    if(ni[1] > length(pop.controls)){
      print("Number pop controls smaller than sample size, using whole population of controls!!!")
      n0jk <- table(factor(pop.controls, levels=1:JK))
    }else{
#       while(any(n0jk==0)){
        n0jk <- table(factor(sample(pop.controls, ni[1], replace = FALSE), levels=1:JK))
#       }
    }
    n0 <- sum(n0jk)               # sample total controls, n0+
#     if(n0 != ni || n0 > sum(N0jk)) stop("invalid control sample size generated") # checking if sum(n0j)==ni_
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
#   cat("\n #R = ", ncomb, "\n")
  if(JK<=2){
    nrowout <- nrange
  } else{
    nrowout <- sum(choose((JK-2):(JK+nrange-3),0:(nrange-1)))
  }
#   cat("#R* = ", nrowout, "\n")
  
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
#   if(alltabs==TRUE) return(list(dataset = dataset, real.pop = real, all.tab = all.tab))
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

# Retained from consolidated paper1.R: all2xJ (source line 196)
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

# Retained from consolidated paper1.R: cor2cov (source line 223)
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

# Retained from consolidated paper1.R: MCEM2way_cc (source line 246)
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

# Retained from consolidated paper1.R: ell.table (source line 323)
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
    #    print("Nx and N1x are matrix but with different dimensions, recycling rule applied!!!")
    if(is.null(dim(Nx))){S <- dim(N1x)[1]; Nx <- matrix(rep(Nx, length=S*J), nrow=S, ncol=J, byrow=TRUE)}
    if(is.null(dim(N1x))){S <- dim(Nx)[1]; N1x <- matrix(rep(N1x, length=S*J), nrow=S, ncol=J, byrow=TRUE)}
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

# Retained from consolidated paper1.R: data.to.units (source line 367)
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

# Retained from consolidated paper1.R: p1gx.logis (source line 407)
p1gx.logis <- function(param, x, intercept=TRUE){
  if(intercept) addpar <- c(cbind(1,x) %*% param) else addpar <- c(x %*% param)
  epar <- exp(addpar)
  p1gx <- epar/(1+epar)
  p1gx[epar==Inf] <- 1
  return(p1gx)
}

# Retained from consolidated paper1.R: deriv.ell (source line 416)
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

# Retained from consolidated paper1.R: ALLcombsPROD (source line 445)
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

# Retained from consolidated paper1.R: cc2JK (source line 464)
cc2JK <- function(parp, x, Ni, nijk, K=NULL, ...){
  
  if(is.null(dim(Ni))){
    
    #-- estimating parameters via GLM
    r1 <- glm(nijk[,2:1] ~ x, family=binomial)   # ??????????????????> Is it correct <????????????
    param <- r1$coefficients                   # vector (alpha, beta)
    param[1] <- param[1] - log(Ni[1]/Ni[2])    # correction applying an offset variable
    #cat("GLM: ",param, "\n")
    cc.se <-  sqrt(diag(summary(r1)$cov.scaled))      # Standard error GLM
    cc.error <- 1.96 * cc.se
    cc.cover <- (parp >= param - cc.error & parp <= param + cc.error)
    
  } else if(is.matrix(Ni)){
    
    # K sets of 2way tables
    nijk_glm <- do.call(rbind, nijk)
    # dataset_cc <- data.frame(cases=nijk_glm[,2], controls = nijk_glm[,1], group=as.factor(rep(1:K, rep(nrow(nijk[[1]]),K))), x=rep(0:1,K))
    dataset_cc <- data.frame(cases=nijk_glm[,2], controls = nijk_glm[,1], group=as.factor(rep(1:K, rep(nrow(nijk[[1]]),K))), x=x)
    #     cc <- glm(cbind(cases, controls) ~ group + x, data=dataset_cc, family=binomial)
    cc <- glm(cbind(cases, controls) ~ . - cases - controls, data=dataset_cc, family=binomial)
    #     cc <- glmer(cbind(cases, controls) ~ x + (1 | group), data=dataset_cc, family=binomial)#, nAGQ = 9)    ??????????
    cc.coef <- coef(cc)
    param <- c((cc.coef[1] + c(0,cc.coef[2:K])) - log(Ni[,1]/Ni[,2]), cc.coef[(K+1):length(parp)])
    cc.var <- diag(summary(cc)$cov.scaled)
    cc.covintr <- summary(cc)$cov.scaled[,1]
    cc.se <- sqrt(c((cc.var[1] + c(0, cc.var[2:K])) - 2 * c(0,cc.covintr[2:K]),cc.var[(K+1):length(parp)]))
    # cc.se <- sqrt(cc.var)
    cc.error <- 1.96 * cc.se
    cc.cover <- (parp >= param - cc.error & parp <= param + cc.error)
  }  
  else{     
    
    # 3way tables  
    stop("under construction...")    
    
  }
  return(cbind(Coef = param, SE = cc.se, Cover = cc.cover))
}

# Retained from consolidated paper1.R: ATRUE2JK (source line 505)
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
    #     param <- c(param, paramxz)
  } else{
    #-- 3way tables
    stop("3way under construction...")    
  }
  
  #-- approximated TRUE log likelihood maximization
  #   atrue <- nlm(maxAlikNEW, param, x, Ni, nij=nijk, Njk=N_jk, K=K, apprx=apprx, hessian=TRUE)#, print.level=2)
  atrue <- nlm(maxAlikNEW, param, x, Ni, nij=nijk, Njk=N_jk, K=K, apprx=apprx, paramxz=paramxz, hessian=TRUE)#, print.level=2)
  npar <- ncol(cbind(1,x))                  # number of parameters of interest
  se <- sqrt(diag(solve(atrue$hessian[1:npar,1:npar])))
  error <- 1.96 * se
  cover <- (parp >= atrue$estimate[1:npar] - error & parp <= atrue$estimate[1:npar] + error)
  return(cbind(Coef = atrue$estimate[1:npar], SEu = se, Cover = cover))
}

# Retained from consolidated paper1.R: minuslw (source line 575)
minuslw <- function(param, x, Ny, Nx=NULL, nyx, data_svy, deriv=FALSE, calib=FALSE, ...){
  fn <- lw(param=param, x=x, Ny=Ny, Nx=Nx, nyx=nyx, data_svy=data_svy, deriv=deriv, calib=calib)   # individual likelihoods
  negfn <- -1 * fn$fn
  if(deriv!=FALSE){
    attr(negfn, "gradient") <- -1 * fn$dfn        # gradient
    # attr(negfn, "hessian") <- -1 * fn$d2fn        # hessian
  }
  negfn
}

# Retained from consolidated paper1.R: lw (source line 586)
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

# Retained from consolidated paper1.R: data.to.counts (source line 686)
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

# Retained from consolidated paper1.R: vec.to.binmatrix (source line 728)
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

# Retained from consolidated paper1.R: eMLE (source line 760)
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

# Retained from consolidated paper1.R: svy2JK (source line 781)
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

# Retained from consolidated paper1.R: ipf_2way (source line 964)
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

# Retained from consolidated paper1.R: minus.ell.EM (source line 1006)
minus.ell.EM <- function(param, x, Nx=NULL, N1x=NULL, wt=1, deriv=FALSE, ...){
  fn <- ell.EM(param=param, x=x, Nx=Nx, N1x=N1x, wt=wt, deriv=deriv, ...)   # individual likelihoods
  negfn <- -1 * fn$fn
  if(deriv!=FALSE){
    attr(negfn, "gradient") <- -1 * fn$dfn        # gradient    
    # attr(negfn, "hessian") <- -1 * fn$d2fn        # hessian    
  }
  return(negfn)
}

# Retained from consolidated paper1.R: dell.dp (source line 1017)
dell.dp <- function(p1gx, Nx, N1x){        # new version of dLi_dp
  # p1gx: conditional probabilities, vector of length J;
  # Nx: matrix with pop X margins in each row;
  # N1x: matrix with pop cases in each row;

  if(is.null(dim(Nx)) || is.null(dim(N1x))) stop("Nx and N1x must be matrices!!!")
  mpi1s <- matrix( p1gx, nrow=nrow(N1x), ncol=ncol(N1x), byrow=TRUE) # p1gj's in matrix form
  return( (N1x / mpi1s) - ((Nx - N1x) / (1 - mpi1s)) )            # matrix with dLi/dpis
}

# Retained from consolidated paper1.R: dp_dtheta (source line 1028)
dp_dtheta <- function(param, x){             
  # param: vector of parameters; 
  # x: levels of X covariate.
  X <- cbind(1,x)
  dp_da <- c(dlogis(X %*% param))     # vector dpis/da
  #   cbind(a = dp_da, b = dp_da * x)     # matrix dpis/dtheta
  return(dp_da * X)
}

# Retained from consolidated paper1.R: d2lw_dp2 (source line 1038)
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

# Retained from consolidated paper1.R: d2p_dtheta (source line 1052)
d2p_dtheta <- function(param, x){             # param: parameters; x: covariate
  X <- cbind(1,x)
  prodallXcol <- ALLcombsPROD(X, 2)   # comb of all X columns 2by2
  d2p_da <- c(dlogis(X %*% param)) * (1 - 2 * c(plogis(X %*% param)))
  return(d2p_da * prodallXcol)
}

# Retained from consolidated paper1.R: maxAlikNEW (source line 1060)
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

# Retained from consolidated paper1.R: calib.X (source line 1074)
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

# Retained from consolidated paper1.R: derivs (source line 1096)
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
  #   score.est <- rep(0, npar)
  #   for (ii in 1:npar){
  #     ei <- rep(0, npar)
  #     ei[ii] <- 1
  #     hi <- max(1,abs(param[ii]))*1e-8
  #     score.est[ii] <- (loglik(param+hi*ei, x, Ni, nijk, Njk, N1jk, di=di, ...)$logL -
  #                       loglik(param-hi*ei, x, Ni, nijk, Njk, N1jk, di=di, ...)$logL)/(2*hi)
  #   }
  #   print(score.est)
  if(is.null(score)) score <- colSums(divLi * logL$wi) / sumLiwi
  
  # second derivatives and observed information
  d2Li_dp <- d2Li_dpjk(pis, Njk, N1jk, logL$Li) # 2nd deriv of Li with respect of p1gjk's   
  dp_dtheta <- ALLcombsPROD(dpi_dtheta, 1)      
  #   print(dpi_dtheta)
  #   print(dp_dtheta)
  dp_dtheta <- ALLcombsPROD(dp_dtheta, 2)       # prod of derivs of pi with respect to theta
  #   print(dp_dtheta)
  #   print((d2Li_dp %*% dp_dtheta)[1:10,])
  #   print((dLi_dpi %*% d2p_dtheta(param, x))[1:10,])
  div2Li <- (d2Li_dp %*% dp_dtheta) + (dLi_dpi %*% d2p_dtheta(param, x))
  d2 <- colSums(div2Li * logL$wi)               # 2nd deriv of Li with respect to theta
  #   print(d2)
  deriv2 <- matrix(d2, ncol=npar, nrow=npar)    # second derivative of loglik
  if(is.null(info)) info <- ( matrix(score, ncol=1) %*% score ) - ( deriv2 / sumLiwi )  # info matrix
  #   print(( matrix(score, ncol=1) %*% score ))
  #   print( deriv2 / sumLiwi )
  #   # approximated information
  #   info.est <- matrix(0,npar,npar)
  #   for (ii in 1:npar) {
  #     ei <- rep(0,npar)
  #     ei[ii] <- 1
  #     hi <- max(1,abs(param[ii]))*1e-8
  #     info.est[ii,] <- -(scorefn(param+hi*ei, x, Ni, nijk, Njk, N1jk, di=di, ...) -
  #                        scorefn(param-hi*ei, x, Ni, nijk, Njk, N1jk, di=di, ...))/(2*hi)
  #   }
  #   print(info.est)
  
  ## corrected covariance
  inv_info <- solve(info)                     # inverse of obs information
  divLiwi <- divLi * logL$wi                  # weighted first derivatives of Li
  dist <- divLiwi - matrix(Liwi) %*% score
  sumdist <- rowSums(apply(dist, 1, function(x) matrix(x) %*% x))   # covariance of the score function
  covuhat <- matrix(sumdist, ncol=npar, nrow=npar) / ( (s-1) * s * (mean(Liwi)^2) )
  #   if(is.null(S)!=TRUE) covuhat = ( matrix(sumdist, ncol=npar, nrow=npar) / (s-1) ) * ( (1 - s / S) / (s * (mean(Liwi)^2)) )
  covcorr <- inv_info + inv_info %*% covuhat %*% inv_info
  
  return(list(score=score, info=info, covar=covcorr))
}

# Retained from consolidated paper1.R: minusl_hat (source line 1165)
minusl_hat <- function(param, x, Ny, Nx, nyx, Nt1x, wt=1){
  fn <- l_hat(param=param, x=x, Ny=Ny, Nx=Nx, nyx=nyx, Nt1x=Nt1x, wt=wt, deriv=TRUE) # est. log-lik
  estL <- -1 * fn$fn                        # estimated likelihood
  attr(estL,"gradient") <- -1 * fn$score    # gradient
  attr(estL,"hessian") <- fn$info           # hessian
  return(estL)
}

# Retained from consolidated paper1.R: l_hat (source line 1174)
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

# Retained from consolidated paper1.R: ell.EM (source line 1201)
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

# Retained from consolidated paper1.R: AloglikNEW.setK (source line 1262)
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

# Retained from consolidated paper1.R: AloglikNEW (source line 1283)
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
  #   if(length(param) > ncol(X)){    ????????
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
      #       if(any(N_xz < 0)) print(N_xz)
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
    #     logL <- log(L)
  }
  # output
  return(list(logL = logL))
}

# Retained from consolidated paper1.R: loglik (source line 1388)
loglik <- function(param, x, Ni, nijk, Njk, N1jk, di=NULL, Li=FALSE, ...){
  #---------------------------------------
  # param: logistic parameters
  # x
  
  if(any(dim(Njk) != dim(N1jk))) stop("Nj and N1j must be matrices with same dimensions!!!")
  
  # probabilities
  addpar <- c(cbind(1,x) %*% param)
  epar <- exp(addpar)
  p1gj <- epar/(1+epar)
  #   p1gj <- as.numeric(plogis(par.L %*% rbind(1,x)))              # cond probs
  p1gj[epar==Inf] <- 1

  if(is.null(di)) wi <- rep(1, nrow(N1jk)) else wi <- 1 / di        # weights
  wi <- wi / sum(wi)
  JK <- nrow(nijk)
  npar <- length(param)
  N <- sum(Njk[1,])
  
  # calculation of Li's
  prod.num <- 0
  for(jk in 1:JK){    
#     print(N1jk[,jk])
#     print(Njk[,jk])
#     print(p1gj[jk])
#     print(dbinom(N1jk[,jk], Njk[,jk], p1gj[jk], log=TRUE))
    prod.num <- prod.num + Njk[,jk] * log(Njk[,jk]/N) + Njk[,jk] * log(1 - p1gj[jk]) + 
                N1jk[,jk] * log(p1gj[jk]) - N1jk[,jk] * log(1-p1gj[jk]) - 
                lfactorial(Njk[,jk] - N1jk[,jk] - nijk[jk,1]) - lfactorial(N1jk[,jk] - nijk[jk,2]) - 
                lfactorial(nijk[jk,1]) - lfactorial(nijk[jk,2])

#     prod.num <- prod.num + dbinom(N1jk[,jk], Njk[,jk], p1gj[jk], log=TRUE) + 
#                 lchoose(N1jk[,jk], nijk[jk,2]) + lchoose(Njk[,jk] - N1jk[,jk], nijk[jk,1])
  }
#    prod.num <- rowSums(dbinom(dataaux$N1j, dataaux$N_jk, P1.j[rep(1:ncol(dataaux$N1j), rep(s,ncol(dataaux$N1j)))]))
  logLis <- prod.num + lfactorial(N) - lchoose(Ni[2], sum(nijk[,2])) - lchoose(Ni[1], sum(nijk[,1]))
#   logLis <- prod.num + apply(Njk, 1, function(xx) dmultinom(x=xx, prob=xx/sum(xx), log=TRUE)) - 
#             lchoose(Ni[2], sum(nijk[,2])) - lchoose(Ni[1], sum(nijk[,1]))
  Lis <- exp(logLis)
  
  # Likelihood function
  Liwi <- Lis * wi
  logL <- log(mean(Liwi))
  
#   # score function
#   dLi_dpi <- dLi_dp(p1gj, N_j, N1j.L, Lis)
#   dpi_dtheta <- dp_dtheta(par.L, x)         #??????????????????????????
#   #   dLida <- dLi_dpi[,1] * dpi_dtheta[1,1]
#   #   dLidb <- dLi_dpi[,1] * dpi_dtheta[1,2]
#   #   for(j in 2:J){
#   #     dLida <- dLida + dLi_dpi[,j] * dpi_dtheta[j,1]
#   #     dLidb <- dLidb + dLi_dpi[,j] * dpi_dtheta[j,2]
#   #   }
#   #   divLi <- cbind(dLida, dLidb)
#   divLi <- dLi_dpi %*% dpi_dtheta                           # first derivatives of Li
#   sumLiwi <- sum(Liwi)
#   score <- colSums(divLi * wi) / sumLiwi    # score function
#   #   attr(logL, "gradient") <- colSums(divLi * wi) / sumLiwi   # gradient
#   
#   # information matrix
#   d2Li_dp <- d2Li_dpjk(p1gj, N_j, N1j.L, Lis)
#   
#   # rearranging the derivatives of pi with respect of theta   --->>> Generalize the full enumeration function and use it here!!!!!!!
#   dp_da1 <- rep(dpi_dtheta[,1], J)   
#   dp_da2 <- rep(dpi_dtheta[,1], rep(J, J))
#   dp_db1 <- rep(dpi_dtheta[,2], J)
#   dp_db2 <- rep(dpi_dtheta[,2], rep(J, J))
#   
#   # first part - double summation
#   d2Li_a <- d2Li_dp %*% (dp_da1 * dp_da2)
#   d2Li_b <- d2Li_dp %*% (dp_db1 * dp_db2)
#   d2Li_ab <- d2Li_dp %*% (dp_da1 * dp_db2)
#   
#   div2Li <- cbind(a = d2Li_a, b = d2Li_b, ab = d2Li_ab) + dLi_dpi %*% d2p_dtheta(par.L, x)
#   d2 <- colSums(div2Li * wi)
#   deriv2 <- matrix(c(d2["a"], d2["ab"], d2["ab"], d2["b"]),        # second derivative of L
#                    ncol = npar, nrow = npar)
#   info <- ( matrix(score) %*% score ) - ( deriv2 / sumLiwi ) # information matrix
#   # attr(logL, "hessian") <- ( deriv2 / sumLiwi ) - ( matrix(score) %*% score ) # hessian
#   
#   #   # corrected covariance
#   #   inv_info <- solve(info)                                          # inverse of the information matrix
#   #   dist <- (divLi * wi) - matrix(Liwi) %*% score
#   #   sumdist <- rowSums(apply(dist, 1, function(x) matrix(x) %*% x))
#   #   
#   # #   sumdist2 <- (divLiwi[1,] - score * Liwi[1]) %*% t(divLiwi[1,] - score * Liwi[1])
#   # #   for(ii in 2:s){
#   # #     sumdist2 <- (divLiwi[ii,] - score * Liwi[ii]) %*% t(divLiwi[ii,] - score * Liwi[ii])
#   # #   }
#   # #   print(sumdist)
#   # #   print(sumdist2)
#   #   
#   #   covuhat <- matrix(sumdist, ncol=npar, nrow=npar) / ( (s-1) * s * (mean(Liwi)^2) )
#   #   #   if(is.null(S)!=TRUE) covuhat = ( matrix(sumdi2, ncol=npar, nrow=npar) / (s-1) ) * ( (1 - s / S) / (s * (mean(Liwi)^2)) )
#   #   covcorr <- inv_info + inv_info %*% covuhat %*% inv_info
#   #   attr(logL, "cov.correct") <- covcorr
#   #   
#   
#   # output
  if((Li != FALSE)){                         
    return(list(Li = Lis, logL = logL, wi = wi))  # return Li's, logL and wi's
  } else{                                           
#     return(list(logL = logL, score = score, info = info))
#     return(list(logL = logL, score = score, info = info))
#   print(attr(logL, "gradient") <- scorefn(param, x, Ni, nijk, Njk, N1jk, di = di)) * 1000
  return(list(logL = logL))
  }
}

# Retained from consolidated paper1.R: lt (source line 1499)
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

# Retained from consolidated paper1.R: dLt_dp (source line 1564)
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

# Retained from consolidated paper1.R: d2Lt_dpjk (source line 1577)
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

# Retained from consolidated paper1.R: method.result (source line 1591)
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

# Retained from consolidated paper1.R: run.method (source line 1617)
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

# Retained from consolidated paper1.R: paper1.mcem.information (source line 1643)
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

# Retained from consolidated paper1.R: fit.wMCEM (source line 1666)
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

# Retained from consolidated paper1.R: fit.wMLE.Nx (source line 1691)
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

# Retained from consolidated paper1.R: paper1.cell.calibration.weights (source line 1706)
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

# Retained from consolidated paper1.R: fit.MCrake (source line 1726)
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

# Retained from consolidated paper1.R: fit.svy.calibrated (source line 1755)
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

# Retained from consolidated paper1.R: summarise.results (source line 1788)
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

# Retained from consolidated paper1.R: paper1.attempt (source line 1819)
paper1.attempt <- function(task, parp, ny, Nyx, Nx, Ny, s,
                           max.zero.rounds, x=seq_along(Nx)){
  J <- length(x)
  if(length(Nx)!=J || nrow(Nyx)!=J)
    stop("Lengths of 'x' and 'Nx' must match the rows of 'Nyx'.")
  assign(".Random.seed",task$seed,envir=.GlobalEnv)
  assign("parp",parp,envir=.GlobalEnv); assign("J",J,envir=.GlobalEnv)
  assign("x",x,envir=.GlobalEnv); assign("y",0:1,envir=.GlobalEnv)
  assign("Nx",Nx,envir=.GlobalEnv); assign("Ny",Ny,envir=.GlobalEnv)

  attempt.seed <- task$seed
  rep.start <- proc.time()["elapsed"]
  pcases <- as.numeric(plogis(parp %*% rbind(1,x)))
  sample.run <- run.method(pop.gen(JK=J,Njk=Nx,ni=ny,prob.real=pcases,
                                   real.pop=Nyx)$nijk)
  nyx <- sample.run$value
  assign("nyx",nyx,envir=.GlobalEnv)
  rep.results <- NULL

  cc.run <- run.method(cc2JK(parp=parp,x=x,Ni=Ny,nijk=nyx))
  cc.fit <- cc.run$value
  rep.results <- rbind(rep.results,method.result(0,"cc",parp,cc.fit,
    cc.run$elapsed,cc.run$status,cc.run$error_message,cc.run$warnings))
  param <- if(is.null(cc.fit)) parp else cc.fit[,"Coef"]
  p1x <- p1gx.logis(param,x,intercept=TRUE)

  isb.failure <- NULL
  isb.start <- proc.time()["elapsed"]
  isb.value <- tryCatch({
    q <- N1j.IS(s=s,N1_=Ny[2],N_jk=Nx,nij=nyx,p1.j=p1x,
                  distr="binomial",max.zero.rounds=max.zero.rounds)
    w <- (1/q$di)/sum(1/q$di)
    list(IS=q,wt=w)
  },complete_IS_rejection=function(e){isb.failure <<- e; NULL})
  isb.elapsed <- unname(proc.time()["elapsed"]-isb.start)
  if(!is.null(isb.failure)){
    return(list(success=FALSE,attempt=task$attempt,proposal="binomial",
      attempt_seed=attempt.seed,case_control_table=nyx,
      elapsed_time=unname(proc.time()["elapsed"]-rep.start),
      rejection_info=unclass(isb.failure)))
  }
  ISb <- isb.value$IS; wtb <- isb.value$wt
  isb.run <- run.method(eMLE(param,x,Ny,Nx,nyx,ISb$N1j,s,wt=wtb))
  isb.run$elapsed <- isb.run$elapsed + isb.elapsed
  rep.results <- rbind(rep.results,method.result(0,"eMLE_b",parp,
    isb.run$value,isb.run$elapsed,isb.run$status,isb.run$error_message,
    isb.run$warnings))

  ism.failure <- NULL
  ism.start <- proc.time()["elapsed"]
  ism.value <- tryCatch({
    q <- N1j.IS(s=s,N1_=Ny[2],N_jk=Nx,nij=nyx,p1.j=p1x,
                 distr="multinomial",max.zero.rounds=max.zero.rounds)
    w <- (1/q$di)/sum(1/q$di)
    list(IS=q,wt=w)
  },complete_IS_rejection=function(e){ism.failure <<- e; NULL})
  ism.elapsed <- unname(proc.time()["elapsed"]-ism.start)
  if(!is.null(ism.failure)){
    return(list(success=FALSE,attempt=task$attempt,proposal="multinomial",
      attempt_seed=attempt.seed,case_control_table=nyx,
      elapsed_time=unname(proc.time()["elapsed"]-rep.start),
      rejection_info=unclass(ism.failure)))
  }
  ism.run <- run.method(eMLE(param,x,Ny,Nx,nyx,ism.value$IS$N1j,s,
                             wt=ism.value$wt))
  ism.run$elapsed <- ism.run$elapsed + ism.elapsed
  rep.results <- rbind(rep.results,method.result(0,"eMLE_m",parp,
    ism.run$value,ism.run$elapsed,ism.run$status,ism.run$error_message,
    ism.run$warnings))

  wake.run <- run.method(ATRUE2JK(param=param,x=x,Ni=Ny[2],nijk=nyx,
                                  Nj=Nx,apprx="binom"))
  wake.fit <- wake.run$value
  rep.results <- rbind(rep.results,method.result(0,"Wake_b",parp,wake.fit,
    wake.run$elapsed,wake.run$status,wake.run$error_message,wake.run$warnings))

  wmcem.run <- run.method({
    if(is.null(ISb)||is.null(wake.fit)) stop("Binomial IS or Wakefield failed")
    fit.wMCEM(param,parp,x,Ny,nyx,ISb,wtb,s,wake.fit)
  })
  rep.results <- rbind(rep.results,method.result(0,"wMCEM",parp,
    wmcem.run$value,wmcem.run$elapsed,wmcem.run$status,
    wmcem.run$error_message,wmcem.run$warnings))

  wnx.run <- run.method(fit.wMLE.Nx(param,parp,x,0:1,Ny,Nx,nyx))
  rep.results <- rbind(rep.results,method.result(0,"wMLE_Nx",parp,
    wnx.run$value,wnx.run$elapsed,wnx.run$status,wnx.run$error_message,
    wnx.run$warnings))

  mcrake.run <- run.method(fit.MCrake(param,parp,x,0:1,Ny,nyx,ISb,wtb,inference=TRUE))
  rep.results <- rbind(rep.results,method.result(0,"MCrake_wMLE",parp,
    mcrake.run$value,mcrake.run$elapsed,mcrake.run$status,
    mcrake.run$error_message,mcrake.run$warnings))

  svyx.run <- run.method(fit.svy.calibrated(parp,x,Ny,Nx,nyx,"X"))
  rep.results <- rbind(rep.results,method.result(0,"svy_X",parp,
    svyx.run$value,svyx.run$elapsed,svyx.run$status,svyx.run$error_message,
    svyx.run$warnings))
  svyyx.run <- run.method(fit.svy.calibrated(parp,x,Ny,Nx,nyx,"YX"))
  rep.results <- rbind(rep.results,method.result(0,"svy_YX",parp,
    svyyx.run$value,svyyx.run$elapsed,svyyx.run$status,
    svyyx.run$error_message,svyyx.run$warnings))

  diagnostics <- data.frame(requested_tables=s,
    retained_binomial=nrow(ISb$N1j),
    retained_multinomial=nrow(ism.value$IS$N1j),
    binomial_weight_sum=sum(wtb),multinomial_weight_sum=sum(ism.value$wt),
    binomial_replacement_rounds=ISb$rejection_info$replacement_rounds,
    multinomial_replacement_rounds=ism.value$IS$rejection_info$replacement_rounds,
    binomial_max_zero_rounds=ISb$rejection_info$max_consecutive_zero_rounds,
    multinomial_max_zero_rounds=
      ism.value$IS$rejection_info$max_consecutive_zero_rounds,
    attempt=task$attempt,sample_elapsed=sample.run$elapsed,
    replication_elapsed=unname(proc.time()["elapsed"]-rep.start))

  list(success=TRUE,attempt=task$attempt,attempt_seed=attempt.seed,
       sample=nyx,results=rep.results,diagnostics=diagnostics)
}

# Retained from consolidated paper1.R: paper1.family.paths (source line 1939)
paper1.family.paths <- function(family,scenario.tag,root=code.path){
  allowed <- c("2x4_nonuniform","2x10_uniform","2x10_nonuniform","2x2x2")
  if(!family %in% allowed)
    stop("Unknown family. Expected one of: ",paste(allowed,collapse=", "))
  directory <- file.path(root,"codex","results",
                         paste0("production_",family))
  list(directory=directory,
    master=file.path(directory,paste0("paper1_",family,"_master_settings.rds")),
    population=file.path(directory,paste0("paper1_",scenario.tag,
                                          "_population.rds")),
    checkpoint=file.path(directory,paste0("paper1_",scenario.tag,
                                          "_checkpoint.rds")),
    results=file.path(directory,paste0("paper1_",scenario.tag,"_results.rds")),
    summary=file.path(directory,paste0("paper1_",scenario.tag,"_summary.csv")),
    discarded=file.path(directory,paste0("paper1_",scenario.tag,
                                         "_discarded_attempts.rds")),
    log=file.path(directory,paste0("paper1_",scenario.tag,".log")))
}

# Retained from consolidated paper1.R: paper1.production.spec (source line 1959)
paper1.production.spec <- function(family,scenario.tag,J,x,population,beta,
    sample.size,master.seed,attempt.runner="paper1.2xJ.v1",
    methods=c("cc","eMLE_b","eMLE_m","Wake_b","wMCEM","wMLE_Nx",
              "MCrake_wMLE","svy_X","svy_YX"),
    s=10000,nsim=1000,workers=4,max.zero.rounds=3){

  required.population <- c("Nyx","Nx","Ny")
  if(!is.list(population) ||
     !all(required.population %in% names(population)))
    stop("'population' must contain Nyx, Nx, and Ny generated in the main process.")
  if(any(vapply(list(family,scenario.tag,J,x,beta,sample.size,master.seed),
                is.null,logical(1))))
    stop("Scenario settings must be supplied explicitly; historical values are not inferred.")
  if(length(x)!=J || length(population$Nx)!=J || nrow(population$Nyx)!=J)
    stop("J, x, Nx, and the rows of Nyx do not agree.")
  if(!identical(as.numeric(rowSums(population$Nyx)),
                as.numeric(population$Nx)) ||
     !identical(as.numeric(colSums(population$Nyx)),
                as.numeric(population$Ny)))
    stop("Population margins do not agree with Nyx.")
  if(s!=10000) warning("Production requirement is s=10000.")
  if(nsim!=1000) warning("Production requirement is 1000 successful replications.")
  if(workers!=4) warning("Validated production setting is four workers.")
  if(max.zero.rounds!=3) warning("Validated rejection setting is max.zero.rounds=3.")

  list(family=family,scenario_tag=scenario.tag,J=as.integer(J),x=x,
    population=population,beta=beta,sample_size=sample.size,
    s=as.integer(s),nsim=as.integer(nsim),workers=as.integer(workers),
    master_seed=master.seed,seed_plan="L'Ecuyer-CMRG attempt streams v1",
    methods=methods,ordinary_svy=FALSE,max.zero.rounds=max.zero.rounds,
    attempt_runner=attempt.runner,
    statistical_versions=list(multinomial="historical",MCEM="conditional_weights_louis",IS_calibration="corrected_fixed_weight_sandwich"))
}

# Retained from consolidated paper1.R: paper1.prepare.family (source line 1994)
paper1.prepare.family <- function(spec,paths,family.settings){
  dir.create(paths$directory,showWarnings=FALSE,recursive=TRUE)
  if(file.exists(paths$master)){
    saved <- readRDS(paths$master)
    if(!identical(saved,family.settings))
      stop("Existing family master settings differ; refusing to overwrite them.")
  } else paper1.atomic.saveRDS(family.settings,paths$master)

  population.object <- list(family=spec$family,
    scenario_tag=spec$scenario_tag,beta=spec$beta,
    population=spec$population)
  if(file.exists(paths$population)){
    saved <- readRDS(paths$population)
    if(!identical(saved,population.object))
      stop("Existing fixed population differs; refusing to overwrite it.")
  } else paper1.atomic.saveRDS(population.object,paths$population)
  invisible(paths)
}

# Retained from consolidated paper1.R: paper1.key.settings (source line 2014)
paper1.key.settings <- function(spec){
  spec[c("family","scenario_tag","J","x","population","beta","sample_size",
         "s","nsim","workers","master_seed","seed_plan","methods","ordinary_svy",
         "max.zero.rounds","attempt_runner","statistical_versions")]
}

# Retained from consolidated paper1.R: paper1.settings.differences (source line 2021)
paper1.settings.differences <- function(saved,requested){
  keys <- union(names(saved),names(requested))
  keys[!vapply(keys,function(key)
    identical(saved[[key]],requested[[key]]),logical(1))]
}

# Retained from consolidated paper1.R: paper1.atomic.saveRDS (source line 2028)
paper1.atomic.saveRDS <- function(object,file){
  directory <- dirname(file)
  dir.create(directory,showWarnings=FALSE,recursive=TRUE)
  temporary <- tempfile(pattern=paste0(basename(file),"."),
                        tmpdir=directory,fileext=".tmp")
  backup <- paste0(file,".previous")
  on.exit(if(file.exists(temporary)) unlink(temporary),add=TRUE)
  saveRDS(object,temporary)
  verified <- readRDS(temporary)
  if(!identical(object,verified)) stop("Temporary checkpoint verification failed.")

  if(file.exists(backup)) unlink(backup)
  if(file.exists(file) && !file.rename(file,backup))
    stop("Could not move the active checkpoint to its backup name.")
  if(!file.rename(temporary,file)){
    if(file.exists(backup)) file.rename(backup,file)
    stop("Could not activate the verified temporary checkpoint.")
  }
  if(file.exists(backup)) unlink(backup)
  invisible(file)
}

# Retained from consolidated paper1.R: paper1.recover.checkpoint (source line 2051)
paper1.recover.checkpoint <- function(file){
  backup <- paste0(file,".previous")
  if(!file.exists(file) && file.exists(backup)){
    if(!file.rename(backup,file))
      stop("Checkpoint backup exists but could not be restored: ",backup)
  }
  if(!file.exists(file)) return(NULL)
  readRDS(file)
}

# Retained from consolidated paper1.R: paper1.initial.seed (source line 2062)
paper1.initial.seed <- function(master.seed){
  old.kind <- RNGkind()
  old.seed <- if(exists(".Random.seed",.GlobalEnv,inherits=FALSE))
    get(".Random.seed",.GlobalEnv) else NULL
  on.exit({
    do.call(RNGkind,as.list(old.kind))
    if(is.null(old.seed)){
      if(exists(".Random.seed",.GlobalEnv,inherits=FALSE))
        rm(".Random.seed",envir=.GlobalEnv)
    } else assign(".Random.seed",old.seed,envir=.GlobalEnv)
  })
  RNGkind("L'Ecuyer-CMRG")
  set.seed(master.seed)
  .Random.seed
}

# Retained from consolidated paper1.R: paper1.make.tasks (source line 2079)
paper1.make.tasks <- function(first.attempt,first.seed,n){
  tasks <- vector("list",n)
  seed <- first.seed
  for(i in seq_len(n)){
    tasks[[i]] <- list(attempt=first.attempt+i-1L,seed=seed)
    seed <- parallel::nextRNGStream(seed)
  }
  list(tasks=tasks,next_attempt=first.attempt+n,next_seed=seed)
}

# Retained from consolidated paper1.R: paper1.empty.state (source line 2090)
paper1.empty.state <- function(spec){
  list(settings=paper1.key.settings(spec),population=spec$population,
    samples=list(),replication_seeds=list(),discarded_attempts=list(),
    results=list(),diagnostics=list(),completed_replications=0L,
    total_attempts=0L,next_attempt=1L,
    next_attempt_seed=paper1.initial.seed(spec$master_seed),
    checkpoint_batches=0L,cumulative_elapsed=0,completed=FALSE)
}

# Retained from consolidated paper1.R: paper1.checkpoint.object (source line 2100)
paper1.checkpoint.object <- function(state,spec){
  r <- state$completed_replications
  result.rows <- if(r>0) do.call(rbind,state$results) else NULL
  diagnostic.rows <- if(r>0) do.call(rbind,state$diagnostics) else NULL
  if(!is.null(result.rows)) row.names(result.rows) <- NULL
  if(!is.null(diagnostic.rows)) row.names(diagnostic.rows) <- NULL
  list(settings=state$settings,population=state$population,
    samples=state$samples,replication_seeds=state$replication_seeds,
    discarded_attempts=state$discarded_attempts,
    total_attempts=state$total_attempts,next_attempt=state$next_attempt,
    next_attempt_seed=state$next_attempt_seed,
    results=result.rows,diagnostics=diagnostic.rows,
    completed_replications=r,checkpoint_batches=state$checkpoint_batches,
    cumulative_elapsed=state$cumulative_elapsed,
    completed=(r>=spec$nsim),sessionInfo=sessionInfo())
}

# Retained from consolidated paper1.R: paper1.restore.state (source line 2118)
paper1.restore.state <- function(checkpoint,spec){
  differences <- paper1.settings.differences(
    checkpoint$settings,paper1.key.settings(spec))
  if(length(differences)>0)
    stop("Checkpoint settings do not match requested scenario: ",
         paste(differences,collapse=", "))
  r <- checkpoint$completed_replications
  split.rows <- function(z){
    if(r==0 || is.null(z)) return(list())
    split(z,z$replication)
  }
  list(settings=checkpoint$settings,population=checkpoint$population,
    samples=checkpoint$samples,replication_seeds=checkpoint$replication_seeds,
    discarded_attempts=checkpoint$discarded_attempts,
    results=split.rows(checkpoint$results),
    diagnostics=split.rows(checkpoint$diagnostics),
    completed_replications=r,total_attempts=checkpoint$total_attempts,
    next_attempt=checkpoint$next_attempt,
    next_attempt_seed=checkpoint$next_attempt_seed,
    checkpoint_batches=checkpoint$checkpoint_batches,
    cumulative_elapsed=checkpoint$cumulative_elapsed,
    completed=checkpoint$completed)
}

# Retained from consolidated paper1.R: paper1.write.state (source line 2143)
paper1.write.state <- function(state,spec,paths){
  checkpoint <- paper1.checkpoint.object(state,spec)
  paper1.atomic.saveRDS(checkpoint,paths$checkpoint)
  paper1.atomic.saveRDS(state$discarded_attempts,paths$discarded)
  invisible(checkpoint)
}

# Retained from consolidated paper1.R: paper1.finalize.state (source line 2151)
paper1.finalize.state <- function(state,spec,paths){
  output <- paper1.checkpoint.object(state,spec)
  output$total_elapsed <- state$cumulative_elapsed
  output$summary <- summarise.results(output$results)
  paper1.atomic.saveRDS(output,paths$results)
  write.csv(output$summary,paths$summary,row.names=FALSE)
  output
}

# Retained from consolidated paper1.R: paper1.log (source line 2161)
paper1.log <- function(paths,...){
  line <- paste(format(Sys.time(),"%Y-%m-%d %H:%M:%S"),...)
  cat(line,"\n",file=paths$log,append=TRUE)
  cat(line,"\n")
}

# Retained from consolidated paper1.R: paper1.timing.report (source line 2168)
paper1.timing.report <- function(output,workers=output$settings$workers){
  results <- output$results
  diagnostics <- output$diagnostics
  successful <- output$completed_replications
  discarded <- output$discarded_attempts
  proposal <- if(length(discarded)>0)
    table(factor(vapply(discarded,function(z) z$proposal,character(1)),
                 levels=c("binomial","multinomial"))) else
    setNames(c(0L,0L),c("binomial","multinomial"))
  elapsed <- if(!is.null(output$this_run_elapsed)) output$this_run_elapsed else
    output$total_elapsed
  task.elapsed <- sum(diagnostics$replication_elapsed,na.rm=TRUE)
  if(length(discarded)>0)
    task.elapsed <- task.elapsed+sum(vapply(discarded,function(z)
      z$elapsed_time,numeric(1)),na.rm=TRUE)
  list(total_elapsed=elapsed,
    projected_1000_seconds=if(successful>0) elapsed/successful*1000 else NA_real_,
    attempted=output$total_attempts,successful=successful,
    discarded_binomial=unname(proposal["binomial"]),
    discarded_multinomial=unname(proposal["multinomial"]),
    method_errors=aggregate(status~method,results,function(z) sum(z=="error"),
                            na.action=na.pass),
    method_warning_rows=aggregate(warnings~method,results,
      function(z) sum(nzchar(z)),na.action=na.pass),
    finite_estimates=aggregate(estimate~method,results,
      function(z) sum(is.finite(z)),na.action=na.pass),
    approximate_worker_utilization=if(elapsed>0)
      task.elapsed/(elapsed*workers) else NA_real_)
}

# Retained from consolidated paper1.R: run.paper1.resumable (source line 2199)
run.paper1.resumable <- function(spec,paths,attempt.fun=paper1.attempt,
    worker.load.fun=paper1.worker.load,worker.load.args=list(code.path=code.path),
    resume=TRUE,stop.after=NULL){

  dir.create(paths$directory,showWarnings=FALSE,recursive=TRUE)
  checkpoint <- if(resume) paper1.recover.checkpoint(paths$checkpoint) else NULL
  if(!resume && file.exists(paths$checkpoint))
    stop("Checkpoint exists and resume=FALSE; refusing to overwrite it.")
  if(is.null(checkpoint)){
    state <- paper1.empty.state(spec)
  } else{
    state <- paper1.restore.state(checkpoint,spec)
    paper1.log(paths,"Resuming",spec$scenario_tag,"with",
      state$completed_replications,"successful replications; next attempt",
      state$next_attempt)
  }
  target <- spec$nsim
  if(!is.null(stop.after)) target <- min(target,as.integer(stop.after))
  if(state$completed_replications>=target){
    if(state$completed_replications>=spec$nsim)
      return(paper1.finalize.state(state,spec,paths))
    return(paper1.checkpoint.object(state,spec))
  }

  cl <- parallel::makePSOCKcluster(spec$workers)
  on.exit(parallel::stopCluster(cl),add=TRUE)
  do.call(parallel::clusterCall,c(list(cl=cl,fun=worker.load.fun),
                                  worker.load.args))
  run.start <- proc.time()["elapsed"]
  run.base.elapsed <- state$cumulative_elapsed
  attempt.args <- list(parp=spec$beta,ny=spec$sample_size,
    Nyx=spec$population$Nyx,Nx=spec$population$Nx,Ny=spec$population$Ny,
    s=spec$s,max.zero.rounds=spec$max.zero.rounds,x=spec$x)

  while(state$completed_replications<target){
    batch.n <- min(spec$workers,target-state$completed_replications)
    batch.plan <- paper1.make.tasks(state$next_attempt,
                                    state$next_attempt_seed,batch.n)
    job <- list(attempt.fun=attempt.fun,attempt.args=attempt.args)
    batch <- parallel::parLapply(cl,batch.plan$tasks,function(task,job)
      do.call(job$attempt.fun,c(list(task=task),job$attempt.args)),job=job)

    for(answer in batch){
      state$total_attempts <- answer$attempt
      if(!answer$success){
        answer$intended_replication <- state$completed_replications+1L
        state$discarded_attempts[[length(state$discarded_attempts)+1L]] <- answer
      } else{
        r <- state$completed_replications+1L
        answer$results$replication <- r
        answer$diagnostics$replication <- r
        state$results[[r]] <- answer$results
        state$diagnostics[[r]] <- answer$diagnostics
        state$samples[[r]] <- answer$sample
        state$replication_seeds[[r]] <- answer$attempt_seed
        state$completed_replications <- r
        paper1.log(paths,"Scenario",spec$scenario_tag,"attempt",answer$attempt,
                   "successful replication",r,"of",spec$nsim)
      }
    }
    state$next_attempt <- batch.plan$next_attempt
    state$next_attempt_seed <- batch.plan$next_seed
    state$checkpoint_batches <- state$checkpoint_batches+1L
    state$cumulative_elapsed <- run.base.elapsed+
      unname(proc.time()["elapsed"]-run.start)
    state$completed <- state$completed_replications>=spec$nsim
    paper1.write.state(state,spec,paths)
  }

  elapsed <- unname(proc.time()["elapsed"]-run.start)
  if(state$completed_replications>=spec$nsim)
    return(paper1.finalize.state(state,spec,paths))
  answer <- paper1.checkpoint.object(state,spec)
  answer$this_run_elapsed <- elapsed
  answer
}

# Retained from consolidated paper1.R: fit.wMLE.2x2x2 (source line 2277)
fit.wMLE.2x2x2 <- function(param,parp,xz,Ny,Nmargin,nyx,calib=FALSE){
  old.x <- get("x",.GlobalEnv)
  on.exit(assign("x",old.x,envir=.GlobalEnv),add=TRUE)
  assign("x",seq_len(nrow(xz)),envir=.GlobalEnv)
  data_svy <- data.to.units(y=0:1,x=xz,Ny=Ny,nyx=nyx)
  aux <- nlm(minuslw,p=param,x=xz,Ny=Ny,Nx=Nmargin,nyx=nyx,
             data_svy=data_svy,deriv=TRUE,calib=calib,hessian=TRUE)
  covUw <- lw(param=aux$estimate,x=xz,Ny=Ny,Nx=Nmargin,nyx=nyx,
              data_svy=data_svy,deriv=TRUE,calib=calib)$covU
  invinfo <- solve(aux$hessian)
  sandcov <- invinfo %*% covUw %*% invinfo
  se <- sqrt(diag(sandcov))
  cover <- parp>=aux$estimate-1.96*se & parp<=aux$estimate+1.96*se
  cbind(Coef=aux$estimate,SE=se,Cover=cover)
}

# Retained from consolidated paper1.R: fit.MCrake.2x2x2 (source line 2294)
fit.MCrake.2x2x2 <- function(param,parp,xz,Ny,nyx,ISb,wtb,inference=TRUE){
  old.x <- get("x",.GlobalEnv)
  on.exit(assign("x",old.x,envir=.GlobalEnv),add=TRUE)
  assign("x",seq_len(nrow(xz)),envir=.GlobalEnv)
  data_svy <- data.to.units(y=0:1,x=xz,Ny=Ny,nyx=nyx)
  data_svy_count <- data.to.counts(x=xz,y=0:1,Ny=Ny,nyx=nyx)
  xy <- paste(data_svy_count$x,data_svy_count$z,data_svy_count$y,sep="")
  NxyMC <- colSums(cbind(ISb$N1j,ISb$N_jk-ISb$N1j)*wtb)
  cw <- paper1.cell.calibration.weights(data_svy_count$counts,NxyMC,xy)
  cw_cases <- cw[data_svy_count$y==1]
  cw_controls <- cw[data_svy_count$y==0]
  data_svy_new <- as.data.frame(data_svy)
  data_svy_new$w <- c(
    cw_cases[match(paste0(data_svy_new$x[data_svy_new$y==1],
                          data_svy_new$z[data_svy_new$y==1]),
                   paste0(xz[,1],xz[,2]))],
    cw_controls[match(paste0(data_svy_new$x[data_svy_new$y==0],
                             data_svy_new$z[data_svy_new$y==0]),
                      paste0(xz[,1],xz[,2]))])
  aux <- nlm(minuslw,p=param,x=xz,Ny=Ny,nyx=nyx,
             data_svy=data_svy_new,deriv=TRUE,hessian=TRUE)
  if(!inference) return(cbind(Coef=aux$estimate, SE=NA_real_, Cover=NA_real_))
  covUw <- lw(param=aux$estimate,x=xz,Ny=Ny,nyx=nyx,
              data_svy=data_svy_new,deriv=TRUE)$covU
  invinfo <- solve(aux$hessian)
  sandcov <- invinfo %*% covUw %*% invinfo
  se <- sqrt(diag(sandcov))
  cover <- parp>=aux$estimate-1.96*se & parp<=aux$estimate+1.96*se
  cbind(Coef=aux$estimate,SE=se,Cover=cover)
}

# Retained from consolidated paper1.R: fit.svy.joint.2x2x2 (source line 2326)
fit.svy.joint.2x2x2 <- function(parp,xz,Ny,Nxz,nyx,include.y=FALSE){
  data_svy <- as.data.frame(data.to.units(y=0:1,x=xz,Ny=Ny,nyx=nyx))
  data_svy$yf <- factor(data_svy$y)
  data_svy$xzf <- factor(paste0(data_svy$x,data_svy$z),
                         levels=paste0(xz[,1],xz[,2]))
  design <- survey::svydesign(id=~1,strata=~yf,weights=~w,data=data_svy)
  pop.xz <- as.numeric(Nxz)
  names(pop.xz) <- paste0("xzf",levels(data_svy$xzf))
  pop.xz[1] <- sum(pop.xz)
  names(pop.xz)[1] <- "(Intercept)"
  if(include.y){
    pop <- c(pop.xz,yf1=unname(Ny[2]))
    design <- survey::calibrate(design,~xzf+yf,population=pop,
                                bounds=c(1e-4,Inf))
  } else design <- survey::calibrate(design,~xzf,population=pop.xz,
                                      bounds=c(1e-4,Inf))
  fit <- survey::svyglm(y~x+z,design=design,family=quasibinomial)
  ci <- confint(fit)
  cover <- parp>=ci[,1] & parp<=ci[,2]
  cbind(Coef=coef(fit),SE=summary(fit)$coefficients[,2],Cover=cover)
}

# Retained from consolidated paper1.R: fit.svy.separate.2x2x2 (source line 2349)
fit.svy.separate.2x2x2 <- function(parp,xz,Ny,Nx,Nz,nyx){
  old.parp <- if(exists("parp",.GlobalEnv,inherits=FALSE))
    get("parp",.GlobalEnv) else NULL
  on.exit(if(is.null(old.parp)) rm("parp",envir=.GlobalEnv) else
    assign("parp",old.parp,envir=.GlobalEnv),add=TRUE)
  assign("parp",parp,envir=.GlobalEnv)
  fits <- svy2JK(xz=xz,Ni=Ny,nijk=nyx,Nj=Nx,Nk=Nz)
  fit <- fits[,(ncol(fits)-2):ncol(fits),drop=FALSE]
  colnames(fit) <- c("Coef","SE","Cover")
  fit
}

# Retained from consolidated paper1.R: paper1.attempt.2x2x2 (source line 2362)
paper1.attempt.2x2x2 <- function(task,parp,ny,Nyx,Nxz,Nx,Nz,Ny,s,
                                 max.zero.rounds,xz){
  J <- nrow(xz)
  assign(".Random.seed",task$seed,envir=.GlobalEnv)
  assign("parp",parp,envir=.GlobalEnv); assign("J",J,envir=.GlobalEnv)
  assign("x",xz,envir=.GlobalEnv); assign("y",0:1,envir=.GlobalEnv)
  assign("Nx",Nx,envir=.GlobalEnv); assign("Nz",Nz,envir=.GlobalEnv)
  assign("Nxz",Nxz,envir=.GlobalEnv); assign("Ny",Ny,envir=.GlobalEnv)
  attempt.seed <- task$seed
  rep.start <- proc.time()["elapsed"]
  pcases <- as.numeric(plogis(cbind(1,xz)%*%parp))
  sample.run <- run.method(pop.gen(JK=J,Njk=Nxz,ni=ny,prob.real=pcases,
                                   real.pop=Nyx)$nijk)
  nyx <- sample.run$value
  assign("nyx",nyx,envir=.GlobalEnv)
  rep.results <- NULL
  add <- function(name,run)
    method.result(0,name,parp,run$value,run$elapsed,run$status,
                  run$error_message,run$warnings)

  cc.run <- run.method(cc2JK(parp=parp,x=xz,Ni=Ny,nijk=nyx))
  rep.results <- rbind(rep.results,add("cc",cc.run))
  param <- if(is.null(cc.run$value)) parp else cc.run$value[,"Coef"]
  p1x <- p1gx.logis(param,xz,intercept=TRUE)

  make.IS <- function(proposal){
    failure <- NULL
    start <- proc.time()["elapsed"]
    value <- tryCatch({
      q <- N1j.IS(s=s,N1_=Ny[2],N_jk=Nxz,nij=nyx,p1.j=p1x,
                  distr=proposal,max.zero.rounds=max.zero.rounds)
      list(IS=q,wt=(1/q$di)/sum(1/q$di))
    },complete_IS_rejection=function(e){failure <<- e; NULL})
    list(value=value,failure=failure,
         elapsed=unname(proc.time()["elapsed"]-start))
  }
  isb <- make.IS("binomial")
  if(!is.null(isb$failure)) return(list(success=FALSE,attempt=task$attempt,
    proposal="binomial",attempt_seed=attempt.seed,case_control_table=nyx,
    elapsed_time=unname(proc.time()["elapsed"]-rep.start),
    rejection_info=unclass(isb$failure)))
  ISb <- isb$value$IS; wtb <- isb$value$wt
  isb.run <- run.method(eMLE(param,xz,Ny,Nxz,nyx,ISb$N1j,s,wt=wtb))
  isb.run$elapsed <- isb.run$elapsed+isb$elapsed
  rep.results <- rbind(rep.results,add("eMLE_b",isb.run))

  ism <- make.IS("multinomial")
  if(!is.null(ism$failure)) return(list(success=FALSE,attempt=task$attempt,
    proposal="multinomial",attempt_seed=attempt.seed,case_control_table=nyx,
    elapsed_time=unname(proc.time()["elapsed"]-rep.start),
    rejection_info=unclass(ism$failure)))
  ism.run <- run.method(eMLE(param,xz,Ny,Nxz,nyx,ism$value$IS$N1j,s,
                             wt=ism$value$wt))
  ism.run$elapsed <- ism.run$elapsed+ism$elapsed
  rep.results <- rbind(rep.results,add("eMLE_m",ism.run))

  wake.run <- run.method(ATRUE2JK(param=param,x=xz,Ni=Ny,nijk=nyx,
                                  Nj=Nxz,apprx="binom"))
  rep.results <- rbind(rep.results,add("Wake_b",wake.run))
  wmcem.run <- run.method({
    if(is.null(wake.run$value)) stop("Wakefield failed")
    fit.wMCEM(param,parp,xz,Ny,nyx,ISb,wtb,s,wake.run$value)
  })
  rep.results <- rbind(rep.results,add("wMCEM",wmcem.run))
  ipf.margin <- c(ipf_2way(obscol=Nx,obsrow=Nz)$fitted.table)
  ipf.run <- run.method(fit.wMLE.2x2x2(param,parp,xz,Ny,ipf.margin,nyx))
  rep.results <- rbind(rep.results,add("wMLE_IPF_NxNz",ipf.run))
  joint.run <- run.method(fit.wMLE.2x2x2(param,parp,xz,Ny,Nxz,nyx,TRUE))
  rep.results <- rbind(rep.results,add("wMLE_Nxz",joint.run))
  rake.run <- run.method(fit.MCrake.2x2x2(param,parp,xz,Ny,nyx,ISb,wtb,inference=TRUE))
  rep.results <- rbind(rep.results,add("MCrake_wMLE",rake.run))
  sxz.run <- run.method(fit.svy.joint.2x2x2(parp,xz,Ny,Nxz,nyx,FALSE))
  rep.results <- rbind(rep.results,add("svy_XZ",sxz.run))
  syxz.run <- run.method(fit.svy.joint.2x2x2(parp,xz,Ny,Nxz,nyx,TRUE))
  rep.results <- rbind(rep.results,add("svy_YXZ_joint",syxz.run))
  sep.run <- run.method(fit.svy.separate.2x2x2(parp,xz,Ny,Nx,Nz,nyx))
  rep.results <- rbind(rep.results,add("svy_YXZ_separate",sep.run))

  diagnostics <- data.frame(requested_tables=s,
    retained_binomial=nrow(ISb$N1j),
    retained_multinomial=nrow(ism$value$IS$N1j),
    binomial_weight_sum=sum(wtb),multinomial_weight_sum=sum(ism$value$wt),
    binomial_replacement_rounds=ISb$rejection_info$replacement_rounds,
    multinomial_replacement_rounds=ism$value$IS$rejection_info$replacement_rounds,
    binomial_max_zero_rounds=ISb$rejection_info$max_consecutive_zero_rounds,
    multinomial_max_zero_rounds=
      ism$value$IS$rejection_info$max_consecutive_zero_rounds,
    attempt=task$attempt,sample_elapsed=sample.run$elapsed,
    replication_elapsed=unname(proc.time()["elapsed"]-rep.start))
  list(success=TRUE,attempt=task$attempt,attempt_seed=attempt.seed,
       sample=nyx,results=rep.results,diagnostics=diagnostics)
}

# Retained from consolidated paper1.R: run.paper1.2x2x2.resumable (source line 2456)
run.paper1.2x2x2.resumable <- function(spec,paths,resume=TRUE,stop.after=NULL){
  checkpoint <- if(resume) paper1.recover.checkpoint(paths$checkpoint) else NULL
  if(!resume && file.exists(paths$checkpoint))
    stop("Checkpoint exists and resume=FALSE; refusing to overwrite it.")
  state <- if(is.null(checkpoint)) paper1.empty.state(spec) else
    paper1.restore.state(checkpoint,spec)
  target <- if(is.null(stop.after)) spec$nsim else min(spec$nsim,stop.after)
  if(state$completed_replications>=target)
    return(paper1.checkpoint.object(state,spec))
  cl <- parallel::makePSOCKcluster(spec$workers)
  on.exit(parallel::stopCluster(cl),add=TRUE)
  parallel::clusterCall(cl,paper1.worker.load.2x2x2,code.path=code.path)
  run.start <- proc.time()["elapsed"]
  run.base.elapsed <- state$cumulative_elapsed
  args <- c(list(parp=spec$beta,ny=spec$sample_size,s=spec$s,
                 max.zero.rounds=spec$max.zero.rounds,xz=spec$x),
            spec$population[c("Nyx","Nxz","Nx","Nz","Ny")])
  while(state$completed_replications<target){
    batch.n <- min(spec$workers,target-state$completed_replications)
    plan <- paper1.make.tasks(state$next_attempt,state$next_attempt_seed,batch.n)
    job <- list(args=args)
    batch <- parallel::parLapply(cl,plan$tasks,function(task,job)
      do.call(paper1.attempt.2x2x2,c(list(task=task),job$args)),job=job)
    for(answer in batch){
      state$total_attempts <- answer$attempt
      if(!answer$success){
        answer$intended_replication <- state$completed_replications+1L
        state$discarded_attempts[[length(state$discarded_attempts)+1L]] <- answer
      } else{
        r <- state$completed_replications+1L
        answer$results$replication <- r
        answer$diagnostics$replication <- r
        state$results[[r]] <- answer$results
        state$diagnostics[[r]] <- answer$diagnostics
        state$samples[[r]] <- answer$sample
        state$replication_seeds[[r]] <- answer$attempt_seed
        state$completed_replications <- r
        if(r%%100L==0L || r==target || r==spec$nsim){
          discarded <- if(length(state$discarded_attempts))
            table(factor(vapply(state$discarded_attempts,
              function(z) z$proposal,""),
              levels=c("binomial","multinomial"))) else c(0L,0L)
          rows <- do.call(rbind,state$results)
          paper1.log(paths,"Scenario",spec$scenario_tag,
            "successes",r,"attempts",state$total_attempts,
            "IS discards binomial",discarded[1],"multinomial",discarded[2],
            "method errors",sum(rows$status=="error"),
            "finite estimates",sum(is.finite(rows$estimate)),
            "elapsed seconds",round(run.base.elapsed+
              unname(proc.time()["elapsed"]-run.start),2))
        }
      }
    }
    state$next_attempt <- plan$next_attempt
    state$next_attempt_seed <- plan$next_seed
    state$checkpoint_batches <- state$checkpoint_batches+1L
    state$cumulative_elapsed <- run.base.elapsed+
      unname(proc.time()["elapsed"]-run.start)
    paper1.write.state(state,spec,paths)
  }
  if(state$completed_replications>=spec$nsim)
    return(paper1.finalize.state(state,spec,paths))
  answer <- paper1.checkpoint.object(state,spec)
  answer$this_run_elapsed <- unname(proc.time()["elapsed"]-run.start)
  answer
}

# Retained from consolidated paper1.R: run.production.scenario (source line 2524)
run.production.scenario <- function(scenario, parp, ny, Nyx, Nx, Ny,
                                    nsim=1000, s=10000,
                                    max.zero.rounds=3){
  tag <- scenario$tag
  checkpoint.file <- file.path(production.path,
    paste0("paper1_2x4_prod_",tag,"_checkpoint.rds"))
  results.file <- file.path(production.path,
    paste0("paper1_2x4_prod_",tag,"_results.rds"))
  summary.file <- file.path(production.path,
    paste0("paper1_2x4_prod_",tag,"_summary.csv"))

  assign("parp",parp,envir=.GlobalEnv); assign("J",4,envir=.GlobalEnv)
  assign("x",1:4,envir=.GlobalEnv); assign("y",0:1,envir=.GlobalEnv)
  assign("Nx",Nx,envir=.GlobalEnv); assign("Ny",Ny,envir=.GlobalEnv)

  settings <- list(master_seed=1234, scenario=scenario$order, tag=tag,
    nsim=nsim, s=s, J=4, N=10000, x=1:4, y=0:1, sample_size=ny,
    beta=parp, methods=c("cc","eMLE_b","eMLE_m","Wake_b","wMCEM",
      "wMLE_Nx","MCrake_wMLE","svy_X","svy_YX"),
    multinomial_version="historical", MCEM_version="conditional_weights_louis", IS_calibration_version="corrected_fixed_weight_sandwich",
    ordinary_svy=FALSE, serial=TRUE,
    max.zero.rounds=max.zero.rounds,
    scenario_start_seed=.Random.seed)
  results <- vector("list",nsim); samples <- vector("list",nsim)
  diagnostics <- vector("list",nsim); replication_seeds <- vector("list",nsim)
  discarded.attempts <- list()
  run.start <- proc.time()["elapsed"]
  pcases <- as.numeric(plogis(parp %*% rbind(1,1:4)))

  # Resume only this run's own checkpoint; finished scenarios preserve the RNG handoff.
  cumulative.elapsed <- 0
  if(file.exists(checkpoint.file)) {
    previous <- readRDS(checkpoint.file)
    checkpoint <- previous
    if(!identical(previous$settings,settings) ||
       !identical(previous$population$Nyx,Nyx)) stop("Uniform checkpoint inputs/settings differ")
    r <- previous$completed_replications
    attempt <- previous$total_attempts
    if(r<0L || r>nsim || length(previous$samples)!=r) stop("Invalid uniform checkpoint")
    results <- split(previous$results,previous$results$replication)
    samples <- previous$samples
    replication_seeds <- previous$replication_seeds
    diagnostics <- split(previous$diagnostics,previous$diagnostics$replication)
    discarded.attempts <- previous$discarded_attempts
    assign(".Random.seed",previous$random_seed,envir=.GlobalEnv)
    if(!is.null(previous$cumulative_elapsed)) cumulative.elapsed <- previous$cumulative_elapsed
  } else r <- attempt <- 0L
  while(r < nsim){
    attempt <- attempt + 1L
    cat("Scenario",scenario$order,tag,"attempt",attempt,
        "successful replication",r+1L,"of",nsim,"\n")
    attempt.seed <- .Random.seed
    rep.start <- proc.time()["elapsed"]
    sample.run <- run.method(pop.gen(JK=4,Njk=Nx,ni=ny,prob.real=pcases,
                                     real.pop=Nyx)$nijk)
    nyx <- sample.run$value
    assign("nyx",nyx,envir=.GlobalEnv)
    rep.results <- NULL

    cc.run <- run.method(cc2JK(parp=parp,x=1:4,Ni=Ny,nijk=nyx))
    cc.fit <- cc.run$value
    rep.results <- rbind(rep.results,method.result(r,"cc",parp,cc.fit,
      cc.run$elapsed,cc.run$status,cc.run$error_message,cc.run$warnings))
    param <- if(is.null(cc.fit)) parp else cc.fit[,"Coef"]
    p1x <- p1gx.logis(param,1:4,intercept=TRUE)

    ISb <- NULL; wtb <- NULL
    isb.failure <- NULL
    isb.start <- proc.time()["elapsed"]
    isb.value <- tryCatch({
      q <- N1j.IS(s=s,N1_=Ny[2],N_jk=Nx,nij=nyx,p1.j=p1x,
                    distr="binomial",max.zero.rounds=max.zero.rounds)
      w <- (1/q$di)/sum(1/q$di)
      list(IS=q,wt=w)
    },complete_IS_rejection=function(e){isb.failure <<- e; NULL})
    isb.elapsed <- unname(proc.time()["elapsed"]-isb.start)
    if(!is.null(isb.failure)){
      discarded.attempts[[length(discarded.attempts)+1L]] <- list(
        attempt=attempt,intended_replication=r+1L,proposal="binomial",
        attempt_seed=attempt.seed,case_control_table=nyx,
        elapsed_time=unname(proc.time()["elapsed"]-rep.start),
        rejection_info=unclass(isb.failure))
      next
    }
    ISb <- isb.value$IS; wtb <- isb.value$wt
    isb.run <- run.method(eMLE(param,1:4,Ny,Nx,nyx,ISb$N1j,s,wt=wtb))
    isb.run$elapsed <- isb.run$elapsed + isb.elapsed
    isb.fit <- isb.run$value
    rep.results <- rbind(rep.results,method.result(r,"eMLE_b",parp,isb.fit,
      isb.run$elapsed,isb.run$status,isb.run$error_message,isb.run$warnings))

    ism.failure <- NULL
    ism.start <- proc.time()["elapsed"]
    ism.value <- tryCatch({
      q <- N1j.IS(s=s,N1_=Ny[2],N_jk=Nx,nij=nyx,p1.j=p1x,
                   distr="multinomial",max.zero.rounds=max.zero.rounds)
      w <- (1/q$di)/sum(1/q$di)
      list(IS=q,wt=w)
    },complete_IS_rejection=function(e){ism.failure <<- e; NULL})
    ism.elapsed <- unname(proc.time()["elapsed"]-ism.start)
    if(!is.null(ism.failure)){
      discarded.attempts[[length(discarded.attempts)+1L]] <- list(
        attempt=attempt,intended_replication=r+1L,proposal="multinomial",
        attempt_seed=attempt.seed,case_control_table=nyx,
        elapsed_time=unname(proc.time()["elapsed"]-rep.start),
        rejection_info=unclass(ism.failure))
      next
    }
    ism.run <- run.method(eMLE(param,1:4,Ny,Nx,nyx,ism.value$IS$N1j,s,
                               wt=ism.value$wt))
    ism.run$elapsed <- ism.run$elapsed + ism.elapsed
    ism.fit <- ism.run$value
    rep.results <- rbind(rep.results,method.result(r,"eMLE_m",parp,ism.fit,
      ism.run$elapsed,ism.run$status,ism.run$error_message,ism.run$warnings))

    r <- r + 1L
    rep.results$replication <- r
    replication_seeds[[r]] <- attempt.seed
    samples[[r]] <- nyx

    wake.run <- run.method(ATRUE2JK(param=param,x=1:4,Ni=Ny[2],nijk=nyx,
                                    Nj=Nx,apprx="binom"))
    wake.fit <- wake.run$value
    rep.results <- rbind(rep.results,method.result(r,"Wake_b",parp,wake.fit,
      wake.run$elapsed,wake.run$status,wake.run$error_message,wake.run$warnings))

    wmcem.run <- run.method({
      if(is.null(ISb)||is.null(wake.fit)) stop("Binomial IS or Wakefield failed")
      fit.wMCEM(param,parp,1:4,Ny,nyx,ISb,wtb,s,wake.fit)
    })
    rep.results <- rbind(rep.results,method.result(r,"wMCEM",parp,
      wmcem.run$value,wmcem.run$elapsed,wmcem.run$status,
      wmcem.run$error_message,wmcem.run$warnings))

    wnx.run <- run.method(fit.wMLE.Nx(param,parp,1:4,0:1,Ny,Nx,nyx))
    rep.results <- rbind(rep.results,method.result(r,"wMLE_Nx",parp,
      wnx.run$value,wnx.run$elapsed,wnx.run$status,wnx.run$error_message,
      wnx.run$warnings))

    mcrake.run <- run.method({
      if(is.null(ISb)) stop("Binomial IS failed")
      fit.MCrake(param,parp,1:4,0:1,Ny,nyx,ISb,wtb,inference=TRUE)
    })
    rep.results <- rbind(rep.results,method.result(r,"MCrake_wMLE",parp,
      mcrake.run$value,mcrake.run$elapsed,mcrake.run$status,
      mcrake.run$error_message,mcrake.run$warnings))

    svyx.run <- run.method(fit.svy.calibrated(parp,1:4,Ny,Nx,nyx,"X"))
    rep.results <- rbind(rep.results,method.result(r,"svy_X",parp,
      svyx.run$value,svyx.run$elapsed,svyx.run$status,svyx.run$error_message,
      svyx.run$warnings))
    svyyx.run <- run.method(fit.svy.calibrated(parp,1:4,Ny,Nx,nyx,"YX"))
    rep.results <- rbind(rep.results,method.result(r,"svy_YX",parp,
      svyyx.run$value,svyyx.run$elapsed,svyyx.run$status,
      svyyx.run$error_message,svyyx.run$warnings))

    results[[r]] <- rep.results
    diagnostics[[r]] <- data.frame(replication=r,requested_tables=s,
      retained_binomial=if(is.null(ISb)) NA_integer_ else nrow(ISb$N1j),
      retained_multinomial=nrow(ism.value$IS$N1j),
      binomial_weight_sum=if(is.null(wtb)) NA_real_ else sum(wtb),
      multinomial_weight_sum=sum(ism.value$wt),
      binomial_replacement_rounds=ISb$rejection_info$replacement_rounds,
      multinomial_replacement_rounds=ism.value$IS$rejection_info$replacement_rounds,
      binomial_max_zero_rounds=ISb$rejection_info$max_consecutive_zero_rounds,
      multinomial_max_zero_rounds=ism.value$IS$rejection_info$max_consecutive_zero_rounds,
      attempt=attempt,sample_elapsed=sample.run$elapsed,
      replication_elapsed=unname(proc.time()["elapsed"]-rep.start))
    checkpoint <- list(settings=settings,
      population=list(Nyx=Nyx,Nx=Nx,Ny=Ny),samples=samples[1:r],
      replication_seeds=replication_seeds[1:r],
      discarded_attempts=discarded.attempts,total_attempts=attempt,
      results=do.call(rbind,results[1:r]),
      diagnostics=do.call(rbind,diagnostics[1:r]),completed_replications=r,
      random_seed=.Random.seed,sessionInfo=sessionInfo(),
      cumulative_elapsed=cumulative.elapsed+unname(proc.time()["elapsed"]-run.start))
    saveRDS(checkpoint,checkpoint.file)
  }
  output <- checkpoint
  output$total_elapsed <- cumulative.elapsed+unname(proc.time()["elapsed"]-run.start)
  output$completed <- output$completed_replications==nsim
  output$summary <- summarise.results(output$results)
  saveRDS(output,results.file)
  write.csv(output$summary,summary.file,row.names=FALSE)
  output
}

# Retained from consolidated paper1.R: N1j.IS (source line 2694)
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

# Retained from consolidated paper1.R: paper1.worker.load (source line 2897)
paper1.worker.load <- function(code.path) {
  setwd(code.path)
  source(file.path(code.path,"paper1.R"),local=.GlobalEnv)
  paper1.setup(code.path)
  TRUE
}

# Retained from consolidated paper1.R: paper1.worker.load.2x2x2 (source line 2905)
paper1.worker.load.2x2x2 <- function(code.path) {
  setwd(code.path)
  source(file.path(code.path,"paper1.R"),local=.GlobalEnv)
  paper1.setup(code.path)
  TRUE
}

# Retained from consolidated paper1.R: run.paper1.2x4.uniform (source line 2915)
run.paper1.2x4.uniform <- function() {
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  eval(quote({
    production.path <- file.path(paper1.production.root(),"production")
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

# Retained from consolidated paper1.R: run.paper1.2x4.nonuniform (source line 2954)
run.paper1.2x4.nonuniform <- function() {
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  eval(quote({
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

# Retained from consolidated paper1.R: run.paper1.2x10.uniform (source line 3127)
run.paper1.2x10.uniform <- function() {
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  eval(quote({
family <- "2x10_uniform"
J <- 10; x <- 1:J; N <- 10000
s <- 10000; nsim <- 1000; workers <- 4
max.zero.rounds <- 3; master.seed <- 1234
scenarios <- list(
  list(order=1,tag="b02_n50", beta=c(-4.4,.2), ny=c(50,50)),
  list(order=2,tag="b02_n100",beta=c(-4.4,.2), ny=c(100,100)),
  list(order=3,tag="b12_n50", beta=c(-13,1.2), ny=c(50,50)),
  list(order=4,tag="b12_n100",beta=c(-13,1.2), ny=c(100,100)))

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

# Retained from consolidated paper1.R: run.paper1.2x10.nonuniform (source line 3260)
run.paper1.2x10.nonuniform <- function() {
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  eval(quote({
family <- "2x10_nonuniform"
J <- 10; x <- 1:J; N <- 10000
s <- 10000; nsim <- 1000; workers <- 4
max.zero.rounds <- 3; master.seed <- 1234
scenarios <- list(
  list(order=1,tag="b02_n50", beta=c(-4.4,.2), ny=c(50,50)),
  list(order=2,tag="b02_n100",beta=c(-4.4,.2), ny=c(100,100)),
  list(order=3,tag="b12_n50", beta=c(-13,1.2), ny=c(50,50)),
  list(order=4,tag="b12_n100",beta=c(-13,1.2), ny=c(100,100)))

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

# Retained from consolidated paper1.R: run.paper1.2x2x2 (source line 3404)
run.paper1.2x2x2 <- function() {
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  eval(quote({
    production.path <- file.path(paper1.production.root(),"production_2x2x2")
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
  }),envir=.GlobalEnv)
}

# Retained from consolidated paper1.R: paper1.output.methods (source line 4409)
paper1.output.methods <- function(family) {
  if(family=="2x2x2") return(paper1.2x2x2.methods())
  c("cc","eMLE_b","eMLE_m","Wake_b","wMCEM","wMLE_Nx",
    "MCrake_wMLE","svy_X","svy_YX")
}

# Retained from consolidated paper1.R: paper1.output.count (source line 4416)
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

# Retained from consolidated paper1.R: paper1.output.path (source line 4525)
paper1.output.path <- function(output.dir,name) {
  dir.create(output.dir,recursive=TRUE,showWarnings=FALSE)
  path <- file.path(output.dir,name)
  if(file.exists(path)) stop("Refusing to overwrite existing output: ",path)
  path
}

# Retained from consolidated paper1.R: paper1.output.latex (source line 4533)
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
    RMSE_betaN="RMSE",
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

# Retained from consolidated paper1.R: paper1.output.tables (source line 4575)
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
      tex <- paper1.output.latex(tab,methods,coefficient)
      label <- switch(family,`2x4_uniform`="tablesim242",`2x4_nonuniform`="tablesim242NUNIF",
        `2x10_uniform`="tablesim243",`2x10_nonuniform`="tablesim243NUNIF",
        `2x2x2`=paste0("tab:2x2x2-",coefficient))
      tex <- append(tex,paste0("\\label{",label,"}"),after=3)
      writeLines(tex,
        paper1.output.path(output.dir,paste0(stem,suffix,".tex")))
      if(family=="2x2x2") for(setting in c("b1","b2")) {
        split.tex <- paper1.output.latex(tab[tab$beta_setting==setting,],methods,coefficient)
        split.tex <- append(split.tex,paste0("\\label{",label,"-",setting,"}"),after=3)
        writeLines(split.tex,paper1.output.path(output.dir,paste0(stem,"_",setting,suffix,".tex")))
      }
    }
  }
  if(!is.null(output.dir)) write.csv(summary,paper1.output.path(output.dir,
    if(length(data$missing)) "paper1_summary_betaN_partial.csv" else "paper1_summary_betaN.csv"),row.names=FALSE,na="")
  tables
}


# Data acquisition only; the original reader and statistical routines are unchanged.
paper1.acquire.sinasc <- function(root, archive=NULL, download=TRUE) {
  url <- "https://s3.sa-east-1.amazonaws.com/ckan.saude.gov.br/SINASC/csv/SINASC_2024_csv.zip"
  expected <- "45d668372271af50fdb7bdd556be241b"
  verify <- function(path) {
    actual <- unname(tools::md5sum(path))
    if(is.na(actual) || actual!=expected)
      stop("SINASC 2024 MD5 mismatch: expected ",expected,"; obtained ",actual,
           ". File: ",path,". No reconstruction or replacement performed. See DATA_SOURCES.md.")
    if(!"SINASC_2024.csv" %in% unzip(path,list=TRUE)$Name)
      stop("Verified archive lacks SINASC_2024.csv: ",path)
    cat("SINASC 2024 verified:",path,"\nMD5:",actual,"\n")
    normalizePath(path,winslash="/",mustWork=TRUE)
  }
  if(is.null(archive) || !nzchar(archive)) archive <- Sys.getenv("SINASC_2024_ZIP","")
  if(nzchar(archive)) {
    if(!file.exists(archive)) stop("Specified SINASC archive does not exist: ",archive)
    return(verify(archive))
  }
  candidates <- file.path(root,c("inputs/raw/SINASC_2024_csv.zip","SINASC_2024_csv.zip"))
  found <- candidates[file.exists(candidates)]
  if(length(found)) return(verify(found[1]))
  if(!isTRUE(download)) stop("SINASC 2024 not found. Supply --sinasc2024=ZIP, set SINASC_2024_ZIP, or allow the official download.")
  path <- candidates[1]
  if(!dir.exists(dirname(path))) dir.create(dirname(path),recursive=TRUE)
  partial <- paste0(path,".part")
  if(file.exists(partial)) stop("An incomplete download exists: ",partial,
                               ". Inspect it before retrying; it will not be overwritten.")
  old <- options(timeout=max(3600,getOption("timeout",60)))
  on.exit(options(old),add=TRUE)
  manual <- paste0("\nOfficial download URL: ",url,
    "\nManual acquisition: open https://dadosabertos.saude.gov.br/dataset/sistema-de-informacao-sobre-nascidos-vivos-sinasc",
    "; select Nascidos Vivos - 2024 (8 May 2026), download the CSV ZIP unchanged,",
    " and save it as ",path,". Alternatively supply --sinasc2024=ZIP or SINASC_2024_ZIP.",
    " See DATA_SOURCES.md. Do not disable HTTPS verification.")
  cat("Downloading the original Ministry of Health SINASC 2024 archive:\n",url,"\n")
  status <- tryCatch(utils::download.file(url,partial,mode="wb",method="libcurl"),
    error=function(e) {
      if(file.exists(partial) && file.info(partial)$size==0) unlink(partial)
      stop("Official SINASC download failed: ",conditionMessage(e),manual)
    })
  if(!identical(as.integer(status),0L)) stop("SINASC download failed; inspect ",partial,manual)
  verify(partial)
  if(!file.rename(partial,path)) stop("Verified download could not be renamed: ",partial)
  normalizePath(path,winslash="/",mustWork=TRUE)
}

# Original fixed-application helper from sinasc_2024_rs_feasibility.R
read_population <- function() {
  data_url <- "https://s3.sa-east-1.amazonaws.com/ckan.saude.gov.br/SINASC/csv/SINASC_2024_csv.zip"
  zip_file <- Sys.getenv("SINASC_2024_ZIP", "")
  if(!nzchar(zip_file) || !file.exists(zip_file)) stop("Set SINASC_2024_ZIP to the existing official 2024 ZIP")
  zip_md5 <- unname(tools::md5sum(zip_file))
  # Pin the existing May 2026 release; do not silently substitute a new population.
  if (zip_md5 != "45d668372271af50fdb7bdd556be241b")
    stop("SINASC 2024 ZIP differs from the inspected release")
  read_csv <- function(...) {
    con <- unz(zip_file, "SINASC_2024.csv")
    on.exit(try(close(con), silent = TRUE))
    read.csv(con, sep = ";", check.names = FALSE, ...)
  }
  needed <- c("CODMUNRES", "PESO", "SEMAGESTAC", "GESTACAO", "GRAVIDEZ",
              "ESCMAE", "ESCMAE2010", "ESCMAEAGR1", "SERIESCMAE", "IDADEMAE",
              "QTDFILVIVO", "QTDFILMORT", "QTDGESTANT", "QTDPARTNOR",
              "QTDPARTCES", "PARIDADE", "RACACORMAE")
  header <- names(read_csv(nrows = 1, colClasses = "character"))
  stopifnot(all(needed %in% header))
  classes <- ifelse(header %in% needed, "character", "NULL")
  dn <- read_csv(colClasses = classes, na.strings = "", strip.white = TRUE)
  dn <- dn[!is.na(dn$CODMUNRES) & substr(dn$CODMUNRES, 1, 2) == "43", ]
  cat("Source:", data_url, "\nZIP MD5:", zip_md5, "\nRS residents:", nrow(dn), "\n")
  dn
}

# Original fixed-application helper from sinasc_2024_rs_feasibility.R
as_number <- function(x) suppressWarnings(as.numeric(x))

# Original fixed-application helper from sinasc_2024_rs_feasibility.R
valid_count <- function(x) {
  z <- as_number(x)
  !is.na(z) & z >= 0 & z <= 98 & z == floor(z)
}

# Original fixed-application helper from sinasc_2024_rs_feasibility.R
frequency_table <- function(x, y) {
  x <- as.character(x)
  x[is.na(x) | !nzchar(trimws(x))] <- "Missing/blank"
  n <- table(x)
  cases <- tapply(y, x, sum)
  data.frame(category = names(n), N = as.integer(n), percent = 100 * as.numeric(n)/length(y),
             cases = as.numeric(cases[names(n)]), row.names = NULL)
}

# Original fixed-application helper from sinasc_2024_rs_feasibility.R
with_unknown <- function(x, levels) {
  x <- as.character(x)
  x[is.na(x)] <- "Unknown/missing"
  factor(x, levels = c(levels, "Unknown/missing"))
}

# Original fixed-application helper from sinasc_2024_rs_feasibility.R
make_categories <- function(d) {
  education <- as_number(d$ESCMAE2010)
  d$educ_3 <- with_unknown(ifelse(education %in% 0:2, "Primary or less",
    ifelse(education == 3, "Secondary", ifelse(education %in% 4:5, "Higher", NA))),
    c("Secondary", "Primary or less", "Higher"))
  d$educ_4 <- with_unknown(ifelse(education %in% 0:1, "None/primary I",
    ifelse(education == 2, "Primary II", ifelse(education == 3, "Secondary",
    ifelse(education %in% 4:5, "Higher", NA)))),
    c("Secondary", "None/primary I", "Primary II", "Higher"))
  age <- as_number(d$IDADEMAE)
  age[is.na(age) | age < 0 | age >= 99 | age != floor(age)] <- NA
  d$age_cat <- with_unknown(cut(age, c(-Inf, 19, 34, Inf),
    labels = c("<20", "20-34", "35+")), c("20-34", "<20", "35+"))
  previous_live <- as_number(d$QTDFILVIVO)
  previous_live[!valid_count(d$QTDFILVIVO)] <- NA
  d$parity_cat <- with_unknown(cut(previous_live, c(-Inf, 0, 2, Inf),
    labels = c("0", "1-2", "3+")), c("0", "1-2", "3+"))
  race <- as_number(d$RACACORMAE)
  d$race_cat <- with_unknown(factor(ifelse(race %in% 1:5, race, NA),
    levels = 1:5, labels = c("White", "Black", "Asian/Amarela", "Parda", "Indigenous")),
    c("White", "Black", "Asian/Amarela", "Parda", "Indigenous"))
  d
}

# Original fixed-application helper from sinasc_2024_rs_feasibility.R
cell_counts <- function(d, variables) {
  tab <- as.data.frame(table(d[, variables, drop = FALSE]), responseName = "N")
  case_tab <- as.data.frame(table(d[d$Y == 1, variables, drop = FALSE]),
                            responseName = "cases")
  stopifnot(identical(tab[, variables], case_tab[, variables]))
  tab$cases <- case_tab$cases
  tab$noncases <- tab$N - tab$cases
  tab$flag <- ifelse(tab$N == 0, "ZERO", ifelse(tab$N < 5, "N<5",
    ifelse(tab$N < 20, "N<20", ifelse(tab$cases < 5 | tab$noncases < 5,
                                      "outcome cell<5", ""))))
  stopifnot(sum(tab$N) == nrow(d), sum(tab$cases) == sum(d$Y))
  tab
}

# Original fixed-application helper from sinasc_2024_rs_feasibility.R
fit_population <- function(d, variables, handling) {
  unknown <- sapply(d[, variables, drop = FALSE], function(x) x == "Unknown/missing")
  complete <- rowSums(unknown) == 0
  if (handling == "Complete-case") d <- d[complete, ]
  d <- droplevels(d)
  fit <- glm(reformulate(variables, "Y"), data = d, family = binomial(),
             na.action = na.fail, control = glm.control(maxit = 50))
  sm <- summary(fit)$coefficients
  low <- sm[, 1] - qnorm(.975) * sm[, 2]
  high <- sm[, 1] + qnorm(.975) * sm[, 2]
  estimates <- data.frame(term = rownames(sm), beta = sm[, 1], SE = sm[, 2],
    beta_low = low, beta_high = high, OR = exp(sm[, 1]),
    OR_low = exp(low), OR_high = exp(high), row.names = NULL)
  cat("N fitted:", nobs(fit), "; excluded:", length(complete)-nobs(fit),
      "; cases fitted:", sum(d$Y), "; complete-case N:", sum(complete),
      "; missing-required union:", sum(!complete), "\n")
  cat("Converged:", fit$converged, "; rank:", fit$rank, "/", length(coef(fit)),
      "; fitted range:", range(fitted(fit)), "\n")
  print(estimates, row.names = FALSE, digits = 4)
  list(fit = fit, estimates = estimates, complete_N = sum(complete))
}

paper1.application.samples <- function(raw_zip, outcomes="LBW") {
  old <- Sys.getenv("SINASC_2024_ZIP",unset=NA_character_)
  on.exit(if(is.na(old)) Sys.unsetenv("SINASC_2024_ZIP") else Sys.setenv(SINASC_2024_ZIP=old),add=TRUE)
  Sys.setenv(SINASC_2024_ZIP=normalizePath(raw_zip,winslash="/",mustWork=TRUE))
  data_url <- "https://s3.sa-east-1.amazonaws.com/ckan.saude.gov.br/SINASC/csv/SINASC_2024_csv.zip"
dn <- read_population()
weight <- as_number(dn$PESO)
gest <- as_number(dn$SEMAGESTAC)
# Positive recorded gram weights; 0 and 9999 are invalid/unknown, not cases.
valid_weight <- !is.na(weight) & weight > 0 & weight < 9999 & weight == floor(weight)
valid_gest <- !is.na(gest) & gest > 0 & gest < 99 & gest == floor(gest)
singleton <- !is.na(dn$GRAVIDEZ) & dn$GRAVIDEZ == "1"
populations <- list(LBW = dn[singleton & valid_weight, ],
                    TLBW = dn[singleton & valid_weight & valid_gest & gest >= 37, ])
if(!length(outcomes) || anyDuplicated(outcomes) || any(!outcomes %in% names(populations)))
  stop("Unknown or duplicate application outcome")
populations <- populations[outcomes]
# One prespecified draw per population. No seed search, redraw, or estimator call.
seeds <- c(LBW = 20260916L, TLBW = 20260917L)
RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
model_formula <- Y ~ educ_3 + age_cat + parity_cat
variables <- c("educ_3", "age_cat", "parity_cat")
application <- list()
cat("\nConcise console summary: one 250/250 draw per population\n",
    "RNG: Mersenne-Twister / Inversion / Rejection; R version:", R.version.string, "\n",
    "References: secondary education, age 20-34, previous live births 0.\n",
    "Very sparse means count 1-4; zero counts are reported separately.\n")
for (p in names(populations)) {
  d <- make_categories(populations[[p]])
  complete <- rowSums(sapply(d[, variables, drop = FALSE],
                             function(x) x == "Unknown/missing")) == 0
  d <- droplevels(d[complete, ])
  d$Y <- as.integer(as_number(d$PESO) < 2500)
  d <- d[, c("Y", variables)]
  model_contrasts <- lapply(d[, variables, drop = FALSE],
                            function(v) contr.treatment(levels(v), base = 1))
  stopifnot(nrow(d) == if (p == "LBW") 108733L else 96111L,
            sum(d$Y) == if (p == "LBW") 9187L else 3329L)
  # The census fit supplies only the validation target, never estimation inputs.
  population_fit <- glm(model_formula, data = d, family = binomial(),
    contrasts = model_contrasts, na.action = na.fail, control = glm.control(maxit = 50))
  beta_N <- coef(population_fit)
  Ny <- as.numeric(table(factor(d$Y, levels = 0:1)))
  names(Ny) <- c("noncases", "cases")
  covariate_margin <- table(d[, variables, drop = FALSE])
  Nx <- as.numeric(covariate_margin)
  profile_grid <- expand.grid(lapply(d[, variables, drop = FALSE], levels),
                              KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  for (v in variables) profile_grid[[v]] <- factor(profile_grid[[v]], levels = levels(d[[v]]))
  x <- model.matrix(~ educ_3 + age_cat + parity_cat, data = profile_grid,
                    contrasts.arg = model_contrasts)[, -1, drop = FALSE]
  # Sample indices follow the pinned CSV's original record order.
  set.seed(seeds[[p]])
  case_pool <- which(d$Y == 1)
  control_pool <- which(d$Y == 0)
  take <- c(case_pool[sample.int(length(case_pool), 250L, replace = FALSE)],
            control_pool[sample.int(length(control_pool), 250L, replace = FALSE)])
  sample_data <- d[take, , drop = FALSE]
  nyx <- cbind(
    noncases = as.numeric(table(sample_data[sample_data$Y == 0, variables, drop = FALSE])),
    cases = as.numeric(table(sample_data[sample_data$Y == 1, variables, drop = FALSE])))
  # Only observed sample rows, Ny, Nx, and the profile design are estimation inputs.
  observed <- list(sample_data = sample_data, nyx = nyx, Ny = Ny, Nx = Nx,
                   x = x, profile_grid = profile_grid)
  stopifnot(length(unique(take)) == 500L,
    identical(as.numeric(colSums(nyx)), c(250, 250)),
    is.numeric(Ny), is.numeric(Nx), is.numeric(nyx), is.numeric(x),
    length(Ny) == 2L, length(Nx) == 27L,
    identical(dim(nyx), c(27L, 2L)), identical(dim(x), c(27L, 6L)),
    all(rowSums(nyx) <= Nx), sum(Nx) == sum(Ny),
    all(Nx[Nx == 0] == 0), all(nyx[Nx == 0, ] == 0),
    qr(cbind(1, x))$rank == 7L,
    identical(colnames(x), names(beta_N)[-1]))
  sample_fit <- glm(model_formula, data = sample_data, family = binomial(),
    contrasts = model_contrasts, na.action = na.fail, control = glm.control(maxit = 50))
  b <- coef(sample_fit)
  se <- sqrt(diag(vcov(sample_fit)))
  estimates <- data.frame(term = names(b), beta_CC = as.numeric(b), SE_CC = as.numeric(se),
    OR_CC = exp(b), OR_low = exp(b - qnorm(.975)*se),
    OR_high = exp(b + qnorm(.975)*se), beta_N = as.numeric(beta_N), row.names = NULL)
  cat("\n", p, ": seed=", seeds[[p]], "; confirmed cases=250, controls=250;\n",
      "Ny=(", Ny[1], ",", Ny[2], "); sum(Nx)=", sum(Nx), "\n", sep = "")
  for (outcome in c("cases", "noncases")) {
    counts <- nyx[, outcome]
    cat(outcome, ": represented profiles=", sum(counts > 0), "/27; zero cells=",
        sum(counts == 0), "; count 1-4 cells=", sum(counts >= 1 & counts <= 4), "\n", sep = "")
  }
  cat("Across all 54 sample cells: zero=", sum(nyx == 0), "; count 1-4=",
      sum(nyx >= 1 & nyx <= 4), "; profiles absent from both groups=",
      sum(rowSums(nyx) == 0), "\n", sep = "")
  cat("Ordinary case-control GLM: converged=", sample_fit$converged,
      "; rank=", sample_fit$rank, "/7; population GLM converged=", population_fit$converged,
      "; no redraw performed.\n", sep = "")
  print(estimates, row.names = FALSE, digits = 5)
  cat("Shape checks passed: numeric Ny length 2, Nx length 27, nyx 27x2\n",
      "(columns noncases, cases), and x 27x6, with matching profile order.\n",
      "Full 27-profile input is NOT numerically safe for existing lt(): two Nx=0\n",
      "terms evaluate 0*log(0) to NaN. The existing pilot omits zero-Nx profiles.\n",
      "Its compatible active view is Nx length 25, nyx 25x2, x 25x6, same Ny;\n",
      "the omitted outcome cells are necessarily zero. No methodology modified.\n")
  active <- Nx > 0
  stopifnot(sum(active) == 25L, qr(cbind(1, x[active, , drop = FALSE]))$rank == 7L)
  application[[p]] <- list(seed = seeds[[p]], RNG = RNGkind(), observed = observed,
    active = active, beta_N = beta_N, estimates = estimates)
}
  application
}


# Portable entry points and output assembly. Statistical fits above retain
# their original implementations and settings.
paper1.setup <- function(code.path) {
  code.path <- normalizePath(code.path,winslash="/",mustWork=TRUE)
  if(!file.exists(file.path(code.path,"paper1.R"))) stop("paper1.R is missing from root")
  for(package in c("matrixStats","survey","MASS"))
    if(!requireNamespace(package,quietly=TRUE)) stop("Required package missing: ",package)
  assign("code.path",code.path,envir=.GlobalEnv)
  library(matrixStats)
  library(survey)
  library(MASS)
  invisible(code.path)
}

paper1.production.root <- function() {
  root <- getOption("paper1.authorized.output")
  if(is.null(root)) stop("Call paper1.run.full() with explicit root and output.dir")
  root
}

paper1.run.full <- function(root,output.dir,authorize=FALSE,resume=FALSE) {
  if(!isTRUE(authorize)) stop("Full simulations require authorize=TRUE")
  paper1.setup(root)
  if(!requireNamespace("gmp",quietly=TRUE)) stop("Package 'gmp' is required for final exact table counts; install it before starting production")
  if(dir.exists(output.dir) && !resume) stop("Use a new output directory or resume=TRUE")
  if(!dir.exists(output.dir) && !dir.create(output.dir,recursive=TRUE)) stop("Cannot create output directory")
  old <- options(paper1.authorized.output=normalizePath(output.dir,winslash="/"))
  on.exit(options(old),add=TRUE)
  run.paper1.2x4.uniform()
  run.paper1.2x4.nonuniform()
  run.paper1.2x10.uniform()
  run.paper1.2x10.nonuniform()
  run.paper1.2x2x2()
  saveRDS(sessionInfo(),file.path(output.dir,"sessionInfo.rds"))
  invisible(output.dir)
}

paper1.simulation.outputs <- function(production.dir,output.dir) {
  if(dir.exists(output.dir)) stop("Choose a new output directory")
  directories <- c(`2x4_uniform`="production",`2x4_nonuniform`="production_2x4_nonuniform",
    `2x10_uniform`="production_2x10_uniform",`2x10_nonuniform`="production_2x10_nonuniform",
    `2x2x2`="production_2x2x2")
  summaries <- boxes <- failures <- list()
  for(family in names(directories)) {
    paths <- list.files(file.path(production.dir,directories[family]),"_results[.]rds$",full.names=TRUE)
    expected <- if(family=="2x2x2") 16L else 4L
    if(length(paths)!=expected) stop("Expected ",expected," completed scenario files for ",family)
    for(path in paths) {
      z <- readRDS(path)
      if(!isTRUE(z$completed) || z$completed_replications!=1000L) stop("Incomplete scenario: ",path)
      p <- z$population; nx <- rowSums(p$Nyx); ny <- colSums(p$Nyx)
      x <- z$settings$x
      if(family=="2x2x2") x <- p$xz
      reference <- glm.fit(cbind(1,x),cbind(p$Nyx[,2],p$Nyx[,1]),family=binomial())$coefficients
      tag <- if(is.null(z$settings$scenario_tag)) z$settings$tag else z$settings$scenario_tag
      counts <- vapply(z$samples,function(n) as.character(paper1.output.count(nx,ny[2],n)),character(1))
      # Exact integers are retained as strings; summary order uses their lengths.
      ordered <- counts[order(nchar(counts),counts)]
      indices <- c(floor((length(ordered)+1)/2),ceiling((length(ordered)+1)/2))
      middle <- as.character((gmp::as.bigq(ordered[indices[1]])+gmp::as.bigq(ordered[indices[2]]))/2)
      for(j in seq_along(reference)) for(method in paper1.output.methods(family)) {
        a <- z$results[z$results$beta_index==j-1L & z$results$method==method,,drop=FALSE]
        if(nrow(a)!=1000L || anyDuplicated(a$replication)) stop("Incomplete method records: ",path," / ",method)
        ok <- is.finite(a$estimate); ok.se <- is.finite(a$SE); valid <- ok & ok.se
        err <- a$estimate[ok]-reference[j]
        infeasible <- grepl("Infeasible IS calibration",a$error_message,fixed=TRUE)
        row <- data.frame(family=family,scenario=tag,beta_setting=sub("_n(25|50|100)$","",tag),
          sample_controls=z$settings$sample_size[1],sample_cases=z$settings$sample_size[2],
          coefficient=c("intercept","betaX","betaZ")[j],beta_index=j-1L,reference="betaN",
          betaN=reference[j],beta0=z$settings$beta[j],
          generating_betaX=z$settings$beta[2],generating_betaZ=if(family=="2x2x2") z$settings$beta[3] else NA_real_,
          target_rho=if(family=="2x2x2") p$target_rho else NA_real_,
          realized_binary_correlation=if(family=="2x2x2") p$realized_binary_correlation else NA_real_,
          method=method,mean_estimate=if(any(ok)) mean(a$estimate[ok]) else NA_real_,
          signed_bias=if(any(ok)) mean(err) else NA_real_,empirical_SD=if(sum(ok)>1) sd(a$estimate[ok]) else NA_real_,
          MSE=if(any(ok)) mean(err^2) else NA_real_,RMSE=if(any(ok)) sqrt(mean(err^2)) else NA_real_,
          mean_SE=if(any(ok.se)) mean(a$SE[ok.se]) else NA_real_,median_SE=if(any(ok.se)) median(a$SE[ok.se]) else NA_real_,
          Wald_coverage=if(any(valid)) mean(abs(a$estimate[valid]-reference[j])<=qnorm(.975)*a$SE[valid]) else NA_real_,
          intended_replications=1000L,finite_estimates=sum(ok),finite_SE=sum(is.finite(a$SE)),
          finite_intervals=sum(valid),coverage_denominator=sum(valid),mean_time=mean(a$elapsed_time,na.rm=TRUE),median_time=median(a$elapsed_time,na.rm=TRUE),
          population_cases=ny[2],admissible_tables_median=middle,admissible_tables_minimum=ordered[1],
          admissible_tables_maximum=tail(ordered,1),importance_sampling_s=z$settings$s,source_result=basename(path),
          numerical_failures=sum(!ok & !infeasible),infeasible_calibrations=sum(infeasible))
        summaries[[length(summaries)+1L]] <- row
        if(j>1L) boxes[[length(boxes)+1L]] <- data.frame(family=family,scenario=tag,
          coefficient=row$coefficient,method=method,replication=a$replication,estimate=a$estimate,betaN=reference[j])
        failures[[length(failures)+1L]] <- cbind(family=family,scenario=tag,a)
      }
    }
  }
  summary <- do.call(rbind,summaries)
  box <- do.call(rbind,boxes)
  dir.create(output.dir,recursive=TRUE)
  dir.create(file.path(output.dir,"tables"));dir.create(file.path(output.dir,"plots"))
  tables <- paper1.output.tables(list(summary=summary,missing=character()),file.path(output.dir,"tables"))
  write.csv(summary,file.path(output.dir,"simulation_summary_betaN.csv"),row.names=FALSE,na="")
  write.csv(box,file.path(output.dir,"boxplot_source_estimates.csv"),row.names=FALSE,na="")
  write.csv(do.call(rbind,failures),file.path(output.dir,"method_replication_records.csv"),row.names=FALSE,na="")
  paper1.simulation.figures(box,file.path(output.dir,"plots"))
  invisible(list(summary=summary,tables=tables))
}

# Plot only saved numerical estimates. No generating-parameter reference line.
paper1.simulation.figures <- function(box,output.dir) {
  required <- c("family","scenario","method","estimate","betaN")
  if(!all(required %in% names(box))) stop("Saved boxplot data lack required columns")
  if(!"coefficient" %in% names(box)) {
    if(any(box$family=="2x2x2")) stop("Two-covariate boxplot data must identify the coefficient")
    # The transferred one-covariate CSV stores only its single slope.
    box$coefficient <- "betaX"
  }
  dir.create(output.dir,recursive=TRUE,showWarnings=FALSE)
  for(family in unique(box$family)) for(tag in unique(box$scenario[box$family==family]))
    for(coefficient in unique(box$coefficient[box$family==family])) {
      a <- box[box$family==family & box$scenario==tag & box$coefficient==coefficient,,drop=FALSE]
      methods <- paper1.output.methods(family)
      values <- lapply(methods,function(m) a$estimate[a$method==m & is.finite(a$estimate)])
      name <- if(family=="2x2x2") paste0(tag,"_",coefficient,"_historical_extension_full.pdf") else
        paste0("supp_boxplot_",family,"_",tag,".pdf")
      path <- file.path(output.dir,name)
      if(file.exists(path)) stop("Refusing to overwrite figure: ",path)
      pdf(path,width=8,height=6)
      tryCatch({
        par(mar=c(8,4,1,1),cex.axis=.9)
        boxplot(values,names=methods,las=2,outline=FALSE,ylab=coefficient,main="")
        abline(h=unique(a$betaN),col="#0072B2",lwd=2,lty=2)
      },finally=dev.off())
    }
  joint <- box[box$family=="2x2x2",,drop=FALSE]
  if(nrow(joint)) for(setting in c("b1","b2")) for(coefficient in c("betaX","betaZ")) {
    a <- joint[startsWith(joint$scenario,paste0(setting,"_")) & joint$coefficient==coefficient,,drop=FALSE]
    if(!nrow(a)) next
    tags <- unique(a$scenario)
    tags <- tags[order(match(sub(".*_(rho[^_]+)_.*","\\1",tags),c("rho0","rho05","rho075","rho09")),
                       as.integer(sub(".*_n","",tags)))]
    path <- file.path(output.dir,paste0("boxplots_2x2x2_",setting,"_",coefficient,".pdf"))
    if(file.exists(path)) stop("Refusing to overwrite figure: ",path)
    pdf(path,width=14,height=15)
    tryCatch({
      par(mfrow=c(4,2),mar=c(8,4,2,1),cex.axis=.8)
      for(i in seq_along(tags)) {
        b <- a[a$scenario==tags[i],,drop=FALSE]
        methods <- paper1.output.methods("2x2x2")
        values <- lapply(methods,function(m) b$estimate[b$method==m & is.finite(b$estimate)])
        boxplot(values,names=methods,las=2,outline=FALSE,ylab=coefficient,main="")
        abline(h=unique(b$betaN),col="#0072B2",lwd=2,lty=2)
        mtext(paste0("(",letters[i],") ",tags[i]),side=3,adj=0,cex=.8)
      }
    },finally=dev.off())
  }
  invisible(output.dir)
}

# Optional rebuild from the transferred, already completed numerical summaries.
# These are never inputs to paper1.run.full(). The 2x2x2 numeric summaries were
# not included in the supplied asset archive; its existing PDFs/TeX are retained.
paper1.reference.outputs <- function(input.dir,output.dir) {
  if(dir.exists(output.dir)) stop("Choose a new output directory")
  s <- file.path(input.dir,"tables","simulation_summary_betaN.csv")
  b <- file.path(input.dir,"plots","boxplot_source_estimates.csv.gz")
  if(!all(file.exists(c(s,b)))) stop("Missing saved summary or boxplot source CSV")
  dir.create(output.dir,recursive=TRUE)
  summary <- read.csv(s,stringsAsFactors=FALSE)
  tables <- paper1.output.tables(list(summary=summary,missing=character()),file.path(output.dir,"tables"))
  paper1.simulation.figures(read.csv(b,stringsAsFactors=FALSE),file.path(output.dir,"plots"))
  invisible(tables)
}

# Application inference stays in the original method functions. This adapter
# records their outputs and failures without replacing inference calculations.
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

# Consolidate completed application objects. No model fit, random draw or import.
# Keep the documented CC-based, s=10000 runs as the main numerical configuration;
# all other seeds/proposals remain separate sensitivity records, never averaged.
paper1.consolidate.lbw <- function(output.dir,
    root=get("code.path",envir=.GlobalEnv),
    checks.dir=file.path(root,"inputs","lbw_is_completed_20261119"),
    wmcem.file=file.path(root,"results","lbw_wmcem_20261119_144034","LBW_wMCEM_run.rds")) {
  if(dir.exists(output.dir)) stop("Choose a new consolidation directory")
  input.dir <- file.path(root,"inputs")
  base.file <- file.path(root,"application_fits","application_results.rds")
  b.id <- "binomial_original_s10000_seed2026091801"
  required <- c(base.file,file.path(input.dir,"sinasc_M1_fixed_application.rds"),
    file.path(checks.dir,paste0(b.id,".rds")),file.path(checks.dir,paste0(b.id,"_proposal.rds")),
    file.path(checks.dir,"run_inputs.rds"),file.path(checks.dir,"wake_proposal_inputs.rds"))
  if(!all(file.exists(required))) stop("Missing completed input: ",paste(required[!file.exists(required)],collapse=", "))
  frozen <- readRDS(file.path(input.dir,"sinasc_M1_fixed_application.rds"))
  base <- readRDS(base.file);a <- frozen$LBW;o <- a$observed;k <- o$Nx>0
  restored <- readRDS(file.path(checks.dir,paste0(b.id,".rds")))
  proposal <- readRDS(file.path(checks.dir,paste0(b.id,"_proposal.rds")))
  original <- paper1.original.application.sampler()
  stopifnot(identical(base$samples,frozen),identical(restored$sample,a),
    identical(readRDS(file.path(checks.dir,"run_inputs.rds"))$sample,a),
    identical(readRDS(file.path(checks.dir,"wake_proposal_inputs.rds"))$sample,a),
    restored$seed==2026091801L,restored$s==10000L,restored$run$status=="ok",
    identical(unname(proposal$source_md5),original$md5))
  param <- a$estimates$beta_CC;param[1] <- param[1]-log(o$Ny[1]/o$Ny[2])
  stopifnot(isTRUE(all.equal(restored$param,param,tolerance=1e-14)),
    isTRUE(all.equal(restored$p1.j,p1gx.logis(param,o$x[k,,drop=FALSE]),tolerance=1e-14)),
    all(rowSums(proposal$proposal$N1j)==o$Ny[2]),
    all(proposal$proposal$N_jk==matrix(o$Nx[k],10000,sum(k),byrow=TRUE)))
  complete <- base
  complete$historical_LBW_binomial_failure <- base$results$LBW$eMLE_b
  complete$historical_settings <- base$settings
  complete$results$LBW$eMLE_b <- restored$run
  complete$results$LBW$eMLE_b$source <- b.id
  complete$results$LBW$eMLE_b$current_status <- "Returned with original sampler; IS inference remains numerically unreliable"
  if(!file.exists(wmcem.file)) stop("Missing completed LBW wMCEM run: ",wmcem.file)
  wmcem <- readRDS(wmcem.file)
  wmcem.config <- readRDS(file.path(dirname(wmcem.file),"run_configuration.rds"))
  wmcem.saved <- readRDS(file.path(dirname(wmcem.file),"application_results_consolidated.rds"))
  stopifnot(identical(wmcem.saved$samples,frozen),
    identical(wmcem.saved$results$LBW$wMCEM$value,wmcem$value),
    identical(wmcem.saved$results$LBW$eMLE_b$value,restored$run$value),
    identical(wmcem.saved$results$LBW$Wake_b$value,base$results$LBW$Wake_b$value),
    wmcem.config$proposal_seed==2026091801L,wmcem.config$s==10000L,
    identical(wmcem.config$initial,base$results$LBW$Wake_b$value[,"Coef"]),
    !is.null(wmcem$value))
  complete$historical_LBW_wMCEM_failure <- base$results$LBW$wMCEM
  complete$results$LBW$wMCEM <- wmcem
  complete$results$LBW$wMCEM$current_status <- "Saved wMCEM on recovered binomial bank; Monte Carlo limitations retained"
  complete$settings$samplers <- list(LBW=list(
    eMLE_b=list(implementation="unchanged original R/N1j.IS",md5=original$md5),
    eMLE_m="existing embedded guarded sampler; saved seed 2026091802"),
                                    TLBW="existing embedded guarded sampler")
  complete$provenance <- list(stage="saved-result consolidation, 19 November 2026",
    base=basename(base.file),LBW_binomial=b.id,source_md5=original$md5,
    LBW_wMCEM="results/lbw_wmcem_20261119_144034/LBW_wMCEM_run.rds",
    new_fits=FALSE,new_random_draws=FALSE,mixture_proposal="not implemented; parked by author")
  files <- list.files(checks.dir,"^(binomial|multinomial)_.*[.]rds$",full.names=TRUE)
  files <- files[!grepl("_proposal[.]rds$",files)]
  sensitivity <- setNames(lapply(files,readRDS),sub("[.]rds$","",basename(files)))
  complete$LBW_computational_sensitivity <- sensitivity
  rows <- list()
  extract <- function(id,method,configuration,seed,s,fit) {
    if(is.null(fit)) return(NULL)
    se <- fit[,intersect(c("SE","SEu"),colnames(fit))[1]];b <- fit[,"Coef"]
    data.frame(run=id,method=method,proposal=configuration,seed=seed,requested=s,
      term=a$estimates$term,beta_N=a$beta_N,estimate=b,SE=se,
      CI_low=b-1.96*se,CI_high=b+1.96*se,OR=exp(b),OR_low=exp(b-1.96*se),OR_high=exp(b+1.96*se),
      interpretation=if(method=="Wake_b")"Saved binomial approximation" else "IS numerical result; accuracy not established",row.names=NULL)
  }
  rows[["Wake"]] <- extract("Wake_saved_20261118","Wake_b","Binomial approximation",NA,NA,base$results$LBW$Wake_b$value)
  rows[["m_original"]] <- extract("multinomial_saved_20261118","eMLE_m","CC based",2026091802L,10000L,base$results$LBW$eMLE_m$value)
  for(id in names(sensitivity)) {
    r <- sensitivity[[id]];fit <- if(!is.null(r$run)) r$run$value else r$fit
    method <- if(startsWith(id,"binomial")) "eMLE_b" else "eMLE_m"
    configuration <- if(grepl("WakeProposal",id,fixed=TRUE)) "Wake centred" else "CC based"
    rows[[id]] <- extract(id,method,configuration,r$seed,r$s,fit)
  }
  comparison <- do.call(rbind,rows)
  stopifnot(nrow(comparison)==77L)
  recorded <- read.csv(file.path(checks.dir,"all_lbw_coefficient_comparisons.csv"),stringsAsFactors=FALSE)
  key <- function(z) paste(z$run,z$term,sep="|")
  recorded <- recorded[match(key(comparison),key(recorded)),]
  fields <- c("estimate","SE","CI_low","CI_high","OR","OR_low","OR_high")
  agreement <- vapply(fields,function(n) max(abs(comparison[[n]]-recorded[[n]])),numeric(1))
  if(any(!is.finite(agreement)) || max(agreement)>1e-10) stop("Saved comparison differs from fitted objects")
  dir.create(output.dir,recursive=TRUE)
  result.file <- file.path(output.dir,"application_results_consolidated.rds")
  saveRDS(complete,result.file)
  write.csv(comparison,file.path(output.dir,"LBW_all_IS_runs.csv"),row.names=FALSE,na="")
  main.ids <- c("Wake_saved_20261118",b.id,"multinomial_saved_20261118")
  write.csv(comparison[comparison$run %in% main.ids,],
    file.path(output.dir,"LBW_main_likelihood_comparison.csv"),row.names=FALSE,na="")
  wmcem.rows <- extract("wmcem_recovered_binomial_20261119","wMCEM","Saved binomial bank; Wake initialisation",2026091801L,10000L,wmcem$value)
  write.csv(rbind(comparison[comparison$run %in% main.ids,],wmcem.rows),
    file.path(output.dir,"LBW_main_comparison_including_wMCEM.csv"),row.names=FALSE,na="")
  write.csv(data.frame(quantity=names(agreement),maximum_difference=agreement),
    file.path(output.dir,"saved_object_table_agreement.csv"),row.names=FALSE)
  for(name in c("all_lbw_importance_diagnostics.csv","seed_stability_ranges.csv",
                "fixed_table_starting_value_check.csv","fixed_Wake_likelihood_surface_checks.csv",
                "replacement_bound_scope_check.csv","original_likelihood_function_comparison.csv")) {
    if(!file.exists(file.path(checks.dir,name))) stop("Missing recorded diagnostic: ",name)
    file.copy(file.path(checks.dir,name),file.path(output.dir,name),overwrite=FALSE)
  }
  output <- paper1.verify.application(input.dir,file.path(output.dir,"tables"),result.file,refit.sample=FALSE)
  b <- restored$run$value[,"Coef"];w <- base$results$LBW$Wake_b$value[,"Coef"]
  write.csv(data.frame(term=a$estimates$term,binomial=b,Wake=w,absolute_difference=abs(b-w)),
    file.path(output.dir,"LBW_binomial_Wake_comparison.csv"),row.names=FALSE)
  cat("Saved LBW results consolidated; no fits, imports or random draws performed.\n",
      "Maximum absolute binomial-Wake coefficient difference:",max(abs(b-w)),"\n")
  invisible(list(results=complete,tables=output,all_runs=comparison))
}

# Diagnostic identities only: no alternative estimator or fitting procedure.
# The likelihood's parameter-dependent part is factored solely to check its
# derivatives without allocating the original large second-derivative arrays.
paper1.application.diagnostics <- function(results.file,output.dir) {
  if(dir.exists(output.dir)) stop("Choose a new output directory")
  z <- readRDS(results.file); origin <- dirname(results.file)
  dir.create(output.dir,recursive=TRUE)
  summary <- list(); matrices <- list()
  lse <- function(v) {m <- max(v);m+log(sum(exp(v-m)))}
  for(outcome in names(z$results)) {
    a <- z$samples[[outcome]];o <- a$observed;k <- o$Nx>0
    x <- o$x[k,,drop=FALSE];X <- cbind(1,x);Nx <- o$Nx[k];nyx <- o$nyx[k,,drop=FALSE]
    for(distr in c("binomial","multinomial")) {
      method <- if(distr=="binomial") "eMLE_b" else "eMLE_m"
      fit <- z$results[[outcome]][[method]]$value
      proposal.file <- file.path(origin,paste(outcome,distr,"proposal.rds",sep="_"))
      if(is.null(fit)||!file.exists(proposal.file)) next
      q <- readRDS(proposal.file);T <- q$proposal$N1j;w <- q$weights
      beta <- fit[,"Coef"];p <- drop(plogis(X%*%beta))
      logL <- lt(beta,x,o$Ny,Nx,nyx,T,log.scale=TRUE)$fn
      logpost <- log(w)+logL;post <- exp(logpost-lse(logpost))
      score <- sweep(T,2,Nx*p,"-")%*%X
      mean.score <- drop(crossprod(post,score))
      centered <- sweep(score,2,mean.score,"-")
      information <- crossprod(X,X*(Nx*p*(1-p)))-crossprod(centered,centered*post)
      curvature <- solve(information)
      old <- readRDS(file.path(origin,paste(outcome,distr,"inference.rds",sep="_")))
      S <- T%*%X
      softplus <- function(t) pmax(t,0)+log1p(exp(-abs(t)))
      constant <- logL-drop(S%*%beta)+sum(Nx*softplus(drop(X%*%beta)))
      objective <- function(b) lse(constant+log(w)+drop(S%*%b))-
        sum(Nx*softplus(drop(X%*%b)))-log(length(w))
      alt <- beta+seq_along(beta)*1e-4
      direct <- lse(log(w)+lt(alt,x,o$Ny,Nx,nyx,T,log.scale=TRUE)$fn)-log(length(w))
      h <- rep(1e-4,length(beta));H <- matrix(0,length(beta),length(beta))
      f0 <- objective(beta)
      for(i in seq_along(beta)) {
        ei <- rep(0,length(beta));ei[i] <- h[i]
        H[i,i] <- (objective(beta+ei)-2*f0+objective(beta-ei))/h[i]^2
        if(i>1) for(j in seq_len(i-1)) {
          ej <- rep(0,length(beta));ej[j] <- h[j]
          H[i,j] <- H[j,i] <- (objective(beta+ei+ej)-objective(beta+ei-ej)-
            objective(beta-ei+ej)+objective(beta-ei-ej))/(4*h[i]*h[j])
        }
      }
      idx <- unique(c(1L,length(w),which.min(q$proposal$di),which.max(q$proposal$di)))
      param <- a$estimates$beta_CC;param[1] <- param[1]-log(o$Ny[1]/o$Ny[2])
      pr <- p1gx.logis(param,x)
      mass <- if(distr=="multinomial") vapply(idx,function(i)
        dmultinom(T[i,],prob=Nx*pr),numeric(1)) else vapply(idx,function(i)
          prod(dbinom(T[i,-ncol(T)],Nx[-length(Nx)],pr[-length(pr)])),numeric(1))
      diagnostic <- data.frame(outcome=outcome,method=method,seed=q$seed,accepted=nrow(T),
        proposal_mass_min=min(q$proposal$di),proposal_mass_max=max(q$proposal$di),
        inverse_weight_ESS=1/sum(w^2),max_inverse_weight=max(w),
        top5_inverse_weight=sum(sort(w,decreasing=TRUE)[1:5]),
        conditional_weight_ESS=1/sum(post^2),max_conditional_weight=max(post),
        max_score=max(abs(mean.score)),minimum_information_eigenvalue=min(eigen(information,symmetric=TRUE)$values),
        information_reciprocal_condition=rcond(information),
        mass_relative_error=max(abs(mass/q$proposal$di[idx]-1)),
        loglik_factorisation_difference=abs(objective(alt)-direct),
        information_relative_difference=max(abs(old$info-information))/max(abs(information)),
        numerical_Hessian_relative_difference=max(abs(-H-information))/max(abs(information)),
        max_SE_correction=max(abs(sqrt(diag(old$cvar))-sqrt(diag(curvature)))),
        weighted_loglikelihood=objective(beta))
      summary[[paste(outcome,method)]] <- diagnostic
      matrices[[paste(outcome,method)]] <- list(information=information,numerical_information=-H,
        curvature_covariance=curvature,reported_corrected_covariance=old$cvar,
        score=mean.score,conditional_weights=post,proposal_weights=w)
    }
  }
  result <- do.call(rbind,summary)
  write.csv(result,file.path(output.dir,"estimated_likelihood_diagnostics.csv"),row.names=FALSE)
  saveRDS(matrices,file.path(output.dir,"estimated_likelihood_matrices.rds"))
  print(result,row.names=FALSE)
  invisible(result)
}

# Bounded algebra/implementation checks, deliberately separate from production.
paper1.verify.methods <- function(output.dir,original.script=NULL) {
  if(dir.exists(output.dir)) stop("Choose a new output directory")
  dir.create(output.dir,recursive=TRUE)
  names <- c("x","Nx","Ny","nyx","parp","y")
  has <- vapply(names,exists,logical(1),envir=.GlobalEnv,inherits=FALSE)
  prior <- mget(names[has],.GlobalEnv,inherits=FALSE)
  on.exit({rm(list=intersect(names[!has],ls(.GlobalEnv)),envir=.GlobalEnv);list2env(prior,.GlobalEnv)},add=TRUE)
  x <- 1:3;Nx <- c(10,12,8);Ny <- c(20,10);nyx <- cbind(c(2,2,1),c(1,1,1))
  parp <- c(qlogis(1/3),0)
  list2env(list(x=x,Nx=Nx,Ny=Ny,nyx=nyx,parp=parp,y=0:1),.GlobalEnv)
  T <- as.matrix(expand.grid(1:8,1:9,1:6))
  T <- T[rowSums(T)==10,,drop=FALSE]
  w <- rep(1/nrow(T),nrow(T))
  direct <- l_hat(parp,x,Ny,Nx,nyx,T,wt=w,deriv=TRUE,corrected_var=TRUE)
  louis <- paper1.mcem.information(parp,x,Ny,Nx,nyx,T,w)
  difference <- max(abs(direct$info-louis$information))
  stopifnot(difference<1e-8)
  IS <- list(N1j=T,N_jk=matrix(Nx,nrow(T),3,byrow=TRUE))
  fit <- fit.MCrake(parp,parp,x,0:1,Ny,nyx,IS,w,inference=TRUE)
  target <- drop(crossprod(w,T))
  grouped <- glm.fit(cbind(1,x),cbind(target,Nx-target),family=binomial())
  calibration.difference <- max(abs(fit[,"Coef"]-grouped$coefficients))
  stopifnot(calibration.difference<1e-4,all(is.finite(fit[,"SE"])))
  zero <- paper1.cell.calibration.weights(c(1,0),c(2,0),c("A","B"))
  positive <- tryCatch({paper1.cell.calibration.weights(c(1,0),c(2,1),c("A","B"));FALSE},
    error=function(e) grepl("Infeasible IS calibration",conditionMessage(e),fixed=TRUE))
  stopifnot(identical(zero,c(2,0)),positive)
  checks <- data.frame(check=c("Louis versus direct estimated-likelihood information",
      "MCrake versus grouped target regression","Zero-target empty cell","Positive-target empty cell"),
    maximum_difference=c(difference,calibration.difference,0,0),passed=TRUE)
  write.csv(checks,file.path(output.dir,"small_method_checks.csv"),row.names=FALSE)
  if(!is.null(original.script)) {
    expressions <- parse(original.script)
    keep <- c("lt","l_hat","eMLE","N1j.IS","MCEM2way_cc","fit.wMCEM",
      "paper1.mcem.information","fit.MCrake","fit.MCrake.2x2x2","lw","svy2JK")
    matches <- lapply(keep,function(n) {
      found <- Filter(function(e) is.call(e)&&identical(e[[1]],as.name("<-"))&&
        identical(e[[2]],as.name(n))&&is.call(e[[3]])&&identical(e[[3]][[1]],as.name("function")),
        as.list(expressions))
      if(length(found)!=1L) stop("Ambiguous original definition: ",n)
      f <- eval(found[[1]][[3]],envir=.GlobalEnv)
      g <- get(n,envir=.GlobalEnv)
      # Default inference is recorded separately; bodies must be unchanged.
      data.frame(function_name=n,identical_body=identical(body(f),body(g)),
        identical_arguments=identical(formals(f),formals(g)))
    })
    comparison <- do.call(rbind,matches)
    write.csv(comparison,file.path(output.dir,"original_function_comparison.csv"),row.names=FALSE)
    stopifnot(all(comparison$identical_body))
  }
  print(checks,row.names=FALSE)
  invisible(checks)
}


# Stage 1 portable command-line orchestration. Statistical functions above are unchanged.
paper1.stage1.main <- function() {
  file <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
  root <- dirname(normalizePath(file,winslash="/",mustWork=TRUE))
  source(file.path(root,"R_codex","reproducibility_io.R"),local=.GlobalEnv)
  opts <- stage1_options(commandArgs(TRUE))
  if(isTRUE(opts$help)) {
    cat("Paper 1: Rscript --vanilla paper1.R [--mode=full|fast|check] [--output=NEW_DIR] [--resume] [--sinasc2024=ZIP]\n",
      "Default full: download/reuse verified SINASC, run 32 simulations and the LBW application. This is computationally expensive.\n",
      "fast: tables/figures from public saved summaries; check: dependencies only, no data download or analysis.\n")
    return(invisible(NULL))
  }
  if(is.null(opts$mode)) opts$mode <- "full"
  if(!opts$mode %in% c("fast","full","check")) stop("Unknown mode")
  paper1.setup(root)
  stage1_files(file.path(root,"R","functions_01.R"))
  stage1_packages(c("MASS","matrixStats","survey","gmp"))
  invisible(paper1.original.application.sampler())
  if(opts$mode=="check") {
    cat("Paper 1 dependency/path preflight passed. No download or analysis executed.\n",
        "Full mode requires the original SINASC 2024 archive (automatic acquisition or --sinasc2024=ZIP).\n")
    return(invisible(NULL))
  }
  raw <- if(opts$mode=="full") paper1.acquire.sinasc(root,opts$sinasc2024) else NULL
  out <- stage1_output(root,opts,"paper1")
  if(!dir.exists(out)) dir.create(out,recursive=TRUE)
  if(opts$mode=="fast") {
    summary <- file.path(root,"reference","paper1_current_20261119","application","LBW_public_summary.rds")
    stage1_files(summary)
    paper1.verify.application(output.dir=file.path(out,"application"),
      results.file=summary,refit.sample=FALSE)
    paper1.reference.outputs(file.path(root,"inputs","reference_4x2_10x2"),
      file.path(out,"simulation"))
    stage2_align_paper1_tables(root,file.path(out,"simulation","tables"))
    # These particular final numeric 2x2x2 sources have not been recovered.
    # Preserve their validated assets, but do not label this regeneration.
    src <- file.path(root,"reference","paper1_current_20261119","simulation")
    stage1_copy_assets(src,file.path(out,"preserved_simulation_reference"))
    ref <- readRDS(summary)
    actual <- read.csv(file.path(out,"application","LBW_diagnostics.csv"),stringsAsFactors=FALSE)
    checks <- list()
    for(method in names(ref$results$LBW)) {
      value <- ref$results$LBW[[method]]$value
      if(is.null(value)) next
      mapped <- switch(method,svyx="svy_X",svyyx="svy_YX",method)
      rows <- actual[actual$method==mapped,]
      se <- intersect(c("SE","SEu"),colnames(value))[1]
      same <- nrow(rows)==nrow(value) &&
        isTRUE(all.equal(rows$estimate,unname(value[,"Coef"]),tolerance=1e-12)) &&
        isTRUE(all.equal(rows$SE,unname(value[,se]),tolerance=1e-12))
      checks[[method]] <- data.frame(outcome="LBW",method=method,saved_fit_identical=same)
    }
    check <- do.call(rbind,checks)
    write.csv(check,file.path(out,"saved_fit_preservation.csv"),row.names=FALSE)
    stopifnot(all(check$saved_fit_identical))
    writeLines(c("Fast verification; no estimators or simulations executed.",
      "4x2/10x2 tables/figures rebuilt from numerical sources.",
      "Final 2x2x2 TeX/PDF assets preserved only; numerical regeneration remains unverified."),
      file.path(out,"verification_scope.txt"))
    cat("Fast Paper 1 completed; final 2x2x2 numerical regeneration is NOT verified.\n")
  } else {
    sim <- file.path(out,"simulation_run")
    paper1.run.full(root,sim,authorize=TRUE,resume=isTRUE(opts$resume))
    if(!dir.exists(file.path(out,"simulation_outputs")))
      paper1.simulation.outputs(sim,file.path(out,"simulation_outputs"))
    stage2_align_paper1_tables(root,file.path(out,"simulation_outputs","tables"))
    app <- file.path(out,"application_run")
    paper1.applications(raw,app,resume=isTRUE(opts$resume) && dir.exists(app))
    if(!dir.exists(file.path(out,"application_tables")))
      paper1.verify.application(output.dir=file.path(out,"application_tables"),
        results.file=file.path(app,"application_results.rds"),refit.sample=FALSE)
    cat("Full computations completed. Exact agreement with the final manuscript still requires Stage 2 verification.\n")
  }
  saveRDS(sessionInfo(),file.path(out,"sessionInfo.rds"))
  cat("Output:",out,"\n")
  invisible(out)
}
if(sys.nframe()==0L) paper1.stage1.main()
