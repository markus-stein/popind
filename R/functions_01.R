#------------------------------------------------------------------------------#
#  Example Coarsening of a X variable - Marginal dist. Y and X* + case-control 
#                                      under a logistic model Y ~ X
#
#  Markus Stein
#  17/10/2015 
#------------------------------------------------------------------------------#

# # installing algstat from github - https://github.com/dkahle/algstat # no longer a R package from CRAN
# if (!requireNamespace("devtools")) install.packages("devtools")
# devtools::install_github("dkahle/mpoly")
# devtools::install_github("coneill-math/m2r")
# devtools::install_github("dkahle/latte")
# devtools::install_github("dkahle/bertini")
# devtools::install_github("dkahle/algstat")

# install.packages(c("MASS", "osDesign", "mvtnorm", "matrixStats", "pbapply",
#                    "survey", "bit", "doParallel", "here", "Rcpp", "lme4",
#                    "knitr", "kableExtra", "latte"))

#---------- loading packages
#library(missreg3)
library(MASS)
library(osDesign)
library(mvtnorm)
library(matrixStats)
# library(scatterplot3d)
library(pbapply)
library(latte)   # old 'algstat' package
set_latte_path("/home/camillececchi46/latte-integrale-1.7.3b/dest/bin") ## google cloud plataform
set_4ti2_path("/home/camillececchi46/latte-integrale-1.7.3b/dest/bin")
# set_latte_path( here( "latte-integrale-1.7.3b/dest/bin"))              
# set_4ti2_path( here( "latte-integrale-1.7.3b/dest/bin"))
library(survey)
library(bit)
library(doParallel)
library(here)
Rcpp::sourceCpp( here('programming/R/alltables2.cpp'))
# "/home/rstudio/thesis/programming/R/alltables2.cpp")
# Rcpp::sourceCpp('truelikelihood.cpp')
Rcpp::sourceCpp( here('programming/R/mchainmod.cpp')) 
#  "/home/rstudio/thesis/programming/R/mchainmod.cpp")
# library(bigmemory)
library(lme4)


###############################################################################
## GENERAL AND SET UP FUNCTIONS
###############################################################################

#' MBESS package - to convert correlation to covariance matrix
#' 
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


#' 'missreg' data frame format
#' 
data.missreg <- function(d.N_j, d.N1j, d.n1j, d.n0j){
  N <- sum(d.N_j)
  J <- length(d.N1j)
#   y <- c(rep(0:1,J+1), rep(NA,J))                #gl(2,1,2*(j+1)) generates factors!!!!!!!
  y <- c(rep(0:1,J+1))                #gl(2,1,2*(j+1)) generates factors!!!!!!!
#   x <- c(sapply(1:J, function(x)rep(x, 2)), rep(NA,2), 1:J)
  x <- c(sapply(1:J, function(x)rep(x, 2)), rep(NA,2))
  counts <- c( rep(0, length(x)))           #   <-- If we define X variable information???????????
#   obstype <- c( rep('retro', 2*J), rep('strata', 2+J))
  obstype <- c( rep('retro', 2*J), rep('strata', 2))
#   counts[obstype=='retro' & !is.na(x) & y==0 & !is.na(y)] <- d.n0j
#   counts[obstype=='retro' & !is.na(x) & y==1 & !is.na(y)] <- d.n1j
  counts[obstype=='retro' & !is.na(x) & y==0 ] <- d.n0j
  counts[obstype=='retro' & !is.na(x) & y==1 ] <- d.n1j
  counts[obstype=='strata' & y==1 & !is.na(y)] <- sum(d.N1j)
  counts[obstype=='strata' & y==0 & !is.na(y)] <- N - counts[obstype=='strata' & y==1 & !is.na(y)]
  # counts[obstype=='strata' & !is.na(x) & is.na(y)] <- d.N_j
  data.frame(y,x,counts,obstype)
}


#' convert (marginal probs + odds) to joint probability p11 in a 2x2 table 
#' given a Palmgren model (Alan's function?)
#'
#' @param x1 = P(Z=1)
#' @param x2 = P(X=1)
#' @param al = odds for Z|X model
odds.to.prob<-function(x1, x2, al){
  not.ind <- function(x1, x2, al)  {
    a <- 1 - al
    b <-  - ((x1 + x2) * a - 1)
    cc <-  - al * x1 * x2
    sq <- sqrt(b * b - 4 * a * cc)
    h1 <- ( - b - sq)/(2 * a)
    h2 <- ( - b + sq)/(2 * a)
    ifelse((h1 < min(x1, x2)) & (max(0, x1 + x2 - 1) < h1), h1, h2)
  }
  if(al == 1) p11 <- x1 * x2
  else p11 <- not.ind(x1, x2, al)

  px <- c(1-x2, x2)
  print(px)
  pz <- c(1-x1, x1)
  print(pz)
  
  px1 <- c(px[2] - p11, p11)
  px0 <- pz - px1
  if(sum(c(px0 , px1)) != 1) stop("X and Z joint probabilities do not sum up to 1")
  c(px0 , px1)
}


#' Product of combinations of two colummns/rows 
#' 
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


#' enumeration of all combinations
#' 
allcomb <- function(seqs){    ### check efficiency using expand.grid - each step i expand.grid(1:ncurrent, vari) > then cbind()!!!!!!!!!!!!!!!!!!!!!!!!! to use in th prodALLcols function!!!
  nseq <- unlist(lapply(seqs, function(x) {
                                if(is.null(dim(x))) length(x)
                                else nrow(x)
                              })) # number of values for each seq 
  if(is.null(dim(seqs[[1]])) && is.null(dim(seqs[[2]]))){
    row2 <- rep.int(seqs[[2]], rep.int(nseq[1],nseq[2]))
    ctab <- cbind(seqs[[1]], row2)   # current table
  } else if(is.null(dim(seqs[[1]])) && !is.null(dim(seqs[[2]]))){
    stop("under construction...")
  } else if(is.null(dim(seqs[[1]])) && is.null(dim(seqs[[2]]))){
    stop("under construction...")
  } else{
    row2 <- rep.int(1:nseq[2], rep.int(nseq[1],nseq[2]))
    ctab <- cbind(seqs[[1]][rep(1:nseq[1],nseq[2]),], seqs[[2]][row2,])  
  }
  
  if(length(seqs) == 2) {
    return( ctab ) 
  } else{
    stop("'allcomb' to 'length(seqs) > 2' under construction...")
#     #     for(i in 3:(length(seq)-1)){
#     for(i in 3:length(seqs)){
#       crow = rep.int(seqs[[i]], rep.int(nrow(ctab),nseq[i]))
#       ctab = cbind(ctab[rep(1:nrow(ctab), nseq[i]),], crow)
#     }
  }
}


#' generate all possible 2xJ tables
#' 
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


#' Iterative proportional fitting for two-way tables
#' 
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


#' Generation of population cross-classified table elements
#' ..'r2dtable' generates tables given marginal dists but under independence assumption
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


###############################################################################
## GENERATING TABLES
###############################################################################

#' 2way case-control complete margins tables
#'
#' Generation of 2 way tables for case-control problems with complete marginal 
#' covariates distribution, options: Uniformly (uniform dist and  Markok basis) 
#' or Importance Sampling (binomial, multinomial and gaussian).
#'
#' @section
#' @param 
#'  
N1x.gen <- function(){
  stop("under construction!!!")
}


#' Markov Basis Generation - Random walk using 'algstat' package
#' ...needs latte integrale system software (https://www.math.ucdavis.edu/~latte/software.php)
N1x.MB <- function(param, x, Ny, Nx, nyx, s){
  #-- Populational information
  N1_ <- Ny[2]      # population total cases, N1+
  N0_ <- Ny[1]      # population total non-cases, N0+
  n1j <- nyx[,2]
  n1_ <- sum(n1j)   # sample total cases, n1+
  n0j <- nyx[,1]
  n0_ <- sum(n0j)   # sample total controls, n0+
  if(is.null(dim(x))) J <- length(x) else  J <- nrow(x)
  
  # conditional probabilities by logistic model
  pi.est <- p1gx.logis(param=param, x=x) 
  
  # Random walk
  varlvls <- c(J,2)               # variables levels
  facets <- list(1, 2)            # number of variables 
  A <- genmodel(varlvls, facets)      # constraint matrix... hmat(varlvls, facets) from 'algstat' is old... https://cran.r-project.org/web/packages/latte/latte.pdf
  moves <- markov(A)              # possible moves - Markov Basis????????
  N1j.init <- n1j - 1
  while(any(N1j.init < n1j) || any(N1j.init > N1_ - n1_ + n1j) || any((Nx - N1j.init) < n0j)){
    N1j.init <- rbinom(J, Nx, pi.est)
    init <- tab2vec(cbind(Nx - N1j.init, N1j.init))
  }
  
  all.constr <- NULL
  # maximum limits for N1j
  max.N1j <- pmin(Nx, N1_ - n1_ + n1j)
  max.N0j <- pmin(Nx, N0_ - n0_ + n0j)
  snew <- s
  while(sum(all.constr) < s){
    # setting up arguments
    allMoves  <- cbind(moves, -moves)
    burn <- 10000                                         # burn-in
    nij <- unname(tab2vec(cbind(n0j, n1j)))               # minimum
    max.Nij <- unname(tab2vec(cbind(max.N0j, max.N1j)))   # maximum
    # Markov chain calculations
    current <- metropmodC(init, allMoves, burn, 1, nij, max.Nij)[,burn]
    out <- metropmodC(current, allMoves, iter = snew, thin = 250, nij, max.Nij)
    
    # N1j sampled
    N1j.gen <- t(out[seq(2,nrow(out), by=2),])
    
    # constraints
    constr <- cbind( N1j.gen >= matrix(rep(n1j, nrow(N1j.gen)), nrow=nrow(N1j.gen), byrow=T),
                     N1j.gen <= matrix(rep(max.N1j, nrow(N1j.gen)), nrow=nrow(N1j.gen), byrow=T),
                     Nx - N1j.gen >= matrix(rep(n0j, nrow(N1j.gen)), nrow=nrow(N1j.gen), byrow=T),
                     !is.na(N1j.gen) )
    all.constr <- apply(constr, 1, function(x) all(x == TRUE))
    if(sum(all.constr) < max(s.mult)){
      print("markov")
      cat("Markov chain: ", ((s - sum(all.constr))/s)*100,"% tables out \n")
      #       print(sum(all.constr))
      if( ((s - sum(all.constr))/s) > 0.95){
        print(nij)
        print(max.Nij)
        print(init)
        print(out[,1:400])
        #         stop("high rate of non-consistent tables!!!")
        #         return(0)
      }
    }
    snew = snew * 1.2                   # to ensure enough number of tables
  }
  return(N1j.gen[all.constr, ][1:s,])
}


#' Importance Sampling Generation - binomial, multinomial and normal dists. 
#' 
N1j.IS <- function(s, N1_, N_jk, nij, p1.j, distr=c("binomial","gaussian","multinomial"), 
                   param=NULL, cov_param=NULL, pop.not.sampled=FALSE){
  # s: number of tables to be generated  
  # N1_: pop number of cases
  # N_j: X margin,  length(N_j) == J for a fixed N_j = (N_1, ..., N_J), 
  #      if N_j == NULL it will be generated for each possible table.
  # nij: subsample, J x 2 matrix
  # p1.j: conditional Y probs, p1.j = P(Y=1|X=j)
  
  #-- checking inputs
  if(distr=="gaussian" && (is.null(param) || is.null(cov_param))) stop("If 'distr=gaussian', 'param' and 'cov_param' must be given")
  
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
    
    # selecting those margins which pop table aren't consistent
    if (sum(!all.constr)!=0) {
      di.N_jk.genadd <- di.N_jk[!all.constr]
      N_jk.genadd <- matrix(N_jk[!all.constr,], nrow=sum(!all.constr))
      p1.jadd <- matrix(p1.j[!all.constr,], nrow=sum(!all.constr))
    }
    
    while(sum(!all.constr)!=0){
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
    return(list(N1j = matrix(N1j.gen, nrow=s), N_jk = matrix(N_jk.gen, nrow=s), di = di.N_jk.gen*di.gen))
  }
}


#' Multinomial IS for (X,Z) margin
#' 
Njk.IS <- function(s=1, K, Ni_, N_j, N_k=NULL, nij, unif=FALSE, ...){
  # s: number of tables to be generated  
  # N_j: pop total
  # nij: subsample, J x 2 matrix
  
  #-- Pop and cc info
  N <- sum(Ni_)
  ni_ <- colSums(nij)                       # cc sample sizes
  J <- nrow(nij)
  nij <- cbind(nij, factor(rep(seq(1,length(K)),K)))
  colnames(nij) <- c("n0j","n1j","J")
  pjk <- nij[,1]/ni_[1] * (Ni_[1]/N) +      # marginal probabilities
    nij[,2]/ni_[2] * (Ni_[2]/N)
  
  #-- generating {Nxz}
  # for j = 1
  if(!is.null(N_k)){
    margins <- list(N_j, N_k)
    ipf <- ipf_2way(obscol = N_j, obsrow = N_k)$fitted.table      # joint dist (X,Z) by IPF
    pkgj <- ipf[,1] / N_j[1]              # dist Z|X by IPF
  } else if(unif==TRUE){
    pkgj <- rep(1/K[1], K[1])             # uniform dist Z|X
  } else{
    #     pkgj <- pjk[nij[,"J"]==1] / N_j[1]    # dist Z|X based on cc info + Y margin
    pkgj <- pjk[nij[,"J"]==1]
  }
  Njk <- t(rmultinom(s, N_j[1], pkgj))    # (Z|X) margin
  di <- apply(matrix(Njk, nrow=s), 1, function(xx) dmultinom(xx, prob=pkgj))
  Nkaux <- Njk
  
  # for  j > 1
  for(j in 2:length(N_j)){
    if(!is.null(N_k)){
      pkgj <- ipf[,j] / N_j[j]
    } else if(unif==TRUE){
      pkgj <- rep(1/K[j], K[j])
    }else{
      #       p.jkaux <- pjk[nij[,"J"]==j] / N_j[j]
      pkgj <- pjk[nij[,"J"]==j]
    }
    
    if(j==length(N_j) && !is.null(N_k)){
      Njk <- cbind(Njk, matrix(N_k, nrow=s, ncol=length(N_k), byrow=TRUE) - Nkaux)             # combining generated (X,Z) margins
    } else{
      Njkaux <- t(rmultinom(s, N_j[j], pkgj))    # generated (X==j,Z) margin    
      di <- di * apply(matrix(Njkaux,nrow=s), 1, function(xx) dmultinom(xx, prob=pkgj))
      Njk <- cbind(Njk, Njkaux)                  # combining generated (X,Z) margins
      Nkaux <- Nkaux + Njkaux
    }
  }
  
  # matrix of constrains
  constr <- Njk >= matrix(rep(nij[,1]+nij[,2], s), nrow=s, ncol=J, byrow=T)
  all.constr <- apply(constr, 1, function(xx) all(xx == TRUE))
  cat("\n X margin generation: ",round(((s - sum(all.constr))/s)*100, 2),"% tables out \n")
  #   print(apply(constr, 2, table))
  
  # remove those out of constraints
  Njk <- Njk[all.constr,]
  di <- di[all.constr]
  
  while(sum(!all.constr)!=0){
    snew <- sum(!all.constr)
    #-- generating {Nxz}
    # for j = 1
    if(!is.null(N_k)){
      margins <- list(N_j, N_k)
      ipf <- ipf_2way(margins=margins)$fitted.table      # joint dist (X,Z) by IPF
      pkgj <- ipf[,1] / N_j[1]              # dist Z|X by IPF
    } else if(unif==TRUE){
      pkgj <- rep(1/K[1], K[1])             # uniform dist Z|X
    } else{
      #     pkgj <- pjk[nij[,"J"]==1] / N_j[1]    # dist Z|X based on cc info + Y margin
      pkgj <- pjk[nij[,"J"]==1]
    }
    Njkadd <- t(rmultinom(snew, N_j[1], pkgj))    # (Z|X) margin
    diadd <- apply(matrix(Njkadd, nrow=snew), 1, function(xx) dmultinom(xx, prob=pkgj))
    Nkauxadd <- Njkadd
    
    # for  j > 1
    for(j in 2:length(N_j)){
      if(!is.null(N_k)){
        pkgj <- ipf[,j] / N_j[j]
      } else if(unif==TRUE){
        pkgj <- rep(1/K[j], K[j])
      }else{
        #       p.jkaux <- pjk[nij[,"J"]==j] / N_j[j]
        pkgj <- pjk[nij[,"J"]==j]
      }
      
      if(j==length(N_j) && !is.null(N_k)){
        Njkadd <- cbind(Njkadd, matrix(N_k, nrow=snew, ncol=length(N_k), byrow=TRUE) - Nkauxadd)             # combining generated (X,Z) margins
      } else{
        Njkauxadd <- t(rmultinom(s, N_j[j], pkgj))    # generated (X==j,Z) margin    
        diadd <- diadd * apply(matrix(Njkauxadd,nrow=snew), 1, function(xx) dmultinom(xx, prob=pkgj))
        Njkadd <- cbind(Njkadd, Njkauxadd)                  # combining generated (X,Z) margins
        Nkauxadd <- Nkauxadd + Njkauxadd
      }
    }
    
    # matrix of constrains
    constr <- Njkadd >= matrix(rep(nij[,1]+nij[,2], snew), nrow=snew, ncol=J, byrow=T)
    all.constr <- apply(constr, 1, function(xx) all(xx == TRUE))
    cat("\n X margin generation again: ",round(((snew - sum(all.constr))/snew)*100, 2),"% tables out \n")
    #   print(apply(constr, 2, table))
    
    # remove those out of constraints
    Njkadd <- Njkadd[all.constr,]
    diadd <- diadd[all.constr]
    
    # remove those out of constraints
    Njk <- rbind(Njk, Njkadd)
    di <- c(di, diadd)
  }
  # list(Njk = Njk[1:s,], di = di[1:s])
  list(Njk = Njk, di = di)
}


###############################################################################
## LIKELIHOOD CALCULATION
###############################################################################

#' complete-data (individual) log-likelihood function - linear logistic models
#' @param param The logistic parameters
#' @param x A combination of covariates levels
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


#' negative of lt - for minimisation problem
#' 
minuslt <- function(param, x, Ny, Nx, nyx, N1x, log.scale=TRUE, deriv=FALSE){
  fn <- lt(param, x, Ny, Nx, nyx, N1x, log.scale, deriv)   # individual likelihoods
  negfn <- -1 * fn$fn
  if(deriv!=FALSE){
    attr(negfn, "gradient") <- -1 * fn$dfn        # gradient    
    attr(negfn, "hessian") <- -1 * fn$d2fn        # hessian    
  }
  negfn
}


#' estimated log-likelihood function
#' 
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


#' estimated log-likelihood for minimisation
#' 
minusl_hat <- function(param, x, Ny, Nx, nyx, Nt1x, wt=1){
  fn <- l_hat(param=param, x=x, Ny=Ny, Nx=Nx, nyx=nyx, Nt1x=Nt1x, wt=wt, deriv=TRUE) # est. log-lik
  estL <- -1 * fn$fn                        # estimated likelihood
  attr(estL,"gradient") <- -1 * fn$score    # gradient
  attr(estL,"hessian") <- fn$info           # hessian
  return(estL)
}

##-----------------------------------------------------------------------------
## DERIVATIVES

#---------------------------------------#
#---------- Fisrt derivatives ----------#
#---------------------------------------#

#' first derivative of Li with respect to p(i|j)
#' 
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


#' first derivative of pi(i|j) with respect to theta = (a,b) 
#' (model: logit(p1gj) = a + b x j)
#' 
dp_dtheta <- function(param, x){             
  # param: vector of parameters; 
  # x: levels of X covariate.
  X <- cbind(1,x)
  dp_da <- c(dlogis(X %*% param))     # vector dpis/da
  #   cbind(a = dp_da, b = dp_da * x)     # matrix dpis/dtheta
  return(dp_da * X)
}


#' score function
#' 
scorefn <- function(param, x, Ni, nijk, Njk, N1jk, di=NULL, ...){
  #------------------------------------------------------------
  # par.L: logistic parameters
  # data.L: generated data
  
  # data info
  pis <- c(plogis(cbind(1,x) %*% param))             # conditional probabilities
  logL <- loglik(param, x, Ni, nijk, Njk, N1jk, di=di, Li=TRUE) # likelihood values
  sumLiwi <- sum(logL$Li * logL$wi)                       # weigthed sum of individual likelihoods
  
  # score function
  divLi <- dLi_dp(p1gj=pis, N_j=Njk, N1j=N1jk, Li=logL$Li) %*% dp_dtheta(param, x)  # first derivatives of Li's and pi's 
  #   # Estimated score
  #   npar = length(param)                # number of parameters
  #   score.est <- rep(0, npar)
  #   for (ii in 1:npar){
  #     ei <- rep(0, npar)
  #     ei[ii] <- 1
  #     hi <- max(1,abs(param[ii]))*1e-8
  #     score.est[ii] <- (loglik(param+hi*ei, x, Ni, nijk, Njk, N1jk, di=di, ...)$logL -
  #                       loglik(param-hi*ei, x, Ni, nijk, Njk, N1jk, di=di, ...)$logL)/(2*hi)
  #   }
  #   print(score.est)
  return(colSums(divLi * logL$wi) / sumLiwi)
}


#----------------------------------------#
#---------- Second derivatives ----------#
#----------------------------------------#

#' second derivative of Li with respect to pi(i|j)
#' 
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


#' second derivative of pi(i|j) with respect to theta = (a,b) 
#' ...(model: logit(p1gj) = a + b x j)
#' 
d2p_dtheta <- function(param, x){             # param: parameters; x: covariate
  X <- cbind(1,x)
  prodallXcol <- ALLcombsPROD(X, 2)   # comb of all X columns 2by2
  d2p_da <- c(dlogis(X %*% param)) * (1 - 2 * c(plogis(X %*% param)))
  return(d2p_da * prodallXcol)
}


#' (obs) information function
#' 
infofn <- function(param, x, Ni, nijk, Njk, N1jk, di=NULL, score=NULL, info=NULL, ...){
  #-----------------------------------------------------
  # param: logistic parameters
  # data.L: generated data
  
  #   if(is.null(loglik$Li) || is.null(loglik$wi)) stop("loglik must be a list containing Li and wi!!!")
  ## observed information
  # data info
  pis <- c(cbind(1,x) %*% param)
  npis <- length(pis)                         # num of cond probs
  npar <- length(param)                       # num of parameters
  s <- nrow(N1jk)                             # num of tables
  logL <- loglik(param, x, Ni, nijk, Njk, N1jk, di=di, Li=TRUE) # likelihood values
  Liwi <- logL$Li * logL$wi            # weighted individual likelihood
  sumLiwi <- sum(Liwi)       # weigthed sum of individual likelihoods
  
  # first derivatives
  dLi_dpi <- dLi_dp(pis, Njk, N1jk, logL$Li) 
  dpi_dtheta <- dp_dtheta(param, x)
  divLi <- dLi_dpi %*% dpi_dtheta                     # first derivatives of Li
  print(colSums(divLi * logL$wi))
  print(sumLiwi)
  if(is.null(score)) score <- colSums(divLi * logL$wi) / sumLiwi       # score vector
  print(score)
  print(scorefn(param, x, Ni, nijk, Njk, N1jk, di = di))
  
  # second derivative of Li with respect of p1gj and p1gk   
  d2Li_dp <- d2Li_dpjk(pis, Njk, N1jk, logL$Li)
  
  # prod of derivatives of pi with respect about theta
  dp_dtheta <- ALLcombsPROD(dpi_dtheta, 2)
  dp_dtheta <- ALLcombsPROD(dp_dtheta, 1)
  
  # second derivative of Li
  div2Li <- (d2Li_dp %*% dp_dtheta) + (dLi_dpi %*% d2p_dtheta(param, x))
  d2 <- colSums(div2Li * logL$wi)
  deriv2 <- matrix(d2, ncol=npar, nrow=npar)        # second derivative of L
  if(is.null(info)) info <- ( matrix(score, ncol=1) %*% score ) - ( deriv2 / sumLiwi )  # information matrix
  #   print(( matrix(score) %*% score ))
  #   print(( deriv2 / sumLiwi ))
  
  #  # approximated information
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
  inv_info <- solve(info)
  divLiwi <- divLi * logL$wi             # weighted first derivatives of Li
  
  # covariance of the score function
  dist <- divLiwi - matrix(Liwi) %*% score
  sumdist <- rowSums(apply(dist, 1, function(x) matrix(x, ncol=1) %*% x))
  
  sumdist2 <- (divLiwi[1,] - score * Liwi[1]) %*% t(divLiwi[1,] - score * Liwi[1])
  for(ii in 2:s){
    sumdist2 <- (divLiwi[ii,] - score * Liwi[ii]) %*% t(divLiwi[ii,] - score * Liwi[ii])
  }
  
  covuhat <- matrix(sumdist, ncol=npar, nrow=npar) / ( (s-1) * s * (mean(Liwi)^2) )
  #   if(is.null(S)!=TRUE) covuhat = ( matrix(sumdi2, ncol=npar, nrow=npar) / (s-1) ) * ( (1 - s / S) / (s * (mean(Liwi)^2)) )
  covcorr <- inv_info + inv_info %*% covuhat %*% inv_info
  
  #   mpis <- matrix(pis, nrow=s, ncol=length(x), byrow=TRUE)
  #   obs_exp <- (N1jk - Njk * mpis)
  #   A <- obs_exp^2 - Njk * mpis * (1-mpis)
  #   B <- apply(combn(length(x), 2), 2, function(i) obs_exp[,i[1]] * obs_exp[,i[2]])
  #   C <- obs_exp * (1-2*mpis)
  # 
  #   mx <- matrix(x, nrow=s, ncol=length(x), byrow=TRUE)
  #   correct1 <- matrix(colSums(Liwi * cbind(rowSums(A), rowSums(mx * A), rowSums(mx * A), rowSums(mx^2 * A))) / sumLiwi, ncol=2,nrow=2)
  # #   correct2 <- sum(Liwi * cbind(rowSums(A), rowSums(mx * A), rowSums(mx * A), rowSums(mx^2 * A))) / sumLiwi
  #   print(matrix(score) %*% score - correct1)
  
  list(info = info, covar = covcorr)       # return observed info and corrected covariance
}


#------------------------------------------------------------------------------
## Binomial local approximation 

#' APPROXIMATION TO THE LIKELIHOOD FUNCTION FOR POP NOT SAMPLED AND SUBSAMPLE 
#' Smoot and Haneuse(2015)
#' @param param = (beta0, beta1, {pjk}): logistic and X margin params
#' @param x = X matrix
AloglikNEW <- function(param, x, Ni, nij, Nj, apprx, paramxz, ...){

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


###############################################################################
## OLD FUNCTIONS --------------------------------------------------------------
## TESTS

# likelihood function for complete 2way tables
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

# likelihood function for a set of K complete 2way tables
loglik.setK <- function(param, x, Ni, nijk, Njk, N1jk, di=NULL, Li=FALSE, K, ...){
  #---------------------------------------
  # param: logistic parameters
  # x

  if(nrow(Ni) != length(N1jk)) stop("")
  if(nrow(Ni) != length(nijk)) stop("")
  if(length(Njk) != length(N1jk)) stop("Nj and N1j must be lists with same length!!!")
  
  Lik <- list()
  wik <- list()
  logL <- 0
  
  for(k in 1:K){
    print(k)
    # probabilities
    addpar <- c(cbind(1,x) %*% c(param[k], param[(K+1):length(param)]))
    epar <- exp(addpar)
    p1gj <- epar/(1+epar)
    #   p1gj <- as.numeric(plogis(par.L %*% rbind(1,x)))              # cond probs
    p1gj[epar==Inf] <- 1
    
    if(is.null(di)) wi <- rep(1, nrow(N1jk[[k]])) else wi <- 1 / di[[k]]        # weights
    wi <- wi / sum(wi)
    wik[[k]] <- wi
    JK <- nrow(nijk[[k]])
    npar <- length(param)
    
    # calculation of Li's
    prod.num <- 0
    for(jk in 1:JK){
      prod.num <- prod.num + dbinom(N1jk[[k]][,jk], Njk[[k]][,jk], p1gj[jk], log=TRUE) + 
        lchoose(N1jk[[k]][,jk], nijk[[k]][jk,2]) + lchoose(Njk[[k]][,jk] - N1jk[[k]][,jk], nijk[[k]][jk,1])
    }
    
    logLis <- prod.num + apply(Njk[[k]], 1, function(xx) dmultinom(x=xx, prob=xx/sum(xx), log=TRUE)) - 
      lchoose(Ni[k,2], sum(nijk[[k]][,2])) - lchoose(Ni[k,1], sum(nijk[[k]][,1]))
    Lis <- exp(logLis)
    Lik[[k]] <- Lis
    
    # Likelihood function
    Liwi <- Lis * wi
    logL <- logL + log(mean(Liwi))
    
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
    
  }
  #   
  #   # output
  if((Li != FALSE)){                         
    return(list(Li = Lis, logL = logL, wi = wi))  # return Li's, logL and wi's
  } else{                                           
    #     return(list(logL = logL, score = score, info = info))
    #     return(list(logL = logL, score = score, info = info))
    return(list(logL = logL))
  }
}

maxlik <- function(param, x, Ni, nijk, Njk, N1jk, di=NULL, K, ...){
  if(is.matrix(Ni)){
    # K sets of 2xJ tables
    K <- nrow(Ni)
    f <- loglik.setK(param=param, x=x, Ni=Ni, nijk=nijk, Njk=Njk, N1jk=N1jk, di=di, K=K)
  } else{
    # 2xJ tables
    f <- loglik(param, x, Ni, nijk, Njk, N1jk, di)
  }
  
  lik <- -f$logL
#   attr(lik, "gradient") <- - scorefn(param, x, Ni, nijk, Njk, N1jk, di = di)
#   attr(lik, "hessian") <- infofn(param, x, Ni, nijk, Njk, N1jk, di = di)$info
#   deriv <- derivs(param, x, Ni, nijk, Njk, N1jk, di = di)
#   attr(lik, "gradient") <- - deriv$score
#   attr(lik, "hessian") <- deriv$info
  return(lik)
}

#----------- score function ---------------------------------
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

#------------------------------------------------------------------------------
# LOG-LIK functions

#----------- MARGINAL X POP LIKELIHOOD ------
N_jk.loglik <- function(probs, N_jk, di){
  print(probs)
  if(any(probs < 0) || any(probs > 1)) return -Inf
  #  loglik <- prod(di * exp(apply(N_jk, 1, function(xx) dmultinom(x=xx, prob=probs, log=TRUE))))
  loglik <- sum(log(di) * apply(N_jk, 1, function(xx) dmultinom(x=xx, prob=probs, log=TRUE)))
  print(loglik)
  return(loglik)
}

#----------- log likelihood function -------------------------------------
logLfn <- function(par.L, data.L, N_j, N1j.L, di=NULL, Li=FALSE, ...){
  #---------------------------------------
  # par.L: logistic parameters
  # data.L: generated data
  
  if(any(dim(N_j) != dim(N1j.L))) stop("N_j and N1j must be matrices with same dimensions!!!")
  
  # data info
  n1j.L <- data.L$count[data.L$y == 1 & data.L$obstype == 'retro']
  n0j.L <- data.L$count[data.L$y == 0 & data.L$obstype == 'retro']
  N1_.L <- data.L$count[data.L$y == 1 & is.na(data.L$x)]
  N0_.L <- data.L$count[data.L$y == 0 & is.na(data.L$x)]
  N <- N0_.L + N1_.L
  x <- data.L$x[data.L$obstype=='retro' & !is.na(data.L$x) & data.L$y==1]
  p1gj <- as.numeric(plogis(par.L %*% rbind(1,x)))                   # cond probs
  #   p1gj <- as.numeric(plogis(par.L[1:2] %*% rbind(1,x)))               # cond probs
  if(is.null(di)) wi <- rep(1, nrow(N1j.L)) else wi <- 1 / di         # weights
  wi <- wi / sum(wi)
  pj <- N_j/N
  
  # calculation of Li's, first column
  prod.num <- 0
  for(k in 1:ncol(N1j.L)){
    prod.num <- prod.num + dbinom(N1j.L[,k], N_j[,k], p1gj[k], log=TRUE) +  
      lchoose(N1j.L[,k], n1j.L[k]) + lchoose(N_j[,k] - N1j.L[,k], n0j.L[k])
    #     prod.num <- prod.num + dbinom(N1j.L[,k], N_j[,k], p1gj[k], log=TRUE) + N_j[,k] * log(pj[,k]) - lfactorial(N_j[,k]) + 
    #                 lchoose(N1j.L[,k], n1j.L[k]) + lchoose(N_j[,k] - N1j.L[,k], n0j.L[k])
  }
  
  #   logLi <- lfactorial(N) + prod.num - 
  logLi <- prod.num + apply(N_j, 1, function(xx) dmultinom(x=xx, prob=xx/sum(xx), log=TRUE)) - 
    lchoose(N1_.L, sum(n1j.L)) - lchoose(N0_.L, sum(n0j.L))
  Lis <- exp(logLi)
  
  # Likelihood function
  Liwi <- Lis * wi
  logL <- log(mean(Liwi))
  
  # output
  if((Li != FALSE)){                         
    out <- list(Li = Lis, logL = logL, wi = wi)  # return Li's, logL and wi's
  } else{                                           
    out <- logL                                  # return only logL
  }
  return( out )
}

#----------- log likelihood function 2 ---------------------------------
# logLfn <- function(par.L, data.L, N_j, N1j.L, di=NULL, Li=FALSE, ...){
#   #---------------------------------------
#   # par.L: logistic parameters
#   # data.L: generated data
#   
#   # data info
#   n1j.L <- data.L$count[data.L$y == 1 & data.L$obstype == 'retro']
#   n0j.L <- data.L$count[data.L$y == 0 & data.L$obstype == 'retro']
#   N1_.L <- data.L$count[data.L$y == 1 & is.na(data.L$x)]
#   N0_.L <- data.L$count[data.L$y == 0 & is.na(data.L$x)]
#   N <- N0_.L + N1_.L
#   x <- data.L$x[data.L$obstype=='retro' & !is.na(data.L$x) & data.L$y==1]
#   #  p1gj <- as.numeric(plogis(par.L %*% rbind(1,x)))                    # cond probs
#   p1gj <- as.numeric(plogis(par.L[1:2] %*% rbind(1,x)))                    # cond probs
#   if(is.null(di)) wi <- rep(1, nrow(N1j.L)) else wi <- 1 / di         # weights
#   wi <- wi / sum(wi)
#   
#   # calculation of Li's
#   prod.num <- dbinom(t(N1j.L), t(N_j), p1gj, log=TRUE) + lchoose(t(N1j.L), n1j.L) + lchoose(t(N_j - N1j.L), n0j.L)
#   #   logLi <- prod.num + apply(N_j, 1, function(xx) dmultinom(x=xx, prob=xx/sum(xx), log=TRUE)) - 
#   #  logLi <- prod.num + apply(N_j, 1, function(xx) dmultinom(x=xx, prob=par.L[3:(2+length(x))], log=TRUE)) - 
#   logLi <- apply(prod.num, 2, sum) - lchoose(N1_.L, sum(n1j.L)) - lchoose(N0_.L, sum(n0j.L))
#   Lis <- exp(logLi)
#   
#   # Likelihood function
#   Liwi <- Lis * wi
#   logL <- log(mean(Liwi))
#   
#   # output
#   if((Li != FALSE)){                         
#     out <- list(Li = Lis, logL = logL, wi = wi)  # return Li's, logL and wi's
#   } else{                                           
#     out <- logL                                  # return only logL
#   }
#   return( out )
# }




#------------------------------------------------------------------------------
# LIKELIHOOD FUNCTION FOR POP NOT SAMPLED AND SUBSAMPLE
loglikNEW <- function(param, x, Ni, nij, Nj, N1j, di=NULL, Li=FALSE, ...){
#------------------------------------------------------------------------------
# param = (beta0, beta1, {pjk}): logistic and X margin params
# x
  
  if(any(dim(Nj) != dim(N1j))) stop("Nj and N1j must be matrices with same dimensions!!!")
  
  # probabilities
  s <- nrow(N1j)
  nj <- rowSums(nij)
  J <- nrow(nij)
  x <- cbind(1,x)
  #   if(any(param[1:J]<0)) param[1:J] <- rep(1/J,J)
  #   pj <- param[1:J]
  #   print(param)
  addpar <- c(x %*% param)
  epar <- exp(addpar)
  p1gj <- epar/(1+epar)         # cond probs
  p1gj[epar==Inf] <- 1
  
  if(is.null(di)) wi <- rep(1, nrow(N1j)) else wi <- 1 / di        # weights
  wi <- wi / sum(wi)

  # calculation of Li's
  prodbin <- 0
  for(j in 1:J){
    prodbin <- prodbin + dbinom(N1j[,j], Nj[,j], p1gj[j], log=TRUE)
  }
  logLi <- prodbin + sum(dbinom(nij[,2], nj, p1gj, log=TRUE)) + 
#   logLi <- rowSums(matrix(dbinom(N1j, Nj, rep(p1gj, rep(s,J)), log=TRUE), nrow=s, ncol=J)) +
#            rowSums(matrix(dbinom(rep(nij[,2], rep(s,J)), rep(nj, rep(s,J)), Nj/sum(Nj[1,]), log=TRUE), nrow=s, ncol=J)) +
           apply(Nj, 1, function(xx) dmultinom(x=xx, prob=xx/sum(xx), log=TRUE)) +
           apply(Nj, 1, function(xx) dmultinom(x=nj, prob=xx/sum(xx), log=TRUE)) - 
           dhyper(x=sum(nij[,2]), m=Ni[2]+sum(nij[,2]), n=Ni[1]+sum(nij[,1]), k=sum(nij), log=TRUE)
  Lis <- exp(logLi)

  # Likelihood function
  Liwi <- Lis * wi
  logL <- log(mean(Liwi))

  # output
  if((Li != FALSE)){
    return(list(Li = Lis, logL = logL, wi = wi))  # return Li's, logL and wi's
  } else{
    #     return(list(logL = logL, score = score, info = info))
    #     return(list(logL = logL, score = score, info = info))
    return(list(logL = logL))
  }
}

loglikNEW.setK <- function(param, x, Ni, nij, Nj, N1j, di=NULL, Li=FALSE, ...){
#------------------------------------------------------------------------------
# param = ({beta0k}, beta1, {pjk}): logistic and X margin params
# x
  
  if(nrow(Ni) != length(N1j)) stop("")
  if(nrow(Ni) != length(nij)) stop("")
  if(length(Nj) != length(N1j)) stop("Nj and N1j must be lists with same length!!!")

  Lik <- list()
  wik <- list()
  logL <- 0
  
  for(k in 1:K){
    # probabilities
    addpar <- c(cbind(1,x) %*% c(param[k], param[(K+1):length(param)]))
    epar <- exp(addpar)
    p1gj <- epar/(1+epar)         # cond probs
    p1gj[epar==Inf] <- 1
    
    if(is.null(di)) wi <- rep(1, nrow(N1j[[k]])) else wi <- 1 / di[[k]] # weights
    wik[[k]] <- wi / sum(wi)
    nj <- rowSums(nij[[k]])
    J <- nrow(nij[[k]])
    
    # calculation of Li's
    prodbin <- 0
    for(j in 1:J){
      prodbin <- prodbin + dbinom(N1j[[k]][,j], Nj[[k]][,j], p1gj[j], log=TRUE)
    }
    logLi <- prodbin + sum(dbinom(nij[[k]][,2], nj, p1gj, log=TRUE)) + 
             apply(Nj[[k]], 1, function(xx) dmultinom(x=xx, prob=xx/sum(xx), log=TRUE))
    Lis <- exp(logLi)
    Lik[[k]] <- Lis
    
    # Likelihood function
    Liwi <- Lis * wi
    logL <- logL + log(mean(Liwi))
  }
    
  # output
  if((Li != FALSE)){
    return(list(Li = Lis, logL = logL, wi = wi))  # return Li's, logL and wi's
  } else{
    return(list(logL = logL))
  }
}

maxlikNEW <- function(param, x, Ni, nijk, Njk, N1jk, di=NULL, K, ...){
  if(is.matrix(Ni)){
    # K sets of 2xJ tables
    K <- nrow(Ni)
    f <- loglikNEW.setK(param=param, x, Ni, nijk, Njk, N1j=N1jk, di=di, K=K)
  } else{
    # 2xJ tables
    f <- loglikNEW(param, x, Ni, nijk, Njk, N1jk, di)
  }
  lik <- -f$logL
  return(lik)
}

##------------------------------------------------------------------------------
#' APPROXIMATION TO THE LIKELIHOOD FUNCTION FOR POP NOT SAMPLED AND SUBSAMPLE 
#' Smoot and Haneuse(2015)
# AloglikNEW <- function(param, x, Ni, nij, Nj, apprx){
# #------------------------------------------------------------------------------
# # param = (beta0, beta1, {pjk}): logistic and X margin params
# # x
# 
#   N <- sum(Ni)             # Pop. total
#   nj <- rowSums(nij)       # subsamp. row total
#   
#   # probabilities
#   addpar <- c(cbind(1,x) %*% param)
#   epar <- exp(addpar)
#   p1gj <- epar/(1+epar)    # cond cases probs
#   p1gj[epar==Inf] <- 1
#   if(is.null(dim(Nj))){
#     mu <- sum(Nj * p1gj)          # expected value of N1+
#     p1 <- mu/N                    # pop cases probability
#     if(apprx=="binom"){
#       approxs <- dbinom(Ni[2], N, p1, log=TRUE)
#     } else if(apprx=="norm"){
#       v <- sum(Nj * p1gj * (1-p1gj))
#       approxs <- dnorm(Ni[2], mu, v)      
#     } else if(apprx=="pois"){
#       approxs <- dpois(Ni[2], mu)
#     }
# 
#     logL <- approxs +                                   # aggregate likelihood 
#             sum(dbinom(nij[,2], nj, p1gj, log=TRUE)) +  # individual likelihood
#             dmultinom(x=Nj, prob=Nj/N, log=TRUE) +
#             dmultinom(x=nj, prob=Nj/N, log=TRUE) - 
#             dhyper(x=sum(nij[,2]), m=Ni[2]+sum(nij[,2]), n=Ni[1]+sum(nij[,1]), k=sum(nij), log=TRUE)
#   } else{
# #     p1 <- (Nj/N) %*% matrix(p1gj, ncol=1)       # pop cases probability
# #     logL <- log(sum(exp(apply(Nj, 1, function(xx)
# #                                       dmultinom(x=xx, prob=xx/N, log=TRUE) + 
# #                                       dmultinom(x=nj, prob=xx/N, log=TRUE) +
# #                                       dbinom(Ni[2], N, (xx/N)*p1gj, log=TRUE) )))) +
# #     logL <- log(sum(exp( dmultinomial(x=Nj, prob=Nj/N, log=TRUE) + 
# #                            dmultinomial(x=nj, prob=Nj/N, log=TRUE) +
# #                            dbinom(Ni[2], N, p1, log=TRUE) ))) +
#     approxs <- 0
#     for(j in 1:ncol(Nj)){
#       mu <- sum(Nj[,j] * p1gj[j])          # expected value of N1+
#       p1 <- mu/N                    # pop cases probability
#       if(apprx=="binom"){
#         approxs <- approxs + dbinom(Ni[2], N, p1, log=TRUE)
#       } else if(apprx=="norm"){
#         v <- sum(Nj * p1gj * (1-p1gj))
#         approxs <- approxs + dnorm(Ni[2], mu, v)      
#       } else if(apprx=="pois"){
#         approxs <- approxs + dpois(Ni[2], mu)
#       }
#       
#     }
#     logL <- log(sum(exp( dmultinomial(x=Nj, prob=Nj/N, log=TRUE) + 
#                          dmultinomial(x=nj, prob=Nj/N, log=TRUE) +
#                          approxs ))) +
#             sum(dbinom(nij[,2], nj, p1gj, log=TRUE)) - 
#             dhyper(x=sum(nij[,2]), m=Ni[2]+sum(nij[,2]), n=Ni[1]+sum(nij[,1]), k=sum(nij), log=TRUE)
# #     logL <- log(L)
#   }
# 
#   # output
#   return(list(logL = logL))
# }

#------------------------------------------------------------------------------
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

##-----------------------------------------------------------------------------
## EM algorithm - complete data likelihood function

#' average of ratios between likelihoods - used in EM algorithm
#' 
ltl0 <- function(param, param0, x, Ny, Nx, nyx, N1x, deriv=FALSE, corrected_var=FALSE){
  if(is.null(dim(N1x))) s <- 1 else s <- nrow(N1x)    # num. of simulated tabs
  npar <- length(param)                                 # number of parameters
  fn0 <- lt(param=param0, x=x, Ny=Ny, Nx=Nx, nyx=nyx, N1x=N1x, 
           log.scale=FALSE, deriv=TRUE)                 # indiv. log-liks
  fn <- lt(param=param, x=x, Ny=Ny, Nx=Nx, nyx=nyx, N1x=N1x, 
           log.scale=TRUE, deriv=TRUE)                 # indiv. log-liks
  # arfnf0 <- mean(fn$fn / fn0$fn)          
  arfnf0 <- mean(fn$fn)# * (fn0$fn/sum(fn0$fn)))          
  if(deriv==TRUE || corrected_var==TRUE){
    score <- colMeans(fn$dfn * fn0$fn) / arfnf0           # est. score
    info <- (matrix(score, ncol=1) %*% score) -           # est. obs. information
      matrix(colMeans((fn$d2fn / arfnf0) * fn0$fn), nrow=npar, ncol=npar)
    if(corrected_var==TRUE){
      Vhat <- cov(fn$dfn * fn0$fn)/(s * arfnf0^2)             # covariance of individual scores
      invInfo <- solve(info)                            # inverse of info matrix
      cvar <- invInfo + invInfo %*% Vhat %*% invInfo    # corrected estimated covar. matrix
      # print("")
      # print(invInfo)
      # print(invInfo %*% Vhat %*% invInfo)
      return(list(fn=log(arfnf0), score=score, info=info, cvar=cvar))
    } else{
      return(list(fn=log(arfnf0), score=score, info=info))
    }
  } else{
    return(list(fn=log(arfnf0)))
  }
}


#' estimated log-likelihood for minimisation
#' 
minusltl0 <- function(param, param0, x, Ny, Nx, nyx, N1x, wt=1){
  fn <- ltl0(param=param, param0=param0, x=x, Ny=Ny, Nx=Nx, nyx=nyx, N1x=N1x)#, deriv=TRUE) # est. log-lik
  minusL <- -1 * fn$fn                        # estimated likelihood
  # attr(estL,"gradient") <- -1 * fn$score    # gradient
  # attr(estL,"hessian") <- fn$info           # hessian
  return(minusL)
}


#' pseudo likelihood function - used in EM algorithm >>>!!! OLD VERSION !!!<<<
#' 
EMloglik <- function(param, x, Nx, N1x, wt=NULL, opt=TRUE, ...){
#   if() stop("")
  
  # Likelihood for only one pop. table given
  if(is.null(dim(Nx)) && !is.list(Nx)) Nx <- matrix(Nx, nrow=1)      # if Nx is a vector
  if(is.null(dim(N1x)) && !is.list(N1x)) N1x <- matrix(N1x, nrow=1)  # if N1x is a vector
  Ny <- c( sum(Nx[1,]) - sum(N1x[1,]), sum(N1x[1,]) )

  # checking if the pop info (Nx and N1x) have the same dimension
  if(any(dim(Nx) != dim(N1x))) stop("Nx and N1x must have the same dimensions!!!")
    
  # pop. info
  N <- sum(Nx[1,])             # Pop. total
  px <- c(Nx[1,]/N)   # X prob. dist.
  logpx <- log(px)
  logpx[Nx[1,]==0] <- 0
  
  # conditional probabilities
  addpar <- matrix(cbind(1,x) %*% param, ncol=1)
  epar <- exp(addpar)
  p1gx <- epar/(1+epar)    # cond prob of cases
  p1gx[epar==Inf] <- 1
#   p1gxaux <- matrix(p1gx, ncol=ncol(Nx), nrow=nrow(Nx), byrow=T)

  # weights
  s <- nrow(N1x)
  if(is.null(wt)) wt <- rep(1/s, s) else wt <- wt / sum(wt)   # weights

  # expected likelihood function
# #   Lt <- rowSums( Nx * log(px) +  Nx * log(1-p1gxaux) + 
# #                  N1x * log(p1gxaux) - N1x * log(1-p1gxaux)  )
#   Lt <- Nx %*% logpx +  Nx %*% log(1-p1gx) + 
#         N1x %*% log(p1gx) - N1x %*% log(1-p1gx)
#  logL <- sum( Lt * wt )
  fn <- lt(param=param, x=x, Ny=Ny, Nx=Nx, nyx=nyx, N1x=N1x) # indiv. log-liks
  logL <- sum(fn$fn * wt)                                    # est. likelihood

  if(opt==TRUE) return(-1 * logL)
  else return(logL)
}

EMloglik.setK <- function(param, x, Nx, N1x, wt=NULL, opt=TRUE, K){
  logL <- 0
  for(k in 1:K){
    logL <- logL + EMloglik(param[c(k,101:107)], x, Nx[[k]], N1x[[k]], wt=NULL, opt=FALSE)
  }
  if(opt==TRUE) return(-1 * logL)
  else return(logL)
}

vEMloglik <- function(beta1,...){
  result <- NULL
  for(i in 1:length(beta1)){
    result <- c(result, EMloglik(param=c(param[1],beta1[i]), x=x, Nx=Nx, N1x=N1x, wt=wt, opt=opt))
  }
  return(result)
}


###############################################################################
## OPTIMIsATION FUNCTIONS
###############################################################################

##-----------------------------------------------------------------------------
## TRUE likelihood function

#' TRUE LIKELIHOOD - only for 2way yet!!!!!!!!!
#' 
TRUE2JK <- function(param, x, Ni, nijk, Nj, alltabs, Nk=NULL, K=NULL, ...){
  if(is.null(K)){                 
    #-- (X,Z) margin given - 2way tables
    # X margin
    if(is.null(dim(Nj))){
      N_jk <- matrix(Nj, ncol=ncol(alltabs), nrow=nrow(alltabs), byrow=T)
    } else{
      N_jk <- Nj
    }
  } else if(length(K)==1 && is.matrix(Ni)){
    #-- K sets of 2way tables

    if(!is.null(nrow(Ni)) && nrow(Ni)!=K) stop("K does not match the number of rows in Ni!!!")
    N_jk <- list()
    for(k in 1:K){
      if(is.null(dim(Nj))){
        N_jk[[k]] <- matrix(Nj, ncol=ncol(alltabs[[k]]), nrow=nrow(alltabs[[k]]), byrow=T)
      } else{
        N_jk[[k]] <- Nj
      }
    }
  }
  else{
    #-- 3way tables  
    stop("under construction...")    
  }
  #-- TRUE log likelihood maximization
#   true <- optim(param, fn = logLfn, gr = scorefn, data.L = dataset, N1j.L = dataset.pop[["all.tab"]], 
#                 hessian = TRUE, control = list(maxit = 20000, fnscale=-1), method="BFGS")
  true <- nlm(maxlik, param, x, Ni, nijk, Njk=N_jk, N1jk=alltabs, K=K, hessian=TRUE)#, print.level=2, check.analyticals=FALSE)
#   print(true)
#   if(true$convergence == 0){
#     info <- infofn(true$par, data.L = dataset, N1j.L = dataset.pop[["all.tab"]]) # information matrix
#   logL <- loglik(true$estimate, x, Ni, nijk, Njk=N_jk, N1jk=alltabs, Li=TRUE)
#   info <- derivs(param=true$estimate, x, Ni, nijk, Njk=N_jk, N1jk=alltabs, info=-true$hessian)
#   print(info)
  ntabs <- nrow(alltabs)
  invInfo <- solve(true$hessian)
  seu <- sqrt(diag(invInfo))
#  Lt <- lt(param=true$estimate, x=x, Ny=Ni, Nx=N_jk, nyx=nijk, N1x=alltabs, log.scale=FALSE)
#  utu <- apply(Lt$divLt, 1, function(xx) matrix(xx, ncol=1) %*% xx)
  # print(rowMeans(utu * Lt$Lt^2)/(mean(Lt$Lt)^2))
#   sumdLt <- sum(Lt$divLt[,2])
#   sumLt <- sum(Lt$Lt)
#   sumdLt2 <- sum(Lt$divLt[,2]*Lt$divLt[,2])
#   sumLt2 <- sum(Lt$Lt*Lt$Lt)
#   sumLtdLt <- sum(Lt$Lt * Lt$divLt[,2])
#   meanLt <- sumLt/ntabs
#   meandLt <- sumdLt/ntabs
#   meanLtdLt <- sumLtdLt/ntabs
#   print(varLt <- ( sumLt2 - ntabs*(meanLt^2) ) / (ntabs-1))
#   print(vardLt <- ( sumdLt2 - ntabs*(meandLt^2) ) / (ntabs-1))
#   print(covLtdLt <- (sumLtdLt - ntabs*meanLt*meandLt) / (ntabs-1))
#   print(varatio <- (meandLt^2/meanLt^2) * ((vardLt/ntabs)/(meandLt^2) - 2*(covLtdLt/ntabs)/(meandLt*meanLt) + (varLt/ntabs)/(meanLt^2)))
#   print(sqrt(invInfo[2,2] * (true$hessian[2,2] + varatio) * invInfo[2,2]))
  # print(alltabs*cov(Lt$divLt))
  
  error <- 1.96 * seu
  cover <- (parp >= true$estimate - error & parp <= true$estimate + error)
#   }
#   else{
#     print(true)
#     stop('optimization true loglikelihood failed') 
#   }
  return(cbind(Coef = true$estimate, SEu = seu, Cover = cover))
}


#' TRUE LIKELIHOOD NEW - only for 2way yet!!!!!!!!!
#' 
TRUE2JKNEW <- function(param, x, Ni, nijk, Nj, alltabs, Nk=NULL, K=NULL, ...){
  if(is.null(K)){                 
    #-- (X,Z) margin given - 2way tables
    # X margin
    if(is.null(dim(Nj))){
      N_jk <- matrix(Nj, ncol=ncol(alltabs), nrow=nrow(alltabs), byrow=T)
    } else{
      N_jk <- Nj
    }
  } else if(length(K)==1 && is.matrix(Ni)){
    #-- K sets of 2way tables
    
    if(!is.null(nrow(Ni)) && nrow(Ni)!=K) stop("K does not match the number of rows in Ni!!!")
    N_jk <- list()
    for(k in 1:K){
      if(is.null(dim(Nj))){
        N_jk[[k]] <- matrix(Nj, ncol=ncol(alltabs[[k]]), nrow=nrow(alltabs[[k]]), byrow=T)
      } else{
        N_jk[[k]] <- Nj
      }
    }
  }
  else{
    #-- 3way tables
    stop("under construction...")
  }

  #-- TRUE log likelihood maximization
  #   true <- optim(param, fn = logLfn, gr = scorefn, data.L = dataset, N1j.L = dataset.pop[["all.tab"]], 
  #                 hessian = TRUE, control = list(maxit = 20000, fnscale=-1), method="BFGS")
  true <- nlm(maxlikNEW, param, x, Ni, nijk, Njk=N_jk, N1jk=alltabs, K=K, hessian=TRUE)#, print.level=2)
  
  #   if(true$convergence == 0){
  #     info <- infofn(true$par, data.L = dataset, N1j.L = dataset.pop[["all.tab"]]) # information matrix
  #   logL <- loglik(true$estimate, x, Ni, nijk, Njk=N_jk, N1jk=alltabs, Li=TRUE)
  #   info <- infofn(true$estimate, x, loglik=logL, Njk=N_jk, N1j.L=alltabs, score=true$gradient, info=true$hessian)
  #   se <- sqrt(diag(info$covar))
  seu <- sqrt(diag(solve(true$hessian)))
  # error <- 1.96 * se
  error <- 1.96 * seu
  cover <- (parp >= true$estimate - error & parp <= true$estimate + error)
  #   }
  #   else{
  #     print(true)
  #     stop('optimization true loglikelihood failed') 
  #   }
  return(cbind(Coef = true$estimate, SEu = seu, Cover = cover))
}


##-----------------------------------------------------------------------------
## Binomial local approximation

#' Approximation to the TRUE NEW likelihood, based on Smoot and Haneuse (2015)
#' 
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


##----------------------------------------------------------------------------_
## Case control approach

#' Case-control only likelihood (GLM with offset)
#' 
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


##-----------------------------------------------------------------------------
## FULL data likelihood

#' Individual-level logistic regression (full pop observed data) !!! 
#' ...(rewrite using our complete data likelihood)
full2JK <- function(parp, x, Ni, Nijk, K=NULL, ...){
  
  if(is.null(K)){
    
    # estimating via complete-data likelihood
#     EMtrueaux <- nlm(EMloglik, p=param, x=xfine, Nx=c(Nxfine), N1x=c(dataset$real.pop[,2]), hessian=TRUE)
#     seu <- sqrt(diag(solve(EMtrueaux$hessian)))
#     error <- 1.96 * seu
#     cover <- (parp >= EMtrueaux$estimate - error & parp <= EMtrueaux$estimate + error)
#     EMtrue <- cbind(Coef = EMtrueaux$estimate, SEu = seu, Cover = cover)
    
    #-- estimating parameters via GLM - Iterative Weighting Least Squares
    full <- glm(Nijk[,2:1] ~ x, family=binomial)    # ??????????????????> Is it correct <????????????
    param <- full$coefficients                   # vector (alpha, beta)
    full.se <-  sqrt(diag(summary(full)$cov.scaled))      # Standard error GLM
    full.error <- 1.96 * full.se
    full.cover <- (parp >= param - full.error & parp <= param + full.error)
    
  } else if(is.matrix(Ni)){
    
    # K sets of 2way tables
    Nijk_glm <- do.call(rbind, Nijk)
    dataset_full <- data.frame(cases=Nijk_glm[,2], controls = Nijk_glm[,1], group=as.factor(rep(1:K, rep(nrow(Nijk[[1]]),K))), x=x)
    full <- glm(cbind(cases, controls) ~ . - cases - controls, data=dataset_full, family=binomial)
    #     full <- glmer(cbind(cases, controls) ~ x + (1 | group), data=dataset_full, family=binomial)#, nAGQ = 9)    ??????????
    param <- coef(full)
    full.var <- diag(summary(full)$cov.scaled)
    full.covintr <- summary(full)$cov.scaled[,1]
    # cc.se <- sqrt(c((cc.var[1] + c(0, cc.var[2:K])) - 2 * c(0,cc.covintr[2:K]),cc.var[(K+1):length(parp)])) #???????????
    full.se <- sqrt(full.var) #?????????????????????????????????????????????????????????????????????
    full.error <- 1.96 * full.se
    full.cover <- (parp >= param - full.error & parp <= param + full.error)
  }  
  else{     
    
    # 3way tables  
    stop("under construction...")    
    
  }
  return(cbind(Coef = param, SE = full.se, Cover = full.cover))
}


##-----------------------------------------------------------------------------
## Survey approaches - using survey package

# Calibration
svy2JK_old <- function(xz, Ni, nijk, Nj, Nk=NULL, k=NULL, ...){ 
#  if(is.null(dim(xz))) stop("calibration for 2way tables under construction...")
  
  # if(is.null(ncol(xz))) stop("'xz' argument must be a column vector or a matrix!!! ")
  results <- NULL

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


##-----------------------------------------------------------------------------
## EM algorithm
EM2JK <- function(param, x, Ny, nyx, Nx, s=1, distr="multinomial", 
                  pop.not.sampled=TRUE, IS=FALSE, maxit=1000, tol=1e-4, K=NULL
                  ){

  #if() stop() # think about checks
  #if(length(Ny)!=2) stop("")

  # probabilities
  npar <- length(param) # number of parameters
  px <- Nx/sum(Nx)
  p1gx0 <- c(plogis(cbind(1,x) %*% param))
  
  # iterative algorithm
  ii=0
  param2 <- param
  paramhist <- loglikhist <- NULL
  diffparam <- tol+1
  while((diffparam > tol) && (maxit > ii)){
#   while(maxit > ii){
    ii <- ii + 1
    # generating pop tables
    if(is.null(K)){
      # sampled margins
      nx <- rowSums(nyx)
      ny <- colSums(nyx)
      J <- nrow(nyx)
      
      p1gx <- c(plogis(cbind(1,x) %*% param))
#       N1x.gen <- N1j.IS(s, N1_=Ny[2], N_jk=Nx, nij=nyx, p1.j=p1gx, distr="binomial")      # generating N1jk's by rows
      N1x.gen <- N1j.IS(s, N1_=Ny[2], N_jk=Nx, nij=nyx, p1.j=p1gx, distr=distr, 
                        pop.not.sampled=pop.not.sampled) # generating N1jk's by columns
      if(pop.not.sampled == TRUE){
        N1x.gen$N_jk <- N1x.gen$N_jk + matrix(nx, nrow=s, ncol=J, byrow=T)
        N1x.gen$N1j <- N1x.gen$N1j + matrix(nyx[,2], nrow=s, ncol=J, byrow=T)
      }
      # weights
      wt <- (1/N1x.gen$di)#/sum(1/N1x.gen$di)
#       w0 <- apply( matrix(dbinom(N1x.gen$N1j[,-J], N1x.gen$N1j[,-J], p1gx0[-J]), nrow=s), 1, prod)
#       wt <- N1x.gen$di/w0
      #     logL0 <- EMloglik(param2, x=x, Nx=N1x.gen$N_jk, N1x=N1x.gen$N1j, opt=FALSE)
    } else if(is.numeric(K) & length(K)==1){       # k sets of tables
      
#       if(ncol(Ny)!=2) stop("Ny must be a matrix ncol=2!!!")
#       if(nrow(Ny)!=K) stop("K does not match the number of rows in Ny!!!")
#       if(ncol(Nx)!=J) stop("Nx must be a matrix ncol=2!!!")
#       if(nrow(Nx)!=K) stop("K does not match the number of rows in Nx!!!")
      Nx.aux <- list()
      N1x.aux <- list()
      d.aux <- list()
      for(k in 1:K){
        # sampled margins
        nx <- rowSums(nyx[[k]])
        ny <- colSums(nyx[[k]])
        J <- nrow(nyx[[k]])
        
        p1gx <- c(plogis(cbind(1,x) %*% param2[c(k,101:107)]))
        N1x.gen <- N1j.IS(s, N1_=Ny[k,2], N_jk=Nx[k,], nij=nyx[[k]], p1.j=p1gx, distr=distr, pop.not.sampled=pop.not.sampled)      # generating N1jk's by columns
        if(pop.not.sampled == TRUE){
          N1x.gen$N_jk <- N1x.gen$N_jk + matrix(nx, nrow=s, ncol=J, byrow=T)
          N1x.gen$N1j <- N1x.gen$N1j + matrix(nyx[[k]][,2], nrow=s, ncol=J, byrow=T)
        }
        Nx.aux[[k]] <- N1x.gen$N_jk
        N1x.aux[[k]] <- N1x.gen$N1j
      }
    } else stop("")

    # optimization
    if(is.numeric(K) & length(K)==1){
      try.EMtrue <- try( EMtrue <- nlm(EMloglik.setK, p=param2, x=x, Nx=Nx.aux,
                                       N1x=N1x.aux, K=K, hessian=TRUE) )#, print.level=2) )
    }
    else{
      if(IS==FALSE) try.EMtrue <- try( EMtrue <- nlm(EMloglik, p=param2, x=x,
                                                     Nx=N1x.gen$N_jk, N1x=N1x.gen$N1j,
                                                     nyx=nyx, hessian=TRUE) )#, print.level=2) ) # Xfine margin
      # else try.EMtrue <- try( EMtrue <- nlm(EMloglik, p=param2, x=x,
      #                                       Nx=N1x.gen$N_jk, N1x=N1x.gen$N1j,
      #                                       wt=wt, nyx=nyx, hessian=TRUE) )#, print.level=2) ) # Xfine margin
      # tests with lt function
      else try.EMtrue <- try( EMtrue <- nlm(minusltl0, p=param2, param0=param, x=x, Ny=Ny,
                                            Nx=N1x.gen$N_jk, nyx=nyx,
                                            N1x=N1x.gen$N1j, wt=1/N1x.gen$di,
                                            hessian=TRUE) )#, print.level=2) ) # Xfine margin
    }
    
    if(class(try.EMtrue)=="try-error"){
      diffparam <- 0
    }
    else{
      diffparam <- abs(dist(EMtrue$estimate - param2))
      
#       cat(paste("sample ",ii,", logL(theta): ",sep=""), EMloglik(param2, x=x, Nx=N1x.gen$N_jk, N1x=N1x.gen$N1j, opt=FALSE), "\n")
#       cat(paste("sample ",ii,", logL(theta+1): ",sep=""), EMloglik(EMtrue$estimate, x=x, Nx=N1x.gen$N_jk, N1x=N1x.gen$N1j, opt=FALSE), "\n")
      paramhist <- rbind(paramhist, c(ii, param2))
      loglikhist <- rbind(loglikhist, c(ii, EMtrue$minimum))
      # print(EMtrue)
      # print(minuslt(param=param2, x=x, Ny=Ny, Nx=N1x.gen$N_jk, nyx=nyx, N1x=N1x.gen$N1j))
      # print(1/N1x.gen$di)
      
      param2 <- EMtrue$estimate
    }
    # plot likelihood
#     for(i in 1:length(beta1.grid)) logl[i] <- EMloglik(param=c(param2[1],beta1.grid[i]), x=x, Nx=N1x.gen$N_jk, N1x=N1x.gen$N1j,opt=FALSE)
#     plot(beta1.grid, logl, type="l")
#     abline(v=beta1.grid[max(logl)==logl])
#     abline(v=parp[2], col="red")
  }
#   print(EMtrue)

  # output
  if(class(try.EMtrue)=="try-error") return(cbind(Coef = rep(NA, npar), SEu = rep(NA, npar), Cover = rep(NA, npar)))
  else{
    # # to use complete-data likelihood function!!!
    # aux2 <- lt(param=param2, x=x, Ny=Ny, Nx=N1x.gen$N_jk, nyx=nyx, N1x=N1x.gen$N1j, deriv=TRUE)
    # info <- matrix(colMeans(aux2$d2fn) + rowMeans(apply(aux2$dfn, 1, function(xx) matrix(xx, ncol=1) %*% xx)), ncol=length(param))
    # invinfo <- solve(info)
    # print(seu <- sqrt(diag(invinfo)))
    
    covUw <- cov(ell.table(param=EMtrue$estimate, x=x, Nx=N1x.gen$N_jk, N1x=N1x.gen$N1j, deriv=TRUE)$dfn)
    invinfoEM <- solve(EMtrue$hessian)
    sandcov <- invinfoEM %*% covUw %*% invinfoEM
    seu <-  sqrt(diag(sandcov))
    
    # seu <- sqrt(diag(solve(EMtrue$hessian)))
    error <- 1.96 * seu
    cover <- (parp >= EMtrue$estimate - error & parp <= EMtrue$estimate + error)
#    print(EMtrue$estimate + c(-error, error))
    
#     cat("\n CI 95% for beta0: (", EMtrue$estimate[1] - error[1],"," , EMtrue$estimate[1] + error[1], ") \n 
#         CI 95% for beta1: (", EMtrue$estimate[2] - error[2],"," , EMtrue$estimate[2] + error[2],") \n 
#         TRUE parameters: ", parp, "\n")

#     par(mfrow=c(2,1))
#     ymin <- min(c(parp[2], paramhist[,3])) - 0.01
#     ymax <- max(c(parp[2], paramhist[,3])) + 0.01
#     plot(paramhist[,1], paramhist[,3], xlab="Iterations", ylab=expression(beta[1]), main=paste("EM evolution - s = ",s, sep=""), ylim=c(ymin, ymax), type="l")
#     abline(h=parp[2])
# #    abline(h=true[2,1])
#     plot(loglikhist[,1], loglikhist[,2], type="l")
    return(cbind(Coef = EMtrue$estimate, SEu = seu, Cover = cover))
#     return(cbind(Coef = EMtrue$estimate))
  }
}


EM2JK2 <- function(param, x, Ny, nyx, Nx, s=1, distr="multinomial", 
                  pop.not.sampled=TRUE, IS=FALSE, maxit=1000, tol=1e-4, K=NULL
                  ){
  
  #if() stop() # think about checks
  #if(length(Ny)!=2) stop("")
  
  # probabilities
  npar <- length(param) # number of parameters
  px <- Nx/sum(Nx)
  p1gx0 <- c(plogis(cbind(1,x) %*% param))
  
    # generating pop tables
    if(is.null(K)){
      # sampled margins
      nx <- rowSums(nyx)
      ny <- colSums(nyx)
      J <- nrow(nyx)
      
      p1gx <- c(plogis(cbind(1,x) %*% param)) #param0))
      #       N1x.gen <- N1j.IS(s, N1_=Ny[2], N_jk=Nx, nij=nyx, p1.j=p1gx, distr="binomial")      # generating N1jk's by rows
      N1x.gen <- N1j.IS(s, N1_=Ny[2], N_jk=Nx, nij=nyx, p1.j=p1gx, distr=distr, 
                        pop.not.sampled=pop.not.sampled) # generating N1jk's by columns
      if(pop.not.sampled == TRUE){
        N1x.gen$N_jk <- N1x.gen$N_jk + matrix(nx, nrow=s, ncol=J, byrow=T)
        N1x.gen$N1j <- N1x.gen$N1j + matrix(nyx[,2], nrow=s, ncol=J, byrow=T)
      }
      # weights
      # wt <- (1/N1x.gen$di)#/sum(1/N1x.gen$di)
      #       w0 <- apply( matrix(dbinom(N1x.gen$N1j[,-J], N1x.gen$N1j[,-J], p1gx0[-J]), nrow=s), 1, prod)
      #       wt <- N1x.gen$di/w0
      #     logL0 <- EMloglik(param2, x=x, Nx=N1x.gen$N_jk, N1x=N1x.gen$N1j, opt=FALSE)
    } else if(is.numeric(K) & length(K)==1){       # k sets of tables
      
      #       if(ncol(Ny)!=2) stop("Ny must be a matrix ncol=2!!!")
      #       if(nrow(Ny)!=K) stop("K does not match the number of rows in Ny!!!")
      #       if(ncol(Nx)!=J) stop("Nx must be a matrix ncol=2!!!")
      #       if(nrow(Nx)!=K) stop("K does not match the number of rows in Nx!!!")
      Nx.aux <- list()
      N1x.aux <- list()
      d.aux <- list()
      for(k in 1:K){
        # sampled margins
        nx <- rowSums(nyx[[k]])
        ny <- colSums(nyx[[k]])
        J <- nrow(nyx[[k]])
        
        p1gx <- c(plogis(cbind(1,x) %*% param2[c(k,101:107)]))
        N1x.gen <- N1j.IS(s, N1_=Ny[k,2], N_jk=Nx[k,], nij=nyx[[k]], p1.j=p1gx, distr=distr, pop.not.sampled=pop.not.sampled)      # generating N1jk's by columns
        if(pop.not.sampled == TRUE){
          N1x.gen$N_jk <- N1x.gen$N_jk + matrix(nx, nrow=s, ncol=J, byrow=T)
          N1x.gen$N1j <- N1x.gen$N1j + matrix(nyx[[k]][,2], nrow=s, ncol=J, byrow=T)
        }
        Nx.aux[[k]] <- N1x.gen$N_jk
        N1x.aux[[k]] <- N1x.gen$N1j
      }
    } else stop("")
    
  # iterative algorithm
  ii=0
  param2 <- param
  paramhist <- loglikhist <- NULL
  diffparam <- tol+1
  while((diffparam > tol) && (maxit > ii)){
    #   while(maxit > ii){
    ii <- ii + 1
    
    # optimization
    if(is.numeric(K) & length(K)==1){
      try.EMtrue <- try( EMtrue <- nlm(EMloglik.setK, p=param2, x=x, Nx=Nx.aux,
                                       N1x=N1x.aux, K=K, hessian=TRUE) )#, print.level=2) )
    }
    else{
      if(IS==FALSE) try.EMtrue <- try( EMtrue <- nlm(EMloglik, p=param2, x=x,
                                                     Nx=N1x.gen$N_jk, N1x=N1x.gen$N1j,
                                                     nyx=nyx, hessian=TRUE) )#, print.level=2) ) # Xfine margin
      # else try.EMtrue <- try( EMtrue <- nlm(EMloglik, p=param2, x=x,
      #                                       Nx=N1x.gen$N_jk, N1x=N1x.gen$N1j,
      #                                       wt=wt, nyx=nyx, hessian=TRUE) )#, print.level=2) ) # Xfine margin
      # tests with lt function
      else try.EMtrue <- try( EMtrue <- nlm(minusltl0, p=param2, param0=param, x=x, Ny=Ny,
                                            Nx=N1x.gen$N_jk, nyx=nyx,
                                            N1x=N1x.gen$N1j, #wt=1/N1x.gen$di,
                                            hessian=TRUE) )#, print.level=2) ) # Xfine margin
    }
    
    if(class(try.EMtrue)=="try-error"){
      diffparam <- 0
    }
    else{
      diffparam <- abs(dist(EMtrue$estimate - param2))
      
      #       cat(paste("sample ",ii,", logL(theta): ",sep=""), EMloglik(param2, x=x, Nx=N1x.gen$N_jk, N1x=N1x.gen$N1j, opt=FALSE), "\n")
      #       cat(paste("sample ",ii,", logL(theta+1): ",sep=""), EMloglik(EMtrue$estimate, x=x, Nx=N1x.gen$N_jk, N1x=N1x.gen$N1j, opt=FALSE), "\n")
      paramhist <- rbind(paramhist, c(ii, param2))
      loglikhist <- rbind(loglikhist, c(ii, EMtrue$minimum))
      # print(EMtrue)
      # print(minuslt(param=param2, x=x, Ny=Ny, Nx=N1x.gen$N_jk, nyx=nyx, N1x=N1x.gen$N1j))
      # print(1/N1x.gen$di)
      
      param2 <- EMtrue$estimate
    }
    # plot likelihood
    #     for(i in 1:length(beta1.grid)) logl[i] <- EMloglik(param=c(param2[1],beta1.grid[i]), x=x, Nx=N1x.gen$N_jk, N1x=N1x.gen$N1j,opt=FALSE)
    #     plot(beta1.grid, logl, type="l")
    #     abline(v=beta1.grid[max(logl)==logl])
    #     abline(v=parp[2], col="red")
  }
  #   print(EMtrue)
  
  # output
  if(class(try.EMtrue)=="try-error") return(cbind(Coef = rep(NA, npar), SEu = rep(NA, npar), Cover = rep(NA, npar)))
  else{
    # # to use complete-data likelihood function!!!
    # aux2 <- lt(param=param2, x=x, Ny=Ny, Nx=N1x.gen$N_jk, nyx=nyx, N1x=N1x.gen$N1j, deriv=TRUE)
    # info <- matrix(colMeans(aux2$d2fn) + rowMeans(apply(aux2$dfn, 1, function(xx) matrix(xx, ncol=1) %*% xx)), ncol=length(param))
    # invinfo <- solve(info)
    # print(seu <- sqrt(diag(invinfo)))
    
    # aux2 <- ltl0(param=param2, param0=param, x=x, Ny=Ny, Nx=N1x.gen$N_jk, nyx=nyx,
    #              N1x=N1x.gen$N1j, deriv=TRUE, corrected_var=TRUE)
    # corrected_se <- sqrt(diag(aux2$cvar))
    # # print("")
    # # print(sqrt(diag(solve(aux$hessian))))
    # # print(sqrt(diag(solve(aux2$info))))
    # seu <- corrected_se
    # print(error <- 1.96 * corrected_se)

    # # !!!! corrected variance??? !!!!
    # wt <- 1 / lt(param=param, x=x, Ny=Ny, Nx=Nx, nyx=nyx, N1x=N1x.gen$N1j, log.scale=FALSE)$fn
    # aux2 <- l_hat(param=param2, x=x, Ny=Ny, Nx=Nx, nyx=nyx, Nt1x=N1x.gen$N1j, wt=wt, deriv=TRUE, corrected_var=TRUE)
    # corrected_se <- sqrt(diag(aux2$cvar))
    # seu <- corrected_se
    # # print("")
    # # print(sqrt(diag(solve(aux$hessian))))
    # # print(sqrt(diag(solve(aux2$info))))
    # # print(corrected_se)
    # error <- 1.96 * corrected_se

    
    print(seu <- sqrt(diag(solve(EMtrue$hessian))))
    print(error <- 1.96 * seu)
    cover <- (parp >= EMtrue$estimate - error & parp <= EMtrue$estimate + error)
    #    print(EMtrue$estimate + c(-error, error))
    
    #     cat("\n CI 95% for beta0: (", EMtrue$estimate[1] - error[1],"," , EMtrue$estimate[1] + error[1], ") \n 
    #         CI 95% for beta1: (", EMtrue$estimate[2] - error[2],"," , EMtrue$estimate[2] + error[2],") \n 
    #         TRUE parameters: ", parp, "\n")
    
#     par(mfrow=c(2,1))
#     ymin <- min(c(parp[2], paramhist[,3])) - 0.01
#     ymax <- max(c(parp[2], paramhist[,3])) + 0.01
#     plot(paramhist[,1], paramhist[,3], xlab="Iterations", ylab=expression(beta[1]), main=paste("EM evolution - s = ",s, sep=""), ylim=c(ymin, ymax), type="l")
#     abline(h=parp[2])
# #    abline(h=true[2,1])
#     plot(loglikhist[,1], loglikhist[,2], type="l")
    return(cbind(Coef = EMtrue$estimate, SEu = seu, Cover = cover))
    #     return(cbind(Coef = EMtrue$estimate))
  }
}

EM2wayIS <- function(param, x, Ny, nyx, Nx, s=1, distr="multinomial", 
                     pop.not.sampled=TRUE, maxit=1000, tol=1e-4){
  
  #if() stop() # think about checks
  #if(length(Ny)!=2) stop("")
  
  # probabilities
  npar <- length(param) # number of parameters
  px <- Nx/sum(Nx)
  p1gx0 <- c(plogis(cbind(1,x) %*% param))
  
  # iterative algorithm
  ii=0
  param2 <- param
  paramhist <- loglikhist <- NULL
  diffparam <- tol+1
  
  # generating pop tables
  # sampled margins
  nx <- rowSums(nyx)
  ny <- colSums(nyx)
  J <- nrow(nyx)
  
  p1gx <- c(plogis(cbind(1,x) %*% param2))
  N1x.gen <- N1j.IS(s, N1_=Ny[2], N_jk=Nx, nij=nyx, p1.j=p1gx0, distr=distr, 
                    pop.not.sampled=pop.not.sampled) # generating N1jk's by columns
  if(pop.not.sampled == TRUE){
    N1x.gen$N_jk <- N1x.gen$N_jk + matrix(nx, nrow=s, ncol=J, byrow=T)
    N1x.gen$N1j <- N1x.gen$N1j + matrix(nyx[,2], nrow=s, ncol=J, byrow=T)
  }
#  w0 <- wt <- N1x.gen$di    # initial weight
#  print(1/w0)
#  hist(1/w0, main="1", breaks=20)
  w0 <- wt <- lt(param2, x, Ny, Nx=N1x.gen$N_jk, nyx, N1x=N1x.gen$N1j, log.scale=FALSE)$fn
#  print(1/lt(param2, x, Ny, Nx=N1x.gen$N_jk, nyx, N1x=N1x.gen$N1j, log.scale=FALSE))    # initial weight
  
  while((diffparam > tol) && (maxit > ii)){
    #   while(maxit > ii){
    ii <- ii + 1

    try.EMtrue <- try( EMtrue <- nlm(EMloglik, p=param2, x=x, Nx=N1x.gen$N_jk, N1x=N1x.gen$N1j, wt=wt, hessian=TRUE) )#, print.level=2) ) # Xfine margin

    if(class(try.EMtrue)=="try-error"){
      diffparam <- 0
    }
    else{
      diffparam <- abs(dist(EMtrue$estimate - param2))
      
      #       cat(paste("sample ",ii,", logL(theta): ",sep=""), EMloglik(param2, x=x, Nx=N1x.gen$N_jk, N1x=N1x.gen$N1j, opt=FALSE), "\n")
      #       cat(paste("sample ",ii,", logL(theta+1): ",sep=""), EMloglik(EMtrue$estimate, x=x, Nx=N1x.gen$N_jk, N1x=N1x.gen$N1j, opt=FALSE), "\n")
      paramhist <- rbind(paramhist, c(ii, param2))
      loglikhist <- rbind(loglikhist, c(ii, EMtrue$minimum))
      
      param2 <- EMtrue$estimate
      
      # updating weights
      p1gxt <- c(plogis(cbind(1,x) %*% param2))
#      wt <-  w0 / apply(matrix(dbinom(N1x.gen$N1j[,-J], N1x.gen$N1j[,-J], p1gxt[-J]), nrow=s), 1, prod)   # updating weights
#      print(1/wt)
#      hist(wt/sum(wt), main=paste(ii), breaks=20)
      wt <-  w0 / lt(param2, x, Ny, Nx=N1x.gen$N_jk, nyx, N1x=N1x.gen$N1j, log.scale=FALSE)$fn
#      print( lt(param2, x, Ny, Nx=N1x.gen$N_jk, nyx, N1x=N1x.gen$N1j, log.scale=FALSE) / w0)              # updating weights
    }
    # # plot likelihood
    #     for(i in 1:length(beta1.grid)) logl[i] <- EMloglik(param=c(param2[1],beta1.grid[i]), x=x, Nx=N1x.gen$N_jk, N1x=N1x.gen$N1j,opt=FALSE)
    #     plot(beta1.grid, logl, type="l")
    #     abline(v=beta1.grid[max(logl)==logl])
    #     abline(v=parp[2], col="red")
  }
  #   print(EMtrue)
  
  # output
  if(class(try.EMtrue)=="try-error") return(cbind(Coef = rep(NA, npar), SEu = rep(NA, npar), Cover = rep(NA, npar)))
  else{
    seu <- sqrt(diag(solve(EMtrue$hessian)))
    error <- 1.96 * seu
    cover <- (parp >= EMtrue$estimate - error & parp <= EMtrue$estimate + error)
#    print(EMtrue$estimate + c(-error, error))
    
    #     cat("\n CI 95% for beta0: (", EMtrue$estimate[1] - error[1],"," , EMtrue$estimate[1] + error[1], ") \n 
    #         CI 95% for beta1: (", EMtrue$estimate[2] - error[2],"," , EMtrue$estimate[2] + error[2],") \n 
    #         TRUE parameters: ", parp, "\n")
    
    #     par(mfrow=c(2,1))
    #     ymin <- min(c(parp[2], paramhist[,3])) - 0.01
    #     ymax <- max(c(parp[2], paramhist[,3])) + 0.01
    #     plot(paramhist[,1], paramhist[,3], xlab="Iterations", ylab=expression(beta[1]), main="EM evolution", ylim=c(ymin, ymax), type="l")
    #     abline(h=parp[2])
    #     plot(loglikhist[,1], loglikhist[,2], type="l")
    return(cbind(Coef = EMtrue$estimate, SEu = seu, Cover = cover))
    #     return(cbind(Coef = EMtrue$estimate))
  }
}


##-----------------------------------------------------------------------------
## Estimated Likelihood

#' Estimated Likelihood Maximum Estimator - eMLE
#' 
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


#' Vectorized version of eMLE for beta1
#' 
VeMLE <- function(beta1, Nt1x, wt,...){
  result <- NULL
  for(i in 1:length(beta1)){
    result <- c(result, l_hat(param=c(param[1],beta1[i]), x, Ny, Nx, nyx, Nt1x, wt)$fn)
  }
  return(result)
}


#' Iterative maximisation - UNDER CONSTRUCTION 
#' iteration must update previous likelihood calculations, 
#' best to do this on likelihood function level? 
ieMLE <- function(param, x, Ny, Nx, nyx, Nt1x, s.mult, wt=NULL, tol=1e-4, size=50, ...){
  results <- NULL
  if(is.null(wt)) wt <- rep(1, max(s.mult))
  for(s in s.mult){
    diffparam <- tol + 1    # difference between consecutive estimates
    allparam <- NULL        # history of estimates
    ii <- 0                 # while counter
    iseq <- seq(1, s, size)   # cutting point for data chuncks
    while(diffparam >= tol && iseq[ii] <= s){
      ii <- ii + 1
      #      ???aux <- nlm(minusl_hat, p=param, x=x, Ny=Ny, Nx=Nx, nyx=nyx, Nt1x=Nt1x[1:iseq[ii],])???
      newparam <- aux$estimate
      allparam <- cbind(allparam, newparam)
      diffparam <- sqrt(sum(param - newparam)^2)
    }
    aux2 <- l_hat(param=newparam, x=x, Ny=Ny, Nx=Nx, nyx=nyx, Nt1x=Nt1x[1:iseq[ii],], 
                  wt=wt[1:iseq[ii]], deriv=TRUE, corrected_var=TRUE)
    corrected_se <- sqrt(diag(aux2$cvar))
    error <- 1.96 * corrected_se
    cover <- (parp >= newparam - error & parp <= newparam + error)
    results <- cbind(results, cbind(Coef = newparam, SE = corrected_se, Cover = cover, s=iseq[ii]))
  }
  return(results)
}


#' Multicore maximisation of eML - UNDER CONSTRUCTION
#' error in foreach function, to think how to declarate functions inside 
#' the environment %dopar%
meMLE <- function(param, x, Ny, Nx, nyx, Nt1x, s.mult, wt=NULL, methods=c("mean","median"), size=50,  ...){
  results <- NULL
  if(is.null(wt)) wt <- rep(1, max(s.mult))
  cl <- makeCluster(2)
  registerDoParallel(cl)
  for(s in s.mult){
    iseq <- seq(1, s, size)   # cutting point for data chuncks
    coefs <- foreach(i=1:length(iseq), .export=c("minus_lhat"), .combine=cbind)  %dopar% nlm(minusl_hat, p=param, x=x, Ny=Ny, Nx=Nx, nyx=nyx, Nt1x=Nt1x[(iseq[ii]+1):iseq[ii+1],])$estimate
    hist(coefs[2,])
    newparam <- apply(median(coefs), row, median)   # median of coeficients?
    #    newparam <- rowMeans(median(coefs))            # mean of coeficients?
    aux2 <- l_hat(param=newparam, x=x, Ny=Ny, Nx=Nx, nyx=nyx, Nt1x=Nt1x[1:s,], wt=wt[1:s], deriv=TRUE, corrected_var=TRUE)
    corrected_se <- sqrt(diag(aux2$cvar))
    error <- 1.96 * corrected_se
    cover <- (parp >= newparam - error & parp <= newparam + error)
    results <- cbind(results, cbind(Coef = newparam, SE = corrected_se, Cover = cover))
  }
  stopCluster(cl)
  return(results)
}


## OLD FUNCTIONS --------------------------------------------------------------
## Importance sampling - (gaussian IS incorporated??????)

#' Estimated likelihood IS
#' 
IS2JK <- function(param, x, Ni, nijk, Nj, Nk=NULL, s.mult, K=NULL, ...){
  
  #   if(!is.null(ncol(x)) && is.null(K)) stop("If x is a matrix then K must be given!!!")
  s <- max(s.mult) # * 2    # max of generated tables
  
  #-- length(N_J) and is.null(N_j) also here are important!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  if(is.null(K)){
    
    #-- 2 x J table
    if(length(Ni)!=2) stop("Ni must be of length 2!!!")
    p1gj.est <- c(plogis(cbind(1,x) %*% param)) # estimated pj|1's
    #    N1j.gen <- N1j.IS(s, N1_=Ni[2], N_jk=Nj, nij=nijk, p1.j=p1gj.est, distr="binomial")      # generating N1jk's
    N1j.gen <- N1j.IS(s, N1_=Ni[2], N_jk=Nj, nij=nijk, p1.j=p1gj.est, distr="multinomial")      # generating N1jk's
    
  } else if(length(K) > length(Nj)){
    
    stop("K does not match the lenght of {N+j}!!!")
    
  } else if(length(K) == 1){
    
    if(is.matrix(Ni)){
      
      #-- K sets of 2xJ tables
      if(ncol(Ni)!=2) stop("Ni must be a matrix ncol=2!!!")
      if(nrow(Ni)!=K) stop("K does not match the number of rows in Ni!!!")
      if(is.list(Nj)) stop("K sets of tables only deal with full marginal covariates dist.!!!")
      N_jk.aux <- list()
      N1jk.aux <- list()
      di.aux <- list()
      for(k in 1:K){
        print(k)
        if(is.null(dim(Nj))){
          N_jk.aux[[k]] <- Nj                             # X margin
        } else{
          N_jk.aux[[k]] <- Nj[k,]                         # X margin
        }
        print(p1gj.est <- c(plogis(cbind(1,x) %*% c(param[k], param[(K+1):length(param)]))))   # probs
        # pop cases
        #         N1j.gen <- N1j.IS(s, N1_=Ni[k,2], N_jk=N_jk.aux[[k]], nij=nijk[[k]], p1.j=p1gj.est, distr="binomial")   # generating N1jk's
        N1j.gen <- N1j.IS(s, N1_=Ni[k,2], N_jk=N_jk.aux[[k]], nij=nijk[[k]], p1.j=p1gj.est, distr="multinomial")   # generating N1jk's
        N1jk.aux[[k]] <- N1j.gen[["N1j"]]           # pop cases
        di.aux[[k]] <- N1j.gen[["di"]]              # weights
        N_jk.aux[[k]] <- N1j.gen[["N_jk"]]          # pop X margins
      }
      
    } else{
      
      #-- 2 x J x K table
      stop("under construction...")
    }
    
  }else if(length(K)>1){  # think in the coarsening situation, is it a k=null or not?
    
    #-- 2 x J table with coarsened X margin
    if(length(Ni)!=2) stop("Ni must be of length 2!!!")
    p1gj.est <- c(plogis(cbind(1,x) %*% param)) # estimated pj|1's
    Njk.gen <- Njk.IS(s, K, Ni_=Ni, N_j=Nj, nij=nijk)            # generating (X,Z) margin
    N1j.gen <- N1j.IS(s, N1_=Ni[2], N_jk=Njk.gen, nij=nijk, p1.j=p1gj.est, distr="binomial")      # generating N1jk's
    #     N1j.gen <- N1j.IS(s, N1_=Ni[2], N_jk=Njk.real, nij=nijk, p1.j=p1gj.est, distr="binomial")      # generating N1jk's
    #     N1j.gen <- N1j.IS(s, N1_, N_jk=N_jk.real, nij=cbind(n0j, n1j), p1.j=p1gj.est, distr="gaussian", param=param, cov_param=summary(r1)$cov.scaled)            # generating N1jk's
    
  } else stop("Check possible table configurations!!!")
  
  #   nj <- rowSums(nijk) #??????????????????????????????????????????????????
  #   ni <- colSums(nijk) #??????????????????????????????????????????????????
  #   NiNEW <- Ni - ni    #??????????????????????????????????????????????????
  
  # optimization
  result <- list()
  for(i in s.mult){
    
    if(is.matrix(Ni)){
      N1j <- sapply(N1jk.aux, function(xx) xx[1:i,], simplify=FALSE)
      di <- sapply(di.aux, function(xx) xx[1:i], simplify=FALSE)
      N_jk <- sapply(N_jk.aux, function(xx) xx[1:i,], simplify=FALSE)
    } else{
      N1j <- N1j.gen[["N1j"]][1:i,]      # pop cases
      di <- N1j.gen[["di"]][1:i]        # weights
      N_jk <- N1j.gen[["N_jk"]][1:i,]    # pop (X,Z) margins
    }
    
    if(any(is.na(N1j))) stop("N1j generated NA")
    if(any(is.na(di))) stop("invalid weight")
    
    #-- log likelihood maximization
    #     print(logLfn(param, data.L = dataset, N_j = N_jk[1:i,], N1j.L = N1j[1:i,], di = di[1:i]))
    #     wmle <- optim(param, fn = logLfn, gr = scorefn, data.L = dataset, N_j = N_jk[1:i,], 
    #                   N1j.L = N1j[1:i,], di = di[1:i], method = "BFGS", control=list(fnscale=-1))
    #     wmle <- optim(param, fn = maxlik, x=x, Ni=Ni, nijk=nijk, Njk = N_jk, N1jk = N1j, di = di, 
    #                   method = "BFGS", hessian=TRUE)
    #     seu <- sqrt(diag(solve(wmle$hessian)))
    #     error <- 1.96 * seu
    #     cover <- (parp >= wmle$par - error & parp <= wmle$par + error)
    #     ISoptim <- cbind(Coef = wmle$par, SEu = seu, Cover = cover)
    
    # w0 <- di/sum(di)
    # print(w0)
    # hist(1/w0, main="1", breaks=20)
    # # print(param)
    # # print(x)
    # # print(Ni+ni)
    # # print(N_jk+rowSums(nijk))
    # # print(nijk)
    # # print(N1j+nijk[,2])
    # print(lt0 <- lt(param, x, Ny=Ni, Nx=N_jk, nyx=nijk, N1x=N1j, log.scale=FALSE))
    # hist(1/lt0, main="1", breaks=20)
    # 
    wmle <- nlm(maxlik, param, x, Ni, nijk, Njk = N_jk, N1jk = N1j, di = di, hessian=TRUE)#, print.level=2)
    
    # # checking if weights change with the estimated param
    # estimate.new <- wmle$estimate
    # tol <- 1e-4
    # diff.new <- tol+1
    # maxit <- 100
    # ii <- 0
    # while((diff.new > tol) && (maxit > ii)){
    #   ii <- ii + 1
    #   J <- nrow(nijk)
    #   p1gj.new <- c(plogis(cbind(1,x) %*% estimate.new)) # estimated pj|1's
    #   wt <-  apply(matrix(dbinom(N1j[,-J], N_jk[,-J], p1gj.new[-J]), nrow=s), 1, prod)   # updating weights
    #   # print(wt)
    # #   hist((wt/w0)/sum(wt/w0), main=paste(ii), breaks=20)
    # #   ltnew <- lt(estimate.new, x, Ny=Ni, Nx=N_jk, nyx=nijk, N1x=N1j, log.scale=FALSE)
    # #   hist((ltnew/lt0)/sum(ltnew/lt0), main=paste(ii), breaks=20)
    # #   
    # # #   # Njk.gen <- Njk.IS(i, K, Ni_=Ni, N_j=Nj, nij=nijk)            # generating (X,Z) margin
    # # #   N1j.gen <- N1j.IS(i, N1_=Ni[2], N_jk=N_jk, nij=nijk, p1.j=p1gj.new, distr="binomial")      # generating N1jk's
    # # #   N1j <- N1j.gen[["N1j"]][1:i,]      # pop cases
    # # #   di.new <- N1j.gen[["di"]][1:i]        # weights
    # # #   N_jk <- N1j.gen[["N_jk"]][1:i,]    # pop (X,Z) margins
    # # #   # di.new <- apply( matrix(dbinom(N1j[,-J], N_jk[,-J], p1gj.new[-J]), nrow=s), 1, prod)
    # # #   print(di.new)
    #   wmle.new <- nlm(maxlik, estimate.new, x, Ni, nijk, Njk = N_jk, N1jk = N1j, di = w0/wt, hessian=TRUE)#, print.level=2)
    # #   # print(wmle.new$estimat11e)
    #   diff.new <- abs(dist(estimate.new - wmle.new$estimate))
    #   estimate.new <- wmle.new$estimate
    # }
    
    
    #     if(wmle$convergence == 0){
    #       divchk(wmle$par, data.L = dataset, N_j = N_jk[1:i,], N1j.L = N1j[1:i,], di = di[1:i])
    #       divchk(wmle$estimate, data.L = dataset, N_j = N_jk[1:i,], N1j.L = N1j[1:i,], di = di[1:i])
    #     logL <- loglik(wmle$estimate, x, Ni, nijk, Njk = N_jk, N1jk=N1j, di, Li=TRUE)
    #     seqbeta1 <- seq(0,1,0.01)
    #     seqpar <- matrix(wmle$estimate, nrow=length(seqbeta1), ncol=length(wmle$estimate), byrow=TRUE)
    #     seqpar[,2] <- seqbeta1
    #     logL <- numeric(nrow(seqpar))
    #     for(ii in 1:nrow(seqpar)){
    #       logL[ii] <- loglik(seqpar[ii,], x, Ni, nijk, Njk = N_jk, N1jk=N1j, di)$logL#/(sum(Ni)^4)
    #     }
    #     plot(seqpar[,2], logL, type="l")
    #
    #     beta1 <- seq(-1, 1, 0.01)
    #     beta2 <- seq(-1, 1, 0.01)
    #     nbeta1 <- length(beta1)
    #     nbeta2 <- length(beta2)
    #     logL <- matrix(0, nrow=nbeta1, ncol=nbeta2)
    # #     logLfn <- function(xx,yy) loglik(c(wmle$estimate[1],xx,yy), x, Ni, nijk, Njk = N_jk, N1jk=N1j, di)$logL
    # #     logL <- outer(beta1,beta2,logLfn)
    #     for(ii in 1:nbeta1){
    #       for(jj in 1:nbeta2){
    #         logL[ii,jj] <- loglik(c(wmle$estimate[1],beta1[ii],beta2[jj]), x, Ni, nijk, Njk = N_jk, N1jk=N1j, di)$logL#/(sum(Ni)^4)
    #       }
    #     }
    # #     persp(beta1, beta2, logL, ticktype="detailed", col="lightblue", main="logLikelihood")
    #     contour(beta1, beta2, logL, main="logLikelihood")
    #     points(wmle$estimate[2], wmle$estimate[3], col="red", pch=18)
    #
    #     print(derivatives <- derivs(wmle$estimate, x, Ni, nijk, Njk = N_jk, N1jk = N1j, di = di))
    #       info <- infofn(wmle$estimate, x, loglik=logL, Njk = N_jk[1:i,], N1j.L=N1j[1:i,], score=wmle$gradient, info=wmle$hessian)
    #     info <- infofn(wmle$estimate, x, Ni, nijk, loglik=logL, Njk=N_jk, N1jk=N1j)
    #     print(info)
    #     print(wmle$hessian)
    #       se <- sqrt(diag(info$covar))
    #       seu <- sqrt(diag(solve(info$info)))
    seu <- sqrt(diag(solve(wmle$hessian)))
    error <- 1.96 * seu
    cover <- (parp >= wmle$estimate - error & parp <= wmle$estimate + error)
    
    # # using weighting EM
    # seu.new <- sqrt(diag(solve(wmle.new$hessian)))
    # error.new <- 1.96 * seu.new
    # cover.new <- (parp >= wmle.new$estimate - error.new & parp <= wmle.new$estimate + error.new)
    
    # corrected variance
    wt <- di/sum(di)
    Jhat <- wmle$hessian
    invJhat <- solve(Jhat)
    aux <- lt(param=wmle$estimate, x=x, Ny=Ni, Nx=N_jk, nyx=nijk, N1x=N1j, log.scale=FALSE, deriv=TRUE)
    Vhat <- (cov(aux$divLt * wt)/(s * mean(aux$Lt * wt)^2))
    invJhat_corrected <- invJhat + invJhat %*% Vhat %*% invJhat
    se_corrected <- sqrt(diag(invJhat_corrected))
    errorc <- 1.96 * se_corrected
    cover_corrected <- (parp >= wmle$estimate - errorc & parp <= wmle$estimate + errorc)
    
    # #       N1jNEW <- N1j - matrix(nijk[,2], nrow=i, ncol=ncol(N1j), byrow=TRUE) #??????????????????????????????????????????????????
    # #       N_jkNEW <- N_jk - matrix(nj, nrow=i, ncol=ncol(N1j), byrow=TRUE)     #??????????????????????????????????????????????????
    # #       
    # #       wmleNEW <- nlm(maxlikNEW, param, x, NiNEW, nijk, Njk = N_jkNEW, N1jk = N1jNEW, di = di, hessian=TRUE)#, print.level=2)
    # #       gc()
    # #       seuNEW <- sqrt(diag(solve(wmleNEW$hessian)))
    # #       errorNEW <- 1.96 * seuNEW
    # #       coverNEW <- (parp >= wmleNEW$estimate - errorNEW & parp <= wmleNEW$estimate + errorNEW)
    #       
    # #       result[[paste(i)]] <- cbind(Coef = wmle$par, SEu = seu, SE = se, Cover = cover)
    # #       result[[paste(i)]] <- cbind(Coef = wmle$estimate, SEu = seu, SE = se, Cover = cover)
    result[[paste(i)]] <- list( IS = cbind(Coef = wmle$estimate, SE = seu, Cover = cover)) 
    #, SEc=se_corrected, Coverc=cover_corrected))#,
    #IS.new = cbind(Coef = wmle.new$estimate, SEu = seu.new, Cover = cover.new))#,
    # #                                   ISoptim = ISoptim)#,
    # #                             cbind(Coef = wmleNEW$estimate, SEu = seuNEW, Cover = coverNEW) )
    # #     }
    # #     else{ 
    # #         print(wmle)
    # #         stop('optimization failed')
    # #     }
  }
  return(list(IS = result))
}

IS2JKlt <- function(param, x, Ni, nijk, Nj, Nk=NULL, s.mult, K=NULL, ...){
  
  #   if(!is.null(ncol(x)) && is.null(K)) stop("If x is a matrix then K must be given!!!")
  s <- max(s.mult) # * 2    # max of generated tables
  
  #-- length(N_J) and is.null(N_j) also here are important!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  if(is.null(K)){
    
    #-- 2 x J table
    if(length(Ni)!=2) stop("Ni must be of length 2!!!")
    p1gj.est <- c(plogis(cbind(1,x) %*% param)) # estimated pj|1's
    #    N1j.gen <- N1j.IS(s, N1_=Ni[2], N_jk=Nj, nij=nijk, p1.j=p1gj.est, distr="binomial")      # generating N1jk's
    N1j.gen <- N1j.IS(s, N1_=Ni[2], N_jk=Nj, nij=nijk, p1.j=p1gj.est, distr="multinomial")      # generating N1jk's
    
  } else if(length(K) > length(Nj)){
    
    stop("K does not match the lenght of {N+j}!!!")
    
  } else if(length(K) == 1){
    
    if(is.matrix(Ni)){
      
      #-- K sets of 2xJ tables
      if(ncol(Ni)!=2) stop("Ni must be a matrix ncol=2!!!")
      if(nrow(Ni)!=K) stop("K does not match the number of rows in Ni!!!")
      if(is.list(Nj)) stop("K sets of tables only deal with full marginal covariates dist.!!!")
      N_jk.aux <- list()
      N1jk.aux <- list()
      di.aux <- list()
      for(k in 1:K){
        print(k)
        if(is.null(dim(Nj))){
          N_jk.aux[[k]] <- Nj                             # X margin
        } else{
          N_jk.aux[[k]] <- Nj[k,]                         # X margin
        }
        print(p1gj.est <- c(plogis(cbind(1,x) %*% c(param[k], param[(K+1):length(param)]))))   # probs
        # pop cases
        #         N1j.gen <- N1j.IS(s, N1_=Ni[k,2], N_jk=N_jk.aux[[k]], nij=nijk[[k]], p1.j=p1gj.est, distr="binomial")   # generating N1jk's
        N1j.gen <- N1j.IS(s, N1_=Ni[k,2], N_jk=N_jk.aux[[k]], nij=nijk[[k]], p1.j=p1gj.est, distr="multinomial")   # generating N1jk's
        N1jk.aux[[k]] <- N1j.gen[["N1j"]]           # pop cases
        di.aux[[k]] <- N1j.gen[["di"]]              # weights
        N_jk.aux[[k]] <- N1j.gen[["N_jk"]]          # pop X margins
      }
      
    } else{
      
      #-- 2 x J x K table
      stop("under construction...")
    }
    
  }else if(length(K)>1){  # think in the coarsening situation, is it a k=null or not?
    
    #-- 2 x J table with coarsened X margin
    if(length(Ni)!=2) stop("Ni must be of length 2!!!")
    p1gj.est <- c(plogis(cbind(1,x) %*% param)) # estimated pj|1's
    Njk.gen <- Njk.IS(s, K, Ni_=Ni, N_j=Nj, nij=nijk)            # generating (X,Z) margin
    N1j.gen <- N1j.IS(s, N1_=Ni[2], N_jk=Njk.gen, nij=nijk, p1.j=p1gj.est, distr="binomial")      # generating N1jk's
    #     N1j.gen <- N1j.IS(s, N1_=Ni[2], N_jk=Njk.real, nij=nijk, p1.j=p1gj.est, distr="binomial")      # generating N1jk's
    #     N1j.gen <- N1j.IS(s, N1_, N_jk=N_jk.real, nij=cbind(n0j, n1j), p1.j=p1gj.est, distr="gaussian", param=param, cov_param=summary(r1)$cov.scaled)            # generating N1jk's
    
  } else stop("Check possible table configurations!!!")
  
  #   nj <- rowSums(nijk) #??????????????????????????????????????????????????
  #   ni <- colSums(nijk) #??????????????????????????????????????????????????
  #   NiNEW <- Ni - ni    #??????????????????????????????????????????????????
  
  # optimization
  result <- list()
  for(i in s.mult){
    
    if(is.matrix(Ni)){
      N1j <- sapply(N1jk.aux, function(xx) xx[1:i,], simplify=FALSE)
      di <- sapply(di.aux, function(xx) xx[1:i], simplify=FALSE)
      N_jk <- sapply(N_jk.aux, function(xx) xx[1:i,], simplify=FALSE)
    } else{
      N1j <- N1j.gen[["N1j"]][1:i,]      # pop cases
      di <- N1j.gen[["di"]][1:i]        # weights
      N_jk <- N1j.gen[["N_jk"]][1:i,]    # pop (X,Z) margins
    }
    
    if(any(is.na(N1j))) stop("N1j generated NA")
    if(any(is.na(di))) stop("invalid weight")
    
    #-- log likelihood maximization
    #     print(logLfn(param, data.L = dataset, N_j = N_jk[1:i,], N1j.L = N1j[1:i,], di = di[1:i]))
    #     wmle <- optim(param, fn = logLfn, gr = scorefn, data.L = dataset, N_j = N_jk[1:i,], 
    #                   N1j.L = N1j[1:i,], di = di[1:i], method = "BFGS", control=list(fnscale=-1))
    #     wmle <- optim(param, fn = maxlik, x=x, Ni=Ni, nijk=nijk, Njk = N_jk, N1jk = N1j, di = di, 
    #                   method = "BFGS", hessian=TRUE)
    #     seu <- sqrt(diag(solve(wmle$hessian)))
    #     error <- 1.96 * seu
    #     cover <- (parp >= wmle$par - error & parp <= wmle$par + error)
    #     ISoptim <- cbind(Coef = wmle$par, SEu = seu, Cover = cover)
    
    # print(w0 <- di)
    # hist(1/w0, main="1", breaks=20)
    # # print(param)
    # # print(x)
    # # print(Ni+ni)
    # # print(N_jk+rowSums(nijk))
    # # print(nijk)
    # # print(N1j+nijk[,2])
    lt0 <- lt(param, x, Ny=Ni, Nx=N_jk, nyx=nijk, N1x=N1j, log.scale=FALSE)
    # hist(1/lt0, main="1", breaks=20)
    
    wmle <- nlm(maxlik, param, x, Ni, nijk, Njk = N_jk, N1jk = N1j, di = lt0, hessian=TRUE)#, print.level=2)
    
    # checking if weights change with the estimated param
    estimate.new <- wmle$estimate
    tol <- 1e-4
    diff.new <- tol+1
    maxit <- 100
    ii <- 0
    while((diff.new > tol) && (maxit > ii)){
      ii <- ii + 1
      # J <- nrow(nijk)
      # p1gj.new <- c(plogis(cbind(1,x) %*% estimate.new)) # estimated pj|1's
      # wt <-  apply(matrix(dbinom(N1j[,-J], N_jk[,-J], p1gj.new[-J]), nrow=s), 1, prod)   # updating weights
      # print(wt)
      # hist((wt/w0)/sum(wt/w0), main=paste(ii), breaks=20)
      ltnew <- lt(estimate.new, x, Ny=Ni, Nx=N_jk, nyx=nijk, N1x=N1j, log.scale=FALSE)
      # hist((ltnew/lt0)/sum(ltnew/lt0), main=paste(ii), breaks=20)
      
      #   # Njk.gen <- Njk.IS(i, K, Ni_=Ni, N_j=Nj, nij=nijk)            # generating (X,Z) margin
      #   N1j.gen <- N1j.IS(i, N1_=Ni[2], N_jk=N_jk, nij=nijk, p1.j=p1gj.new, distr="binomial")      # generating N1jk's
      #   N1j <- N1j.gen[["N1j"]][1:i,]      # pop cases
      #   di.new <- N1j.gen[["di"]][1:i]        # weights
      #   N_jk <- N1j.gen[["N_jk"]][1:i,]    # pop (X,Z) margins
      #   # di.new <- apply( matrix(dbinom(N1j[,-J], N_jk[,-J], p1gj.new[-J]), nrow=s), 1, prod)
      #   print(di.new)
      wmle.new <- nlm(maxlik, estimate.new, x, Ni, nijk, Njk = N_jk, N1jk = N1j, di = lt0/ltnew, hessian=TRUE)#, print.level=2)
      #   # print(wmle.new$estimat11e)
      diff.new <- abs(dist(estimate.new - wmle.new$estimate))
      estimate.new <- wmle.new$estimate
    }
    
    
    #     if(wmle$convergence == 0){
    #       divchk(wmle$par, data.L = dataset, N_j = N_jk[1:i,], N1j.L = N1j[1:i,], di = di[1:i])
    #       divchk(wmle$estimate, data.L = dataset, N_j = N_jk[1:i,], N1j.L = N1j[1:i,], di = di[1:i])
    #     logL <- loglik(wmle$estimate, x, Ni, nijk, Njk = N_jk, N1jk=N1j, di, Li=TRUE)
    #     seqbeta1 <- seq(0,1,0.01)
    #     seqpar <- matrix(wmle$estimate, nrow=length(seqbeta1), ncol=length(wmle$estimate), byrow=TRUE)
    #     seqpar[,2] <- seqbeta1
    #     logL <- numeric(nrow(seqpar))
    #     for(ii in 1:nrow(seqpar)){
    #       logL[ii] <- loglik(seqpar[ii,], x, Ni, nijk, Njk = N_jk, N1jk=N1j, di)$logL#/(sum(Ni)^4)
    #     }
    #     plot(seqpar[,2], logL, type="l")
    #
    #     beta1 <- seq(-1, 1, 0.01)
    #     beta2 <- seq(-1, 1, 0.01)
    #     nbeta1 <- length(beta1)
    #     nbeta2 <- length(beta2)
    #     logL <- matrix(0, nrow=nbeta1, ncol=nbeta2)
    # #     logLfn <- function(xx,yy) loglik(c(wmle$estimate[1],xx,yy), x, Ni, nijk, Njk = N_jk, N1jk=N1j, di)$logL
    # #     logL <- outer(beta1,beta2,logLfn)
    #     for(ii in 1:nbeta1){
    #       for(jj in 1:nbeta2){
    #         logL[ii,jj] <- loglik(c(wmle$estimate[1],beta1[ii],beta2[jj]), x, Ni, nijk, Njk = N_jk, N1jk=N1j, di)$logL#/(sum(Ni)^4)
    #       }
    #     }
    # #     persp(beta1, beta2, logL, ticktype="detailed", col="lightblue", main="logLikelihood")
    #     contour(beta1, beta2, logL, main="logLikelihood")
    #     points(wmle$estimate[2], wmle$estimate[3], col="red", pch=18)
    #
    #     print(derivatives <- derivs(wmle$estimate, x, Ni, nijk, Njk = N_jk, N1jk = N1j, di = di))
    #       info <- infofn(wmle$estimate, x, loglik=logL, Njk = N_jk[1:i,], N1j.L=N1j[1:i,], score=wmle$gradient, info=wmle$hessian)
    #     info <- infofn(wmle$estimate, x, Ni, nijk, loglik=logL, Njk=N_jk, N1jk=N1j)
    #     print(info)
    #     print(wmle$hessian)
    #       se <- sqrt(diag(info$covar))
    #       seu <- sqrt(diag(solve(info$info)))
    seu <- sqrt(diag(solve(wmle$hessian)))
    error <- 1.96 * seu
    cover <- (parp >= wmle$estimate - error & parp <= wmle$estimate + error)
    
    # using weighting EM
    seu.new <- sqrt(diag(solve(wmle.new$hessian)))
    error.new <- 1.96 * seu.new
    cover.new <- (parp >= wmle.new$estimate - error.new & parp <= wmle.new$estimate + error.new)
    
    
    # #       N1jNEW <- N1j - matrix(nijk[,2], nrow=i, ncol=ncol(N1j), byrow=TRUE) #??????????????????????????????????????????????????
    # #       N_jkNEW <- N_jk - matrix(nj, nrow=i, ncol=ncol(N1j), byrow=TRUE)     #??????????????????????????????????????????????????
    # #       
    # #       wmleNEW <- nlm(maxlikNEW, param, x, NiNEW, nijk, Njk = N_jkNEW, N1jk = N1jNEW, di = di, hessian=TRUE)#, print.level=2)
    # #       gc()
    # #       seuNEW <- sqrt(diag(solve(wmleNEW$hessian)))
    # #       errorNEW <- 1.96 * seuNEW
    # #       coverNEW <- (parp >= wmleNEW$estimate - errorNEW & parp <= wmleNEW$estimate + errorNEW)
    #       
    # #       result[[paste(i)]] <- cbind(Coef = wmle$par, SEu = seu, SE = se, Cover = cover)
    # #       result[[paste(i)]] <- cbind(Coef = wmle$estimate, SEu = seu, SE = se, Cover = cover)
    result[[paste(i)]] <- list( IS = cbind(Coef = wmle$estimate, SEu = seu, Cover = cover),
                                IS.new = cbind(Coef = wmle.new$estimate, SEu = seu.new, Cover = cover.new))#,
    # #                                   ISoptim = ISoptim)#,
    # #                             cbind(Coef = wmleNEW$estimate, SEu = seuNEW, Cover = coverNEW) )
    # #     }
    # #     else{ 
    # #         print(wmle)
    # #         stop('optimization failed')
    # #     }
  }
  return(list(IS = result))
}

IS2JKNEW <- function(param, x, Ni, nijk, Nj, Nk=NULL, s.mult, K=NULL, var.cor=FALSE, ...){
  
  #   if(!is.null(ncol(x)) && is.null(K)) stop("If x is a matrix then K must be given!!!")
  s <- max(s.mult) # * 2    # max of generated tables
  
  #-- length(N_J) and is.null(N_j) also here are important!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  if(is.null(K)){
    #-- 2 x J table
    if(length(Ni)!=2) stop("Ni must be of length 2!!!")
    #     p1gj.est <- c(plogis(cbind(1,x) %*% param)) # estimated pj|1's
    p1gj.est <- c(plogis(cbind(1,x) %*% parp)) # true population pj|1's
    N1j.gen <- N1j.IS(s, N1_=Ni[2], N_jk=Nj, nij=nijk, p1.j=p1gj.est,
                      distr="multinomial", pop.not.sampled=TRUE)  # pop cases
    ni <- colSums(nijk) 
    Ni <- Ni - ni         # subtracting sampled from population
  } else if(length(K) > length(Nj)){
    
    stop("K does not match the lenght of {N+j}!!!")
    
  } else if(length(K) == 1){
    
    if(is.matrix(Ni)){
      #-- K sets of 2xJ tables
      if(ncol(Ni)!=2) stop("Ni must be a matrix ncol=2!!!")
      if(nrow(Ni)!=K) stop("K does not match the number of rows in Ni!!!")
      N_jk.aux <- list()
      N1jk.aux <- list()
      di.aux <- list()
      for(k in 1:K){
        if(is.null(dim(Nj))){
          N_jk.aux[[k]] <- Nj                             # X margin
        } else if(ncol(Nj)==nrow(nijk[[K]])){
          N_jk.aux[[k]] <- Nj[k,]                         # X margin
        } else if(is.null(Nk)){
          N_jk.aux[[k]] <- Njk.IS(s, K=c(2,2), Ni_=Ni[k,], N_j=Nj[k,], nij=nijk[[k]]) # generating (X,Z) margin
        } else{
          N_jk.aux[[k]] <- Njk.IS(s, K=c(2,2), Ni_=Ni[k,], N_j=Nj[k,], nij=nijk[[k]], N_k=Nk[k,]) # generating (X,Z) margin
        }   # caution!!! if ncol(Nj) > nrow(nijk)????
        p1gj.est <- c(plogis(cbind(1,x) %*% c(param[k], param[(K+1):length(param)])))   # probs
        N1j.gen <- N1j.IS(s, N1_=Ni[k,2], N_jk=N_jk.aux[[k]], nij=nijk[[k]], p1.j=p1gj.est, 
                          distr="multinomial", pop.not.sampled=TRUE) # generating N1jk's
        N1jk.aux[[k]] <- N1j.gen[["N1j"]]     # pop cases
        di.aux[[k]] <- N1j.gen[["di"]]        # weights
        N_jk.aux[[k]] <- N1j.gen[["N_jk"]]    # pop X margins
        ni <- colSums(nijk[[k]]) 
        Ni[k,] <- Ni[k,] - ni                 # subtracting sample from pop.
      }
      
    } else{
      #-- 2 x J x K table
      stop("under construction...")
    }
    
  } else if(length(K)>1){
    #-- 2 x J table with coarsened X margin
    if(length(Ni)!=2) stop("Ni must be of length 2!!!")
    p1gj.est <- c(plogis(cbind(1,x) %*% param))       # estimated pj|1's
    Njk.gen <- Njk.IS(s, K, Ni_=Ni, N_j=Nj, nij=nijk, N_k=Nk) # generating (X,Z) margin
    N1j.gen <- N1j.IS(s, N1_=Ni[2], N_jk=Njk.gen, nij=nijk, p1.j=p1gj.est, distr="multinomial", 
                      pop.not.sampled=TRUE)           # generating N1jk's
    ni <- colSums(nijk) 
    Ni <- Ni - ni                                     # subtracting sampled from population
  } else stop("Check possible table configurations!!!")
  
  # optimization
  result <- list()
  for(i in s.mult){
    if(is.matrix(Ni)){
      N1j <- sapply(N1jk.aux, function(xx) xx[1:i,], simplify=FALSE)
      di <- sapply(di.aux, function(xx) xx[1:i], simplify=FALSE)
      N_jk <- sapply(N_jk.aux, function(xx) xx[1:i,], simplify=FALSE)
    } else{
      N1j <- N1j.gen[["N1j"]][1:i,]     # pop cases
      di <- N1j.gen[["di"]][1:i]        # weights
      N_jk <- N1j.gen[["N_jk"]][1:i,]   # pop (X,Z) margins
    }
    
    if(any(is.na(N1j))) stop("N1j generated NA")
    if(any(is.na(di))) stop("invalid weight")
    
    # w0 <- di
    # hist(w0/sum(w0), main="1", breaks=20)
    # print(param)
    # print(x)
    # print(Ni+ni)
    # print(N_jk+rowSums(nijk))
    # print(nijk)
    # print(N1j+nijk[,2])
    # print(w0lt <- 1/lt(param, x, Ny=Ni, Nx=N_jk, nyx=nijk, N1x=N1j, log.scale=FALSE))
    # hist(w0lt/sum(w0lt), main="1", breaks=20)
    
    #-- log likelihood maximization
    wmle <- nlm(maxlikNEW, param, x, Ni, nijk, N_jk, N1j, di=di, hessian=TRUE)#, print.level=2)
    
    # print(wtlt <- lt(wmle$estimate, x, Ny=Ni+ni, Nx=N_jk+rowSums(nijk), nyx=nijk, N1x=N1j+nijk[,2], log.scale=FALSE)) / w0lt
    # hist(wtlt/sum(wtlt), main="1", breaks=20)
    
    
    # print("ISNEW")
    invInfo <- solve(wmle$hessian)
    seu <- sqrt(diag(invInfo))
    #     Lt <- lt(param=param, x=x, Ny=Ni+ni, Nx=N_jk+colSums(nijk), nyx=nijk, N1x=N1j+rep(nijk[,2],rep(i,nrow(nijk))), log.scale=FALSE)
    # #     print((t(Lt$divLt) %*% Lt$divLt)) * Lt$Lt^2)/(mean(Lt$Lt)^2))
    #     utu <- apply(Lt$divLt, 1, function(xx) matrix(xx, ncol=1) %*% xx)
    #     # print(rowMeans(utu * Lt$Lt^2)/(mean(Lt$Lt)^2))
    # 
    #     # sumdLt <- sum(Lt$divLt[,2])
    #     # sumLt <- sum(Lt$Lt)
    #     # sumdLt2 <- sum(Lt$divLt[,2]*Lt$divLt[,2])
    #     # sumLt2 <- sum(Lt$Lt*Lt$Lt)
    #     # sumLtdLt <- sum(Lt$Lt * Lt$divLt[,2])
    #     # meanLt <- sumLt/i
    #     # meandLt <- sumdLt/i
    #     # meanLtdLt <- sumLtdLt/i
    #     # varLt <- ( sumLt2 - i*(meanLt^2) ) / (i-1)
    #     # vardLt <- ( sumdLt2 - i*(meandLt^2) ) / (i-1)
    #     # # print(vardLt/i)
    #     # covLtdLt <- (sumLtdLt - i*meanLt*meandLt) / (i-1)
    # #     print(varatio <- (meandLt^2/meanLt^2) * ((vardLt/i)/(meandLt^2) - 2*(covLtdLt/i)/(meandLt*meanLt) + (varLt/i)/(meanLt^2)))
    # # #     print(sqrt(invInfo[2,2] * (wmle$hessian[2,2] + varatio) * invInfo[2,2]))
    # #     print(sqrt(invInfo[2,2] * varatio * invInfo[2,2]))
    #     
    #     # print(cov(Lt$divLt)/i)
    # #     # multivariate delta method - same as taylor expantion for var(U)
    # #     Hs <- cbind(1/meanLt, -meandLt/meanLt^2)
    # #     meanU <- meandLt/meanLt
    # #     print(varU <- Hs %*% (cov(cbind(Lt$divLt[,2], Lt$Lt))/i) %*% t(Hs))
    # # #     aux001 <- rnorm(1000, meandLt[i]/meanLt[i], c(Hs %*% ((1/s[i])*cbind(c(vardLt[i],covLtdLt[i]),c(covLtdLt[i],varLt[i]))) %*% t(Hs)))
    # # #     apprxBias5[i] <- mean(aux001)
    #     # print(i*cov(Lt$divLt))
    # #     print(invInfo + invInfo %*% (i*cov(Lt$divLt)) %*% invInfo)
    # #     print(invInfo + invInfo %*% (i*t(Lt$divLt) %*% Lt$divLt) %*% invInfo)
    # #     print(invInfo %*% (i*cov(Lt$divLt)) %*% invInfo)
    # #     print(invInfo)
    
    error <- 1.96 * seu
    cover <- (parp >= wmle$estimate - error & parp <= wmle$estimate + error)
    
    # corrected variance
    wt <- di/sum(di)
    invJhat <- invInfo
    print(aux <- lt(param=wmle$estimate, x=x, Ny=Ni+ni, Nx=N_jk+colSums(nijk), nyx=nijk, N1x=N1j+rep(nijk[,2],rep(i,nrow(nijk))), log.scale=FALSE, deriv=TRUE))
    Vhat <- (cov(aux$divLt * wt)/(s * mean(aux$Lt * wt)^2))
    invJhat_corrected <- invJhat + invJhat %*% Vhat %*% invJhat
    se_corrected <- sqrt(diag(invJhat_corrected))
    errorc <- 1.96 * se_corrected
    cover_corrected <- (parp >= wmle$estimate - errorc & parp <= wmle$estimate + errorc)
    
    result[[paste(i)]] <- cbind(Coef = wmle$estimate, SEu = seu, Cover = cover, SEc=se_corrected, Coverc=cover_corrected)
  }
  return(list(ISNEW = result))
}

#---- iterative optimization ----#
IS2JKNEWi <- function(param, x, Ny, nyxz, Nxz, byit=5, smax=1000, tol=1e-3, Nk=NULL, K=NULL, ...){
  
  #   if(!is.null(ncol(x)) && is.null(K)) stop("If x is a matrix then K must be given!!!")
  N1xz <- NULL          # pop cases generated
  di <- NULL            # sampling weights
  Nxznew <- NULL        # matrix with complete covariates margin
  snew <- 0             # number of tables generated
  diffparam <- tol + 1  # diff between consecutive est params
  ny <- colSums(nyxz)   # case and control sample sizes
  #   Ny <- Ny - ny         # subtracting sampled obs from population
  result <- list()    
  
  if(length(Ny)!=2) stop("Ny must be of length 2!!!")
  
  while(diffparam > tol && (snew < smax)){
    snew <- snew + byit                      # number of generated tables at the end of this iteration
    p1gxz <- c(plogis(cbind(1,x) %*% param)) # estimated P(Y=1|XZ)
    diffcounts <- -1                         # diff between consecutive eucl dist (N1jobs, N1jexp)
    
    while(diffcounts < 0){
      
      #     if(is.null(K)){
      #-- 2 x J table
      N1xz_gen <- N1j.IS(byit, N1_=Ny[2], N_jk=Nxz, nij=nyxz, p1.j=p1gxz,
                         distr="multinomial", pop.not.sampled=TRUE)
      
      if(snew == byit) diffcounts <- 1
      else diffcounts <- dist(rbind(colMeans(N1xz), Nxz * p1gxz )) - dist(rbind(colMeans(rbind(N1xz, N1xz_gen[["N1j"]])), Nxz * p1gxz))
      #       print(diffcounts)  
    }
    N1xz <- rbind(N1xz, N1xz_gen[["N1j"]])      
    di <- c(di, N1xz_gen[["di"]])                 
    Nxznew <- rbind(Nxznew, N1xz_gen[["N_jk"]])   
    print(colMeans(N1xz))
    
    #     }
    
    if(any(is.na(N1xz))) stop("N1xz generated NA")
    if(any(is.na(di))) stop("invalid weight")
    
    #-- log likelihood maximization
    wmle <- nlm(maxlikNEW, param, x, Ni=Ny-ny, nijk=nyxz, Njk=Nxznew, N1jk=N1xz, di=di, K=K, hessian=TRUE)#, print.level=2)
    seu <- sqrt(diag(solve(wmle$hessian)))
    error <- 1.96 * seu
    cover <- (parp >= wmle$estimate - error & parp <= wmle$estimate + error)
    result[[paste(snew)]] <- cbind(Coef = wmle$estimate, SEu = seu, Cover = cover)
    
    # updating objects
    diffparam <- abs(wmle$estimate - param)
    param <- wmle$estimate
  }
  #   print(nrow(N1xz))
  #   print(snew)
  print(N1xz)
  print(colMeans(Nxznew))
  realN1j <- (dataset[["real.pop"]][,2]-nyxz[,2])
  print(realN1j)
  indN1j <- ((colMeans(Nxznew) %o% (Ny-ny))/sum(Ny))[,2]
  print(indN1j)
  meanN1j <- colMeans(N1xz)
  print(meanN1j)
  print(dist(rbind(realN1j, indN1j, meanN1j)))
  return(list(result[[paste(snew)]], snew))
  #   return(result[[paste(snew)]])
}
