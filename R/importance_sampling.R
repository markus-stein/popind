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

