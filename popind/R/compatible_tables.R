# Inspection only: original all2xJ enumeration and pop.gen admissibility checks.
# No likelihood evaluation, optimisation, IPF or random generation.

compatible.tables <- function(nyx,Ny,Nx=NULL,N_j=NULL,N_k=NULL,K=NULL,
                              max.candidates=10000,max.entries=1000000) {
  if(!is.matrix(nyx) || !is.numeric(nyx) || ncol(nyx)!=2L || nrow(nyx)<1L ||
     any(!is.finite(nyx)) || any(nyx<0) || any(nyx!=floor(nyx)))
    stop("nyx must be a nonnegative integer-count matrix with columns Y=0, Y=1.")
  if(!is.numeric(Ny) || !is.null(dim(Ny)) || length(Ny)!=2L ||
     any(!is.finite(Ny)) || any(Ny<0) || any(Ny!=floor(Ny)))
    stop("Ny must contain the two known nonnegative integer outcome totals.")
  for(limit in list(max.candidates,max.entries)) {
    if(!is.numeric(limit) || length(limit)!=1L || !is.finite(limit) ||
       limit<1 || limit!=floor(limit)) stop("Enumeration limits must be positive finite integers.")
  }
  J <- nrow(nyx)
  N <- sum(Ny)
  if(!is.finite(N) || N>2^53) stop("Population total exceeds exact integer representation.")
  if(J>100L) stop("Exact enumeration impractical: at most 100 profiles are supported.")
  if(4*J>max.entries) stop("Exact enumeration impractical: max.entries exceeded.")
  observed <- list(nyx=nyx,Ny=Ny,Nx=Nx,N_j=N_j,N_k=N_k,K=K)
  used <- 0
  # A local allocation guard, not a statistical calculation.
  check.enumeration <- function(n,width) {
    if(!is.finite(n) || n>max.candidates-used || n*width>max.entries)
      stop("Exact enumeration impractical: max.candidates or max.entries exceeded; no complete result returned.")
    used <<- used+n
  }
  # Preserve all2xJ unchanged; avoid its singleton-start matrix drop.
  enumerate <- function(seqs,total=NULL) {
    sizes <- integer(length(seqs))
    for(j in seq_along(seqs)) sizes[j] <- length(seqs[[j]])
    if(all(sizes==1L)) {
      values <- numeric(length(seqs))
      for(j in seq_along(seqs)) values[j] <- seqs[[j]][1]
      if(!is.null(total)) values <- c(values,total-sum(values))
      return(matrix(values,nrow=1))
    }
    first <- which(sizes>1L)[1]
    order <- c(first,seq_along(seqs)[-first])
    aux <- all2xJ(seqs[order],total)
    columns <- match(seq_along(seqs),order)
    if(!is.null(total)) columns <- c(columns,length(seqs)+1L)
    aux[,columns,drop=FALSE]
  }
  if(!is.null(Nx)) {
    if(!is.null(N_j) || !is.null(N_k) || !is.null(K))
      stop("Supply the joint profile margin Nx OR separate margins N_j/N_k with K.")
    if(!is.numeric(Nx) || !is.null(dim(Nx)) || length(Nx)!=J ||
       any(!is.finite(Nx)) || any(Nx<0) || any(Nx!=floor(Nx)) || sum(Nx)!=N)
      stop("Nx must be a length-J integer joint profile margin summing to sum(Ny).")
    information <- "Joint covariate profile margin supplied"
    check.enumeration(1,J)
    N_jk <- matrix(Nx,nrow=1)
  } else {
    if(is.null(N_j) || is.null(K)) stop("Unknown joint margin requires explicit N_j and K.")
    if(!is.numeric(N_j) || !is.null(dim(N_j)) || !length(N_j) ||
       any(!is.finite(N_j)) || any(N_j<0) || any(N_j!=floor(N_j)) || sum(N_j)!=N)
      stop("N_j must contain nonnegative integer group totals summing to sum(Ny).")
    if(!is.numeric(K) || !is.null(dim(K)) || length(K)!=length(N_j) ||
       any(!is.finite(K)) || any(K<1) || any(K!=floor(K)) || sum(K)!=J)
      stop("K must give the number of profiles per group, summing to nrow(nyx).")
    if(!is.null(N_k)) {
      if(any(K!=K[1]) || !is.numeric(N_k) || !is.null(dim(N_k)) ||
         length(N_k)!=K[1] || any(!is.finite(N_k)) || any(N_k<0) ||
         any(N_k!=floor(N_k)) || sum(N_k)!=N)
        stop("N_k requires common categories per group and integer totals summing to sum(Ny).")
    }
    information <- if(is.null(N_k)) "Only N_j supplied; joint profile margin unknown" else
      "Separate N_j and N_k supplied; joint profile margin unknown"
    groups <- vector("list",length(K))
    first <- 1L
    possible <- TRUE
    for(j in seq_along(K)) {
      idx <- first:(first+K[j]-1L)
      lower <- rowSums(nyx[idx,,drop=FALSE])
      if(sum(lower)>N_j[j]) {possible <- FALSE; break}
      if(K[j]==1L) {
        check.enumeration(1,1)
        groups[[j]] <- matrix(N_j[j],nrow=1)
      } else {
        upper <- N_j[j]-sum(lower)+lower
        n.grid <- prod((upper-lower+1)[seq_len(K[j]-1L)])
        check.enumeration(n.grid,K[j])
        if(K[j]==2L) {
          seq1 <- seq(lower[1],upper[1])
          aux <- cbind(seq1,N_j[j]-seq1)
        } else {
          seqs <- vector("list",K[j]-1L)
          for(k in seq_len(K[j]-1L)) seqs[[k]] <- seq(lower[k],upper[k])
          aux <- enumerate(seqs,N_j[j])
        }
        keep <- rep(TRUE,nrow(aux))
        for(k in seq_len(K[j])) keep <- keep & aux[,k]>=lower[k]
        groups[[j]] <- aux[keep,,drop=FALSE]
      }
      first <- first+K[j]
    }
    N_jk <- matrix(numeric(),nrow=0,ncol=J)
    if(possible) {
      sizes <- integer(length(groups))
      for(j in seq_along(groups)) sizes[j] <- nrow(groups[[j]])
      n.grid <- prod(sizes)
      check.enumeration(n.grid,J)
      if(length(groups)==1L) indices <- matrix(seq_len(sizes[1]),ncol=1) else {
        seqs <- vector("list",length(groups))
        for(j in seq_along(groups)) seqs[[j]] <- seq_len(sizes[j])
        indices <- enumerate(seqs)
      }
      N_jk <- matrix(0,nrow=nrow(indices),ncol=J)
      for(i in seq_len(nrow(indices))) {
        first <- 1L
        for(j in seq_along(groups)) {
          idx <- first:(first+K[j]-1L)
          N_jk[i,idx] <- groups[[j]][indices[i,j],]
          first <- first+K[j]
        }
      }
      if(!is.null(N_k)) {
        keep <- rep(TRUE,nrow(N_jk))
        for(i in seq_len(nrow(N_jk)))
          keep[i] <- all(rowSums(matrix(N_jk[i,],nrow=K[1]))==N_k)
        N_jk <- N_jk[keep,,drop=FALSE]
      }
    }
  }
  # Same outcome allocation bounds and sample restrictions as original pop.gen.
  Nt1x <- joint <- matrix(numeric(),nrow=0,ncol=J)
  if(all(colSums(nyx)<=Ny)) {
    for(i in seq_len(nrow(N_jk))) {
      Njk <- N_jk[i,]
      if(any(Njk<rowSums(nyx))) next
      lower <- nyx[,2]
      max.Bin <- pmin(Njk,Ny[2]-sum(lower)+lower)
      if(any(max.Bin<lower)) next
      if(J==1L) {
        check.enumeration(1,4*J)
        aux <- matrix(Ny[2],nrow=1)
      } else {
        check.enumeration(prod((max.Bin-lower+1)[seq_len(J-1L)]),4*J)
        if(J==2L) {
          seq1 <- seq(lower[1],max.Bin[1])
          aux <- cbind(seq1,Ny[2]-seq1)
        } else {
          seqs <- vector("list",J-1L)
          for(j in seq_len(J-1L)) seqs[[j]] <- seq(lower[j],max.Bin[j])
          aux <- enumerate(seqs,Ny[2])
        }
      }
      keep <- rep(TRUE,nrow(aux))
      for(j in seq_len(J)) keep <- keep & aux[,j]>=lower[j] &
        aux[,j]<=max.Bin[j] & Njk[j]-aux[,j]>=nyx[j,1]
      aux <- aux[keep,,drop=FALSE]
      if((nrow(Nt1x)+nrow(aux))*4*J>max.entries)
        stop("Exact enumeration impractical: result storage exceeds max.entries.")
      Nt1x <- rbind(Nt1x,aux)
      joint <- rbind(joint,matrix(Njk,nrow=nrow(aux),ncol=J,byrow=TRUE))
    }
  }
  labels <- rownames(nyx)
  if(is.null(labels)) labels <- as.character(seq_len(J))
  tables <- array(0,dim=c(J,2,nrow(Nt1x)),dimnames=list(labels,c("Y=0","Y=1"),NULL))
  minimum <- maximum <- fixed <- matrix(NA_real_,J,2,dimnames=list(labels,c("Y=0","Y=1")))
  for(i in seq_len(nrow(Nt1x))) {
    tables[,1,i] <- joint[i,]-Nt1x[i,]
    tables[,2,i] <- Nt1x[i,]
  }
  if(nrow(Nt1x)>0L) {
    for(j in seq_len(J)) for(y in 1:2) {
      minimum[j,y] <- min(tables[j,y,])
      maximum[j,y] <- max(tables[j,y,])
      if(minimum[j,y]==maximum[j,y]) fixed[j,y] <- minimum[j,y]
    }
  }
  list(information=information,observed=observed,
    constraints=c("All cells are nonnegative integers and at least the observed sample cells.",
      "Outcome totals equal Ny.",if(is.null(Nx)) "Joint profile totals satisfy N_j and, if supplied, N_k." else "Joint profile totals equal Nx."),
    n.tables=nrow(Nt1x),feasible=nrow(Nt1x)>0L,tables=tables,
    N_jk=joint,N1j=Nt1x,ranges=list(minimum=minimum,maximum=maximum),
    fixed=fixed,unknown=minimum!=maximum,
    enumeration=list(candidates=used,max.candidates=max.candidates,max.entries=max.entries))
}
