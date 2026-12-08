# Original Paper 1 sampling, inverse-proposal weights and fitting sequence.
fit.eMLE.IS <- function(param, x, Ny, Nx, nyx, s, p1.j,
                        distr=c("binomial","multinomial"), max.zero.rounds=3,
                        seed=NULL, fit=TRUE){
  distr <- match.arg(distr)
  if(!is.logical(fit) || length(fit)!=1L || is.na(fit))stop("fit must be TRUE or FALSE")
  if(!is.matrix(nyx) || !is.numeric(nyx) || ncol(nyx)!=2 || nrow(nyx)<2 ||
     any(!is.finite(nyx)) || any(nyx<0) || any(nyx!=floor(nyx)))
    stop("nyx must be a J by 2 nonnegative integer matrix, J >= 2.")
  J <- nrow(nyx)
  if(!is.numeric(Ny) || !is.null(dim(Ny)) || length(Ny)!=2 ||
     any(!is.finite(Ny)) || any(Ny<colSums(nyx)) || any(Ny!=floor(Ny)) ||
     sum(Ny)<=0 || sum(Ny)>2^53)
    stop("Ny must contain compatible integer outcome totals, ordered Y=0, Y=1.")
  if(!is.numeric(Nx) || !is.null(dim(Nx)) || length(Nx)!=J ||
     any(!is.finite(Nx)) || any(Nx<=0) || any(Nx!=floor(Nx)) ||
     sum(Nx)!=sum(Ny) || any(Nx<rowSums(nyx)))
    stop("Nx must be a fixed positive integer joint-margin vector, in sample profile order.")
  if(!is.numeric(x) || any(!is.finite(x)) ||
     (is.null(dim(x)) && length(x)!=J) ||
     (!is.null(dim(x)) && (!is.matrix(x) || nrow(x)!=J || ncol(x)<1)))
    stop("x must contain finite covariates in sample profile order.")
  if(!is.numeric(param) || !is.null(dim(param)) ||
     length(param)!=ncol(cbind(1,x)) || any(!is.finite(param)) ||
     qr(cbind(1,x))$rank<ncol(cbind(1,x)))
    stop("param must match a full-rank cbind(1,x) design.")
  if(!is.numeric(s) || length(s)!=1 || !is.finite(s) || s<2 ||
     s!=floor(s) || s>.Machine$integer.max)
    stop("s must be an integer number of accepted allocations, at least 2.")
  if(!is.numeric(p1.j) || !is.null(dim(p1.j)) || length(p1.j)!=J ||
     any(!is.finite(p1.j)) || any(p1.j<0 | p1.j>1))
    stop("p1.j must contain one finite proposal probability per profile.")
  if(Ny[2]>sum(nyx[,2]) && any(p1.j<=0 | p1.j>=1))
    stop("Non-deterministic proposals require p1.j strictly between 0 and 1 for full support.")
  if(!is.numeric(max.zero.rounds) || length(max.zero.rounds)!=1 ||
     !is.finite(max.zero.rounds) || max.zero.rounds<1 ||
     max.zero.rounds!=floor(max.zero.rounds) || max.zero.rounds>.Machine$integer.max)
    stop("max.zero.rounds must be a positive integer.")
  if(!is.null(seed)){
    if(!is.numeric(seed) || length(seed)!=1 || !is.finite(seed) ||
       seed<0 || seed!=floor(seed) || seed>.Machine$integer.max)
      stop("seed must be NULL or a nonnegative integer within R's seed range.")
    existed <- exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
    if(existed) old <- get(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
    on.exit(if(existed) assign(".Random.seed",old,envir=.GlobalEnv) else
            if(exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE))
              rm(".Random.seed",envir=.GlobalEnv),add=TRUE)
    set.seed(seed)
  }
  proposal <- N1j.IS(s=s,N1_=Ny[2],N_jk=Nx,nij=nyx,p1.j=p1.j,
                     distr=distr,pop.not.sampled=FALSE,max.zero.rounds=max.zero.rounds)
  if(!is.numeric(proposal$di) || length(proposal$di)!=s ||
     any(!is.finite(proposal$di)) || any(proposal$di<=0))
    stop("Proposal probabilities must be positive and finite, one per allocation.")
  inv <- 1/proposal$di
  if(any(!is.finite(inv))) stop("Inverse-proposal weights overflowed.")
  total <- sum(inv)
  if(!is.finite(total) || total<=0) stop("Sum of inverse-proposal weights overflowed or is invalid.")
  wt <- inv/total
  if(any(!is.finite(wt)) || any(wt<=0)) stop("Normalised inverse-proposal weights are invalid or underflowed.")
  fit <- if(fit) fit.eMLE(param=param,x=x,Ny=Ny,Nx=Nx,nyx=nyx,
                  Nt1x=proposal$N1j,wt=wt) else NULL
  list(fit=fit,proposal=proposal,weights=wt,rejection_info=proposal$rejection_info,
       inputs=list(param=param,x=x,Ny=Ny,Nx=Nx,nyx=nyx,s=s,p1.j=p1.j,
                   distr=distr,max.zero.rounds=max.zero.rounds,seed=seed),
       logLik_scale="Original mean with normalised inverse-proposal weights; not necessarily the absolute log of the unnormalised finite likelihood sum.")
}
