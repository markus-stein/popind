\name{fit.eMLE}
\alias{fit.eMLE}
\title{Fit the original estimated likelihood without simulation coverage}
\usage{fit.eMLE(param, x, Ny, Nx, nyx, Nt1x, wt = 1)}
\arguments{
\item{param}{Finite starting coefficients, intercept first.}
\item{x}{Numeric covariate values or a matrix, one row per joint profile.}
\item{Ny}{Known population outcome totals, ordered Y=0, Y=1.}
\item{Nx}{Positive joint profile totals, length J, or a matrix matching Nt1x for supplied varying profile totals. Each total must sum to sum(Ny). Separate margins are not completed automatically.}
\item{nyx}{J by 2 nonnegative integer sample counts, columns Y=0, Y=1.}
\item{Nt1x}{At least two rows of admissible population case allocations, J columns ordered like x and Nx. Each row sums to Ny[2] and respects the sample lower bounds.}
\item{wt}{Nonnegative finite scalar or one supplied weight per table, with positive mass. Passed unchanged; no automatic normalisation.}
}
\description{Calls the original minusl_hat through nlm and l_hat for the original corrected covariance. Does not call or replace eMLE, generate tables, sample proposals, or require parp.}
\value{An ordinary list containing estimate, SE, covariance, confint (coefficient-scale 95 percent Wald intervals), logLik, diagnostics and the original optimisation result. Diagnostics include convergence code, iterations, gradients, score, information, eigenvalues and number of supplied tables.}
\details{
The objective retains mean(Lt * wt). Paper 1 production calls normalise inverse proposal-density weights before fitting; this adapter neither infers nor changes that convention. Multiplying all weights by a constant shifts the log-likelihood but leaves its derivatives unchanged. Comparisons of absolute log-likelihood require the same weight convention.

For importance-sampled inputs the caller must supply the correctly paired tables and weights; admissibility checks cannot verify the proposal distribution or completeness of support. A matrix Nx represents explicitly supplied table-specific profiles, not observed joint information inferred from separate margins.

The corrected covariance is exactly the existing inverse-information plus score-variation correction. On deterministic enumerated tables it is displayed only as that calculation, not as evidence about Monte Carlo uncertainty or performance. At least two rows are needed for the covariance calculation. Zero population profiles and rank-deficient coefficient designs are rejected. The original probability-scale arithmetic remains subject to underflow and boundary limitations.

Singular, non-finite or non-positive-definite information/covariance causes an explicit error. nlm codes other than 1 or 2 retain diagnostics but withhold SEs and confidence intervals. No alternative optimiser, variance estimator or statistical method is substituted. Exponentiating the intercept gives baseline odds; exponentiating slopes gives odds ratios per unit of the supplied covariate.
}
\examples{
x <- c(0,1)
Ny <- Nx <- c(6,6)
nyx <- matrix(c(1,1,1,1), nrow=2, byrow=TRUE)
Nt1x <- cbind(1:5,5:1)
fit.eMLE(c(-.3,.4),x,Ny,Nx,nyx,Nt1x,rep(1,5))
}
