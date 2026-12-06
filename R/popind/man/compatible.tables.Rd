\name{compatible.tables}
\alias{compatible.tables}
\title{Inspect a bounded set of compatible population contingency tables}
\description{Enumerate small compatible population tables using the unchanged original \code{all2xJ} generator and sample admissibility constraints. No likelihood, estimator, fitting, random generation or inferred joint margin is used.}
\usage{
compatible.tables(nyx, Ny, Nx = NULL, N_j = NULL, N_k = NULL, K = NULL,
                  max.candidates = 10000, max.entries = 1000000)
}
\arguments{
\item{nyx}{A J by 2 matrix of observed sample counts. Rows are categorical covariate profiles; columns are Y=0 and Y=1. Entries must be nonnegative integer counts without missing values.}
\item{Ny}{The two known population outcome totals, ordered Y=0, Y=1. The unknown outcome-total extension is not implemented.}
\item{Nx}{Optional complete joint covariate profile totals, in the same row order as nyx. Supply either Nx or N_j with K, not both. These are supplied totals, not estimates inferred from separate margins.}
\item{N_j}{Observed population totals for groups of consecutive profiles, when the joint profile margin is unknown.}
\item{N_k}{Optional separate totals for the second covariate categories, ordered within each group. Requires all K entries to be equal. Leaving N_k absent imposes no such population constraint.}
\item{K}{Explicit number of profiles in each N_j group; sums to J. Rows are group-major, with the second covariate varying within each group, as in original Njk.IS.}
\item{max.candidates}{Positive finite integer cumulative limit on provisional vectors: within-group grids, the cross-group index grid, and outcome allocation grids. Default 10000. Checked before each expansion; counts include candidates later rejected and intermediate grids, not only compatible tables.}
\item{max.entries}{Positive finite integer limit on entries in guarded intermediate matrices and the returned table/count blocks. Default 1000000. This is an allocation safeguard, not a precise peak-memory byte estimate.}
}
\value{An ordinary list: supplied \code{observed} information and explanatory \code{constraints}; \code{n.tables} and \code{feasible}; population \code{tables}, a J by 2 by n.tables array; \code{N_jk} and \code{N1j}, one row per compatible population table; exact cell \code{ranges} (minimum/maximum); \code{fixed} cells, with NA where not determined; a logical \code{unknown} matrix; and \code{enumeration} limits and cumulative candidate count. N_jk is enumerated, not treated as observed when Nx was not supplied. Zero compatible tables give feasible=FALSE and missing ranges/fixed/unknown, not invented bounds.}
\details{
Outcome allocation uses original functions_01.R all2xJ (line 185) and the residual cell, bounds and case/control lower-bound checks in pop.gen (lines 371--389). The group and separate-margin bookkeeping corresponds to original Njk.IS (line 691); its random generation and IPF proposal are not used. Paper 2 zika_age_fixedN1_loglik (lines 448--469) uses the same sample lower bounds for a binary covariate within age groups. The wrapper exposes the finite compatibility set only; it does not evaluate or extend these likelihoods.

The original all2xJ loses matrix dimensions with some singleton starting sequences. A local wrapper adapter constructs a single candidate directly, or puts a varying sequence first and restores column order afterwards. The original function body is unchanged. No empirical margin is constructed and no particular joint table is chosen from separate margins.

At most 100 profiles are supported, and population totals must not exceed exact integer representation (2^53). Enumeration exceeding a candidate/allocation limit stops with an explicit impractical-enumeration message and returns no partial count, ranges or tables. Limits are conservative: a small final set can still require a prohibited intermediate grid. There is no simulation, importance-sampling or approximate-count fallback.

This first interface requires a known binary outcome margin and either a complete profile margin or grouped covariate totals with explicit row structure. Arbitrary higher-dimensional marginal constraints, coarsened categories and partially observed population cells are not implemented. Fixed cells displayed here are those implied by supplied information and the sample. Empty sample cells alone are not fixed population zeros. The supplied sample must be a subset of the target population; compatibility of definitions is a prior researcher decision.
}
\examples{
nyx <- matrix(c(1,0,0,1,0,1,1,0),4,2,byrow=TRUE)
A <- compatible.tables(nyx,c(4,2),N_j=c(3,3),K=c(2,2))
B <- compatible.tables(nyx,c(4,2),N_j=c(3,3),N_k=c(3,3),K=c(2,2))
C <- compatible.tables(nyx,c(4,2),Nx=c(1,2,2,1))
c(A$n.tables,B$n.tables,C$n.tables)
B$ranges
}
