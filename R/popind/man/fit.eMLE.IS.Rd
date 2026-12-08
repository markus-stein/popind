\name{fit.eMLE.IS}
\alias{fit.eMLE.IS}
\title{Fit the Existing Estimated Likelihood Using Importance Sampling}
\usage{
fit.eMLE.IS(param, x, Ny, Nx, nyx, s, p1.j,
            distr = c("binomial", "multinomial"), max.zero.rounds = 3,
            seed = NULL, fit = TRUE)
}
\arguments{
\item{fit}{Whether to fit after generating the bank. FALSE returns the same retained tables and normalised inverse-proposal weights without optimisation; the default TRUE preserves the existing calculation.}

\item{param}{Finite starting coefficients, including the intercept.}
\item{x}{Numeric vector or matrix of covariates, one row per joint profile.}
\item{Ny}{Population totals ordered outcome 0, outcome 1.}
\item{Nx}{Fixed positive integer joint covariate profile totals, in sample row order. Separate margins are not accepted or converted to a joint margin.}
\item{nyx}{Integer sample-count matrix: profiles in rows; outcome 0 and outcome 1 in columns.}
\item{s}{Number of accepted allocations, at least two.}
\item{p1.j}{One proposal probability per profile, in the same order. Probabilities must be strictly between zero and one unless the population case total equals the observed case total and the allocation is unique.}
\item{distr}{Original binomial or multinomial proposal.}
\item{max.zero.rounds}{Original bound on consecutive replacement rounds accepting no allocations. This is not a total runtime limit.}
\item{seed}{Optional nonnegative integer seed. If supplied, the caller's random-number state is restored even after an error. With NULL, the caller's stream is used and advanced. Reproduction also requires the same R RNG configuration.}
}
\value{An ordinary list containing \code{fit} (the unchanged \code{fit.eMLE} result), \code{proposal} (including generated case allocations, profile totals and proposal probabilities), \code{weights}, \code{rejection_info}, recorded \code{inputs}, and \code{logLik_scale}.}
\description{Calls \code{N1j.IS} once and then \code{fit.eMLE}, using the original normalised inverse-proposal weights. All allocations and weights remain fixed throughout optimisation. No new estimator or likelihood is introduced.}
\details{
Only fixed joint margins and complete population allocations are supported. Gaussian proposals, varying margins and incomplete margins are excluded. Profile order is preserved, not sorted or inferred.
Weights are \code{(1 / proposal$di) / sum(1 / proposal$di)}. Nonpositive/nonfinite probabilities and overflow or underflow in this calculation cause explicit errors. Complete rejection retains the original \code{complete_IS_rejection} condition.
The original likelihood and corrected covariance are unchanged. The reported log-likelihood uses a mean with normalised weights and is not necessarily the absolute log of the unnormalised finite sum. For a fixed admissible set of K tables, under valid rejection sampling, s times the reported likelihood converges to the finite sum divided by K. A finite Monte Carlo approximation need not equal exact enumeration. A small proposal or accepted sample does not establish adequate Monte Carlo precision.
Corrected standard errors and Wald intervals are obtained by \code{fit.eMLE}. Exponentiating the intercept yields baseline odds; exponentiating slopes yields odds ratios for their specified covariate increments. Existing probability-scale numerical limitations remain.
}
\seealso{\code{\link{fit.eMLE}}, \code{\link{N1j.IS}}}
\examples{
fit <- fit.eMLE.IS(c(-.3,.4), c(0,1), c(6,6), c(6,6),
                  matrix(1,2,2), s=100, p1.j=c(.35,.65), seed=1234)
fit$fit$estimate
fit$rejection_info
}
