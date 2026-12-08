\name{prepare.casecontrol}
\alias{prepare.casecontrol}
\alias{casecontrol.methods}
\alias{fit.casecontrol}
\title{Researcher data and population-margin adapters}
\description{Prepare explicitly coded individual case-control data and call the existing research estimators. These adapters introduce no new estimator or proposal distribution.}
\usage{
prepare.casecontrol(data, outcome, covariates, Ny, case = "1",
  categorical = character(), references = list(),
  information = c("outcome", "joint", "separate", "partial"),
  profiles = NULL, Nx = NULL, margins = NULL, margin.variable = NULL,
  complete.categories = FALSE, max.profiles = 100)
casecontrol.methods(inputs, research.source = NULL)
fit.casecontrol(inputs, methods = c("IPW"),
  param = rep(0, length(inputs$terms)), s = 1000,
  p1.j = NULL, seed = 1234, max.zero.rounds = 3,
  max.candidates = 10000, max.entries = 1000000,
  research.source = NULL)
}
\arguments{
\item{data,outcome,covariates}{Individual data, the binary outcome column, and selected predictor columns. No incomplete individual records are dropped or imputed.}
\item{Ny,case}{Population totals in Y=0,Y=1 order and the explicitly selected original case category.}
\item{categorical,references}{Predictors treated as factors and an optional named list of reference levels. Numeric predictors retain their supplied scores.}
\item{information}{Outcome totals only, complete joint profile totals, separate margins for two covariates, or one known margin for two covariates.}
\item{profiles,Nx}{Optional profile/category data frame; complete joint counts use column Nx, or supply Nx in the displayed grid order.}
\item{margins,margin.variable}{Long data frame with variable, category, total columns and the known-margin variable for partial information.}
\item{complete.categories,max.profiles}{Confirmation of exhaustive category lists and an interactive profile-allocation limit.}
\item{inputs}{The result of prepare.casecontrol.}
\item{methods,param}{Available method names and starting coefficients in displayed model-matrix order.}
\item{s,p1.j,seed,max.zero.rounds}{Existing IS settings. Blank proposal input uses p1gx.logis(param,x). Both proposal families retain the package sampler and inverse-proposal correction.}
\item{max.candidates,max.entries}{Existing compatible.tables allocation limits. Exceeding them yields no partial enumeration or approximate fallback.}
\item{research.source}{Companion R/methods.R path; defaults to the file beside the package source. Only selected function definitions are evaluated, never a research workflow.}
}
\value{Preparation returns grouped sample counts, profile/design matrices, aligned population information and coding metadata. The method inventory gives availability and limitations. Fitting returns results, per-method errors/warnings, fits, diagnostics, retained tables/banks, inputs and settings.}
\details{
True MLE uses the complete compatible.tables set and unchanged lt/l_hat/minusl_hat definitions with inverse observed information, not the Monte Carlo covariance correction. The mean likelihood is converted to the full-sum scale by adding log(number of tables). The Paper 2 empty-profile mask retains each admissible table and uses 0 log(0)=0.

Joint-margin eMLE uses fit.eMLE.IS unchanged. Its covariance includes the existing Monte Carlo correction. General incomplete-margin IS is not enabled: the Zika-specific two-stage sampler is not reinterpreted for arbitrary data.

The existing corrected MCEM and Louis routines are loaded from research.source. Joint-margin MCEM shares the binomial bank and uses Wakeb initialisation. Incomplete-margin MCEM uses all enumerated tables, equal initial weights and the entered coefficients; no joint margin is estimated. Louis covariance has no additional Monte Carlo correction. Original calibration and weighted-function structural restrictions are retained; calib.X is not enabled. Survey wrapper confidence limits are unavailable because its return value omits the confint endpoints; normal limits are not substituted.

Generic separation detection, arbitrary coarsened constraints, missing individual covariates and large incomplete-margin problems are not implemented. Numerical convergence and finite intervals do not establish existence of a finite MLE or Monte Carlo accuracy. The development package is not a formal release. Final research scripts and their frozen settings are unchanged.
}
