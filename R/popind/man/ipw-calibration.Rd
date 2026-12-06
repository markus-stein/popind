\name{lw}
\alias{lw}
\alias{minuslw}
\alias{data.to.units}
\alias{data.to.counts}
\alias{vec.to.binmatrix}
\alias{calib.X}
\alias{svy2JK}
\title{Original IPW and calibration functions}
\description{Active later definitions copied without changes from the original weighted\_loglik.R and functions\_01.R. All ten added definitions are identical to their canonical Paper 1 counterparts.}
\details{
\code{data.to.units} and \code{data.to.counts} construct the original outcome-stratified design weights. \code{lw} and \code{minuslw} retain the original weighted likelihood, derivatives and covariance calculation. \code{calib.X} retains the original calibration weights. \code{svy2JK} retains the original survey fitting and calibration sequence and \code{confint} inference.

The existing \code{calib.X} calculation is preserved despite a demonstrated balance limitation: requesting totals (50,50) from starting totals (56,44) returns approximately (55.892857,44.136364). Its \code{chol2inv(matrix(...))} expression is unchanged. Tests separately verify exact balance for the supported \pkg{survey} calibration sequence used by \code{svy2JK}.

Existing limitations are preserved: the outcome is binary; \code{calib.X} supports one variable or its existing two-variable binary cross-classification. Its two-variable indexing is not a general categorical cross-classification. \code{lw} rejects a matrix supplied as \code{Nx}. Missing or unsupported categories, singular calibration systems and empty outcome strata are not newly handled.

\code{svy2JK} reads the free variable \code{parp} for simulation coverage. Its legacy two-variable path requires the original column names \code{x} and \code{z}; its wider model-matrix branch is retained unchanged. Coverage is not an application confidence interval, and this wrapper does not return full fit objects or add convergence or separation diagnostics.

Internal helpers \code{deriv.ell}, \code{dell.dp}, \code{d2lw_dp2} and the existing Step 1 derivative functions retain their original calculations. No specialised fitting wrappers are added. Source-equivalence tests require the read-only canonical \code{methods_paper.R} identified by \code{POPIND_SOURCE_FILE}.
}
