\name{popind-package}
\alias{popind-package}
\alias{popind}
\alias{lt}
\alias{p1gx.logis}
\alias{all2xJ}
\alias{N1j.IS}
\alias{l_hat}
\alias{minusl_hat}
\alias{eMLE}
\docType{package}
\title{popind: Combining Population and Individual-Level Information}
\description{A working-name package containing the selected, unchanged statistical core from Markus Stein's original code and accepted canonical Paper 1 script.}
\details{
Only \code{N1j.IS} uses the differing canonical definition. Its \code{max.zero.rounds}, \code{complete_IS_rejection} condition and rejection diagnostics are preserved.

Package issue: \code{eMLE} reads the free variable \code{parp} for simulation coverage. This dependency has not been removed or given a new interface. The reference vector must match the coefficient vector. Coverage is not an application confidence interval.

The original numerical and input limitations remain. No general incomplete-margin interface, revised boundary arithmetic or new estimator is provided. Source-equivalence tests require \code{POPIND_SOURCE_FILE} to identify the read-only canonical \code{paper1.R}; sourcing that file defines functions only. Runtime imports are \pkg{stats}, \pkg{MASS} (the Gaussian proposal), \pkg{survey} and \pkg{matrixStats} (IPW and calibration).

This bundled development package supports the research companion. Author-owned code is licensed under GPL (>= 3), subject to retained third-party terms. It is not a formal package release and no successful R CMD check is claimed.
}
