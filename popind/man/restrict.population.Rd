\name{restrict.population}
\alias{restrict.population}
\title{Apply one auditable source-population restriction}
\description{Subset source records using a researcher-specified rule, retain original source provenance and append counts to the restriction history. Call sequentially for successive restrictions.}
\usage{
restrict.population(d, label, variables, values = NULL, condition = NULL,
                    missing = "error")
}
\arguments{
\item{d}{A data frame, ordinarily returned by \code{read.sinasc} or \code{read.sim}, or by an earlier call to this function.}
\item{label}{One nonempty researcher-supplied description of the restriction.}
\item{variables}{Names of all existing variables involved in the restriction. Required even for a supplied condition, so missing values cannot be hidden by \code{\%in\%} or another operation. One variable for membership in \code{values}; one or more for \code{condition}.}
\item{values}{An atomic vector of eligible values without missing values, matched using the original base-R \code{\%in\%} operation. Supply character codes for character-coded fields to avoid unintended comparisons. An empty vector selects no known values.}
\item{condition}{Either a logical vector with exactly one value per current record, or a function of \code{d} returning such a vector. No recycling, expression evaluation, variable recoding or automatic date parsing is performed. Specify exactly one of \code{values} or \code{condition}.}
\item{missing}{One of \code{"error"} (default), \code{"keep"} or \code{"drop"}. Unknown records have a missing value in any declared restriction variable or an \code{NA} condition result. The explicit missing policy overrides the condition result for these records. The default stops rather than silently excluding them.}
}
\value{The retained rows, with all original fields and values unchanged, original \code{provenance} unchanged, and two attributes: \code{restriction.audit}, a data frame of sequential counts, and \code{restriction.rules}, an ordered list describing the rules.}
\details{
The implementation follows canonical Paper 2 lines 197--212 and 250--275: a row restriction followed by reporting the remaining record count. No application-specific eligibility rule is included.

Each audit row records \code{step}, \code{label}, declared \code{variables}, \code{before}, \code{after}, \code{excluded}, \code{missing} (number of unknown records), and \code{missing.action}. Counts refer to the records remaining immediately before that step. Excluded records include unknown records only when the chosen policy is \code{"drop"}.

Each rule retains the label, variable names, allowed values or condition, and missing policy. A supplied logical vector is stored exactly; a supplied function is stored as its deparsed definition. External objects referenced by a function are not frozen or verified: researchers must save those inputs and declare every variable used. The function's complete environment is deliberately not stored. This is a count audit, not a record-level exclusion registry.

No dates, geography, residence/occurrence definitions, hospital codes, outcome definitions, categories or margins are inferred. Conditions may compute temporary quantities, but must return only a logical selection vector. The source provenance continues to describe the raw file and raw row count, not the restricted population. Save the provenance and restriction attributes explicitly before unrelated transformations that might discard them.

Use this function sequentially without other subsetting between calls. Existing audit/rule lengths and the last retained count are checked; count checks cannot detect external changes that preserve row count. A logical vector must be aligned to the current row order. No new class or other dependencies are introduced.
}
\examples{
d <- data.frame(CODE=c("01",NA,"02"), DATE=c("01012020","02012020","03012020"))
d <- restrict.population(d,"Eligible code",variables="CODE",values="01",missing="keep")
d <- restrict.population(d,"Calendar period",variables="DATE",
  condition=function(d) as.Date(d$DATE,"\%d\%m\%Y")<=as.Date("2020-01-02"),
  missing="error")
attr(d,"restriction.audit")
}
