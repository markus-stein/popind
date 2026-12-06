\name{check.alignment}
\alias{check.alignment}
\title{Check researcher-specified source-profile to study-category compatibility}
\description{Retain allowed study-category sets and report exact-profile classifications. No dictionary-based compatibility inference, imputation, category selection or population margins.}
\usage{
check.alignment(d, variables, study.categories, mapping,
                unknown.codes = NULL, mapping.provenance = NULL)
}
\arguments{
\item{d}{Source data frame, ordinarily from a reader and explicit population restrictions. Original data are not modified.}
\item{variables}{Distinct existing source fields used together to define a profile. Fields in d and mapping must be character; no automatic type conversion or code normalization occurs.}
\item{study.categories}{Distinct nonmissing study-category labels specified by the researcher.}
\item{mapping}{Data frame containing the source fields and an \code{allowed} list column. Each row is one exact source profile, including explicit NA values if applicable. Allowed entries are character vectors of possible study categories. A singleton identifies one category; multiple categories remain ambiguous. \code{character(0)} explicitly declares a population profile unused by the study. Duplicate source profiles stop. Additional annotation columns are retained.}
\item{unknown.codes}{Optional named list of character codes the researcher explicitly declares unknown in each source field. Actual NA values are always flagged. Codes such as 9 or 09 are not interpreted without this declaration. Codes and matching profiles remain unchanged.}
\item{mapping.provenance}{Optional researcher-supplied mapping source, rationale, author, version or other record, retained verbatim and not treated as official dictionary metadata.}
}
\value{An ordinary list retaining the full mapping; per-record row index, mapping row, status, allowed sets and missing flags; exclusive classification counts in \code{audit}; counts per mapping row in \code{mapping.audit}; declared/observed category correspondence in \code{study.coverage}; categories without a known-source mapping in \code{study.unmatched}; observed profiles; and \code{information} retaining input declarations, researcher mapping provenance, original reader provenance, restriction audit/rules and missing counts.}
\details{
Statuses are \code{unique}, \code{ambiguous}, \code{unmatched}, \code{unused} and \code{missing}. A record is missing when all declared source fields are NA or explicit unknown codes, even if an unrestricted allowed set was supplied. Its supplied allowed set is retained. Partial missingness is flagged separately and does not override a supplied exact-profile mapping: another field may still identify a category. An unlisted profile remains unmatched; missing fields in a mapping are exact NA matches, not wildcards.

Official dictionary definitions stay in datasus.dictionary/search.datasus and are neither copied into the researcher mapping nor used to infer it. Variable-name equality alone implies nothing. Profile tuples are compared directly rather than joined with a separator, avoiding key collisions. No Cartesian completion of unobserved profiles is performed.

Study coverage counts known-source mapping profiles and observed records that allow each category. Fully unknown mapping profiles are excluded from this correspondence calculation. Counts of possible category membership can overlap and are not category totals or margins. A declared mapping with no observed records is distinguished by zero observed.records. Audits count records in the supplied restricted data, not the raw source population. No record is dropped.

The structure follows canonical Paper 2's four-field education audit (ESCMAE, ESCMAE2010, SERIESCMAE, ESCMAEAGR1). Its allowed sets E1|E2, E2|E3, E3|E4 and unrestricted education sets overlap. They must not be treated as disjoint K groups or supplied to compatible.tables as observed margins. The deterministic example tests one synthetic record per listed pattern, not the empirical Paper 2 counts or fits.

A later margin-construction step would require explicit missing/unmatched/unused policies and study/profile ordering. Only scientifically justified uniquely classified records can directly contribute to ordinary category counts; ambiguous sets remain constraints requiring a supported incomplete-information representation. No automatic connection to compatible.tables is implemented. This first checker addresses one study categorical variable derived from one or several source fields; it does not establish joint compatibility of multiple study covariates or geographic/temporal source populations. Mapping matching uses ordinary base-R loops for low-cardinality source profiles; large numbers of distinct profiles may be slow.
}
\examples{
d <- data.frame(CODE=c("01","02","99"))
mapping <- data.frame(CODE=c("01","02","99"))
mapping$allowed <- I(list("A",c("A","B"),c("A","B")))
a <- check.alignment(d,"CODE",c("A","B"),mapping,list(CODE="99"))
a$audit
}
