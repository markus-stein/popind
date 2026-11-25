\name{datasus.dictionary}
\alias{datasus.dictionary}
\alias{search.datasus}
\title{Discover SINASC and SIM variables using a small offline dictionary index}
\description{Return candidate variables and their dictionary sources, without selecting variables, reading microdata, defining populations, harmonising categories or constructing margins.}
\usage{
datasus.dictionary(dataset = NULL)
search.datasus(query, dataset = NULL, keywords = TRUE)
}
\arguments{
\item{dataset}{\code{"SINASC"}, \code{"SIM"}, a vector of those names, or \code{NULL} for both. Case is ignored.}
\item{query}{One or more literal text queries. Multiple queries are alternatives (OR). Matching ignores case and accents, and normalises whitespace and hyphens for search only. Variable names allow substring matching; text uses whole words/phrases to avoid matching idade inside escolaridade. No regular expressions or automatic variable ranking.}
\item{keywords}{Whether to include explicitly package-added English/Portuguese concept keywords. \code{FALSE} searches only variable names and official text.}
}
\value{A data frame of all indexed or matched candidates. Original official cells are in columns prefixed \code{official_}; package-added keywords and notes have prefix \code{package_}. Source ID/page, dataset/table, documentation version, URL and \code{record_status} identify provenance. The attribute \code{dictionary.sources} includes snapshot filename, publisher, acquisition information, SHA256, MD5 and known version; \code{dictionary.coverage} states the partial scope. Search adds query/options attributes. Empty searches return zero rows with the same columns.}
\details{
Official cells were extracted directly from bundled official PDF tables, with line wrapping replaced by spaces only. Original wording, spellings, types, lengths and codes are retained. For SINASC the official description contains the codes; the source has no separate label/values columns, which remain missing. Missing official metadata is not inferred.

The SINASC snapshot is the official Prefeitura de SÃ£o Paulo dictionary already retained in the thesis, retrieved on 9 September 2026; it does not state a revision or applicable data-year range. The SIM snapshot is the Ministry of Health DO dictionary explicitly updated in July 2025. Neither source establishes field availability in every historical file. No microdata are bundled or downloaded by these functions.

The initial index covers selected education, age, prenatal, date and source-population fields. It is not a complete schema. SINASC \code{ESCMAEAGR1} lists only codes 00--02 in the selected source; this is flagged and not completed using SIM codes. \code{ESCMAEAGR2} is a separately flagged \code{thesis_field_only} candidate from the canonical Paper 2 field inventory, with no invented official description or codes. A zero-result search does not prove that a variable is absent from a dataset.

Package keywords aid concept discovery only. They do not establish equivalence of fields, categories, subjects or data years. No education crosswalk, category selection or recoding is implemented. Original reader and restriction functions are independent of this layer.
}
\examples{
search.datasus("education",dataset="SINASC")
search.datasus("escolaridade",dataset="SIM")
search.datasus(c("prenatal","idade"))
}
