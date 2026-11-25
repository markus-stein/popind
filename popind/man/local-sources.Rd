\name{local-sources}
\alias{read.sinasc}
\alias{read.sim}
\title{Read local SINASC and SIM source files}
\description{Read source records without defining a study population, constructing categories or margins, or accessing a remote source.}
\usage{
read.sinasc(file, member = NULL, sep = ";", na.strings = "",
            fileEncoding = "", source.url = NULL)
read.sim(file, sep = ";", na.strings = "", fileEncoding = "",
         source.url = NULL)
}
\arguments{
\item{file}{One existing local file. SINASC: CSV or ZIP containing CSV. SIM: CSV, DBF or DBC.}
\item{member}{Exact CSV member name within a ZIP. May be omitted only when exactly one CSV is present. No file is extracted by the SINASC reader.}
\item{sep}{CSV field separator. Default semicolon, as in the thesis sources.}
\item{na.strings}{Explicit missing-value strings. Default empty string, as in the thesis CSV reading. Literal \code{"NA"} and sentinel codes such as \code{"99"} remain codes unless explicitly listed. Applies to character fields for DBF/DBC.}
\item{fileEncoding}{Optional CSV encoding. ZIP member connections use this encoding when supplied. No DBF/DBC encoding conversion is performed; a nonempty value is rejected for those formats.}
\item{source.url}{Optional researcher-supplied source URL recorded as provenance only. It is not accessed or verified.}
}
\value{A data frame with all source rows and fields and an attribute \code{provenance}: system, absolute file path, format, ZIP member if applicable, file MD5, file size and modification time, reading time, supplied source URL, reader, parsing options, row count and field names. Save this attribute separately before processing that might discard it.}
\details{
CSV field names are not repaired and all fields are read as character, preserving leading zeros and original DATASUS codes. Dates remain source strings. No trimming, capitalization, category conversion, row filtering or selection of study fields is performed.

The reading calculations reuse \code{utils::read.csv}, \code{unz}, character columns, empty-string missing values and \code{tools::md5sum} from canonical Paper 1 lines 3541--3553 and Paper 2 lines 182--188 and 224--231. SIM DBC reading uses the original \code{read.dbc::read.dbc(file, as.is=TRUE)}. DBF uses the underlying \code{foreign::read.dbf(file, as.is=TRUE)} reader directly. Their character fields retain codes and their native numeric/logical fields retain the types returned by those readers. Zeros absent from a source numeric field cannot be recovered. Blank values and DBF missing values already combined by a source reader cannot be distinguished retrospectively.

\pkg{read.dbc} and \pkg{foreign} are optional dependencies; readers requiring an unavailable package stop and never install it. The DBC reader creates a transient DBF through its existing dependency implementation. Reading loads the full file into memory; there is no streaming or automatic schema/year harmonisation. Unsupported formats are rejected.

Source checksums identify local bytes and do not establish official authenticity. Study dates, residence restrictions, hospital selection, event definitions, compatibility checks and separate versus joint population margins remain subsequent explicit researcher decisions. No unavailable joint margin is constructed.
}
