# Offline variable discovery. Official cells and package search keywords are separate.

datasus.dictionary <- function(dataset=NULL) {
  if(!is.null(dataset)) {
    if(!is.character(dataset) || !length(dataset) || anyNA(dataset) ||
       any(!toupper(dataset) %in% c("SINASC","SIM")))
      stop("dataset must be SINASC, SIM, or NULL.")
    dataset <- toupper(dataset)
  }
  path <- system.file("dictionaries",package="popind")
  d <- utils::read.csv(file.path(path,"variables.csv"),colClasses="character",
    na.strings="",stringsAsFactors=FALSE,check.names=FALSE,encoding="UTF-8")
  sources <- utils::read.csv(file.path(path,"sources.csv"),colClasses="character",
    na.strings="",stringsAsFactors=FALSE,check.names=FALSE,encoding="UTF-8")
  if(!is.null(dataset)) d <- d[d$dataset %in% dataset,,drop=FALSE]
  j <- match(d$source_id,sources$source_id)
  d$documentation_version <- sources$documentation_version[j]
  d$source_url <- sources$source_url[j]
  attr(d,"dictionary.sources") <- sources[sources$source_id %in% d$source_id,,drop=FALSE]
  attr(d,"dictionary.coverage") <- "Partial discovery index; documentation version is not data-year applicability."
  d
}

search.datasus <- function(query,dataset=NULL,keywords=TRUE) {
  if(!is.character(query) || !length(query) || anyNA(query) || any(!nzchar(trimws(query))))
    stop("Supply one or more nonempty text queries.")
  if(!is.logical(keywords) || length(keywords)!=1L || is.na(keywords))
    stop("keywords must be TRUE or FALSE.")
  d <- datasus.dictionary(dataset)
  sources <- attr(d,"dictionary.sources")
  coverage <- attr(d,"dictionary.coverage")
  fields <- c("variable","official_label","official_description","official_values",
              "official_characteristics")
  if(keywords) fields <- c(fields,"package_keywords")
  query <- tolower(iconv(enc2utf8(query),from="UTF-8",to="ASCII//TRANSLIT"))
  query <- trimws(gsub("[[:space:]_-]+"," ",query))
  if(anyNA(query)) stop("Query could not be converted for accent-insensitive search.")
  found <- rep(FALSE,nrow(d))
  for(nm in fields) {
    text <- d[[nm]]
    text[is.na(text)] <- ""
    text <- tolower(iconv(enc2utf8(text),from="UTF-8",to="ASCII//TRANSLIT"))
    text[is.na(text)] <- ""
    text <- gsub("[[:space:]_-]+"," ",text)
    for(term in query) {
      if(nm=="variable") found <- found | grepl(term,text,fixed=TRUE) else
        found <- found | grepl(paste0(" ",term," "),
          paste0(" ",gsub("[^a-z0-9]+"," ",text)," "),fixed=TRUE)
    }
  }
  d <- d[found,,drop=FALSE]
  attr(d,"dictionary.sources") <- sources[sources$source_id %in% d$source_id,,drop=FALSE]
  attr(d,"dictionary.coverage") <- coverage
  attr(d,"search.query") <- query
  attr(d,"search.keywords") <- keywords
  d
}
