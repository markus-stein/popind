# Researcher-specified compatibility sets, following the Paper 2 education audit.
# Exact profile matching only; no category allocation or population margins.

check.alignment <- function(d,variables,study.categories,mapping,
                            unknown.codes=NULL,mapping.provenance=NULL) {
  if(!is.data.frame(d) || !is.data.frame(mapping)) stop("d and mapping must be data frames.")
  if(!is.character(variables) || !length(variables) || anyNA(variables) ||
     anyDuplicated(variables) || any(!nzchar(variables))) stop("Declare distinct source variables.")
  if(!is.character(study.categories) || !length(study.categories) ||
     anyNA(study.categories) || anyDuplicated(study.categories) ||
     any(!nzchar(study.categories))) stop("Supply distinct nonmissing study categories.")
  for(nm in variables) {
    if(sum(names(d)==nm)!=1L || sum(names(mapping)==nm)!=1L ||
       !is.character(d[[nm]]) || !is.character(mapping[[nm]]))
      stop("Source and mapping fields must occur once and be character: ",nm)
  }
  if(sum(names(mapping)=="allowed")!=1L || !is.list(mapping$allowed))
    stop("mapping must have an allowed list column of character vectors.")
  for(i in seq_len(nrow(mapping))) {
    a <- mapping$allowed[[i]]
    if(!is.character(a) || anyNA(a) || anyDuplicated(a) ||
       any(!a %in% study.categories)) stop("Each allowed set must contain distinct declared study categories, or character(0).")
  }
  if(anyDuplicated(mapping[,variables,drop=FALSE])) stop("Mapping contains duplicate source profiles.")
  if(is.null(unknown.codes)) unknown.codes <- list()
  if(!is.list(unknown.codes) || (length(unknown.codes) &&
     (is.null(names(unknown.codes)) || anyNA(names(unknown.codes)) ||
      anyDuplicated(names(unknown.codes)) || any(!names(unknown.codes) %in% variables))))
    stop("unknown.codes must be a named list for declared source variables.")
  for(nm in names(unknown.codes)) {
    if(!is.character(unknown.codes[[nm]]) || anyNA(unknown.codes[[nm]]))
      stop("Unknown codes must be explicit character values.")
  }
  patterns <- unique(d[,variables,drop=FALSE])
  rownames(patterns) <- NULL
  records <- data.frame(row=seq_len(nrow(d)),mapping.row=rep(NA_integer_,nrow(d)),
    status=rep("unmatched",nrow(d)),n.allowed=integer(nrow(d)),
    missing.any=rep(FALSE,nrow(d)),missing.all=rep(TRUE,nrow(d)),stringsAsFactors=FALSE)
  allowed <- vector("list",nrow(d))
  map.missing <- rep(TRUE,nrow(mapping))
  for(nm in variables) {
    missing <- is.na(d[[nm]]) | d[[nm]] %in% unknown.codes[[nm]]
    records$missing.any <- records$missing.any | missing
    records$missing.all <- records$missing.all & missing
    map.missing <- map.missing & (is.na(mapping[[nm]]) | mapping[[nm]] %in% unknown.codes[[nm]])
  }
  # Compare complete tuples directly, including explicit NA matches; no key separator collisions.
  for(i in seq_len(nrow(patterns))) {
    rows <- rep(TRUE,nrow(d)); matches <- rep(TRUE,nrow(mapping))
    for(nm in variables) {
      v <- patterns[[nm]][i]
      if(is.na(v)) {
        rows <- rows & is.na(d[[nm]])
        matches <- matches & is.na(mapping[[nm]])
      } else {
        rows <- rows & !is.na(d[[nm]]) & d[[nm]]==v
        matches <- matches & !is.na(mapping[[nm]]) & mapping[[nm]]==v
      }
    }
    j <- which(matches)
    a <- if(length(j)) mapping$allowed[[j]] else character()
    status <- if(!length(j)) "unmatched" else if(!length(a)) "unused" else
      if(length(a)==1L) "unique" else "ambiguous"
    records$mapping.row[rows] <- if(length(j)) j else NA_integer_
    records$status[rows] <- status
    records$n.allowed[rows] <- length(a)
    for(k in which(rows)) allowed[[k]] <- a
  }
  records$status[records$missing.all] <- "missing"
  records$allowed <- I(allowed)
  classifications <- c("unique","ambiguous","unmatched","unused","missing")
  audit <- data.frame(classification=classifications,records=integer(5),stringsAsFactors=FALSE)
  for(i in seq_along(classifications)) audit$records[i] <- sum(records$status==classifications[i])
  mapping.audit <- data.frame(mapping.row=seq_len(nrow(mapping)),records=integer(nrow(mapping)),
    all.unknown=map.missing,stringsAsFactors=FALSE)
  for(i in seq_len(nrow(mapping))) mapping.audit$records[i] <- sum(records$mapping.row==i,na.rm=TRUE)
  coverage <- data.frame(category=study.categories,mapped.patterns=integer(length(study.categories)),
    observed.records=integer(length(study.categories)),stringsAsFactors=FALSE)
  for(i in seq_along(study.categories)) {
    for(j in seq_len(nrow(mapping))) {
      if(!map.missing[j] && study.categories[i] %in% mapping$allowed[[j]]) {
        coverage$mapped.patterns[i] <- coverage$mapped.patterns[i]+1L
        coverage$observed.records[i] <- coverage$observed.records[i]+mapping.audit$records[j]
      }
    }
  }
  list(mapping=mapping,records=records,audit=audit,mapping.audit=mapping.audit,
    study.coverage=coverage,study.unmatched=coverage$category[coverage$mapped.patterns==0],
    observed.patterns=patterns,
    information=list(variables=variables,study.categories=study.categories,
      unknown.codes=unknown.codes,mapping.provenance=mapping.provenance,
      source.provenance=attr(d,"provenance"),restriction.audit=attr(d,"restriction.audit"),
      restriction.rules=attr(d,"restriction.rules"),
      dictionary.used=FALSE,total.records=nrow(d),
      records.with.missing=sum(records$missing.any),fully.unknown=sum(records$missing.all)))
}
