# Sequential row restrictions, following the subset/count pattern in Paper 2.
# The researcher specifies the rule and treatment of missing information.

restrict.population <- function(d,label,variables,values=NULL,condition=NULL,
                                missing="error") {
  if(!is.data.frame(d)) stop("d must be a data frame.")
  if(length(label)!=1L || !is.character(label) || is.na(label) || !nzchar(label))
    stop("Supply one nonempty restriction label.")
  if(!is.character(variables) || !length(variables) || anyNA(variables) ||
     any(!nzchar(variables)) || anyDuplicated(variables))
    stop("Declare the distinct variables used by the restriction.")
  for(nm in variables) {
    if(sum(names(d)==nm)!=1L) stop("Each restriction variable must occur exactly once in d: ",nm)
  }
  if(is.null(values)==is.null(condition))
    stop("Supply values or condition, but not both.")
  missing <- match.arg(missing,c("error","keep","drop"))
  if(!is.null(values)) {
    if(length(variables)!=1L || !is.atomic(values) || !is.null(dim(values)) || anyNA(values))
      stop("values requires one variable and an atomic vector without missing values.")
    keep <- d[[variables]] %in% values
    rule <- list(label=label,variables=variables,values=values,condition=NULL,
                 missing=missing)
  } else {
    if(is.function(condition)) {
      keep <- condition(d)
      condition.text <- paste(deparse(condition),collapse="\n")
    } else {
      keep <- condition
      condition.text <- condition
    }
    rule <- list(label=label,variables=variables,values=NULL,condition=condition.text,
                 missing=missing)
  }
  if(!is.logical(keep) || !is.null(dim(keep)) || length(keep)!=nrow(d))
    stop("condition must give one logical value per current record; recycling is not allowed.")
  unknown <- !stats::complete.cases(d[,variables,drop=FALSE]) | is.na(keep)
  n.missing <- sum(unknown)
  if(n.missing>0L && missing=="error")
    stop(n.missing," records have missing restriction information; explicitly choose missing='keep' or missing='drop'.")
  keep[unknown] <- missing=="keep"

  audit <- attr(d,"restriction.audit")
  rules <- attr(d,"restriction.rules")
  if(is.null(audit)!=is.null(rules)) stop("Restriction audit and rules must be retained together.")
  if(!is.null(audit)) {
    if(!is.data.frame(audit) || !nrow(audit) || !is.list(rules) ||
       length(rules)!=nrow(audit) || audit$after[nrow(audit)]!=nrow(d))
      stop("Existing restriction history does not agree with the current data.")
  }
  provenance <- attr(d,"provenance")
  before <- nrow(d)
  d <- d[keep,,drop=FALSE]
  step <- if(is.null(audit)) 1L else nrow(audit)+1L
  counts <- data.frame(step=step,label=label,variables=paste(variables,collapse=", "),
    before=before,after=nrow(d),excluded=before-nrow(d),
    missing=n.missing,missing.action=missing,stringsAsFactors=FALSE)
  attr(d,"provenance") <- provenance
  attr(d,"restriction.audit") <- if(is.null(audit)) counts else rbind(audit,counts)
  attr(d,"restriction.rules") <- c(rules,list(rule))
  d
}
