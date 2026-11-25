# Stage 1 administrative helpers only: paths, checks and subprocess orchestration.
# No estimator, sampler, likelihood or variance calculation is defined here.
stage1_options <- function(args) {
  answer <- list()
  for(a in args) {
    if(grepl("^--[^=]+=",a)) {
      key <- sub("^--([^=]+)=.*$","\\1",a)
      if(!is.null(answer[[key]])) stop("Duplicate option: ",key)
      answer[[key]] <- sub("^--[^=]+=","",a)
    } else if(a %in% c("--resume","--help")) answer[[substring(a,3)]] <- TRUE
    else if(a %in% c("--true-extension","--true-extension-resume") ||
            startsWith(a,"--resume-dir=")) next
    else stop("Unrecognised option: ",a)
  }
  answer
}
stage1_files <- function(paths) {
  absent <- paths[!file.exists(paths)]
  if(length(absent)) stop("Missing dependency:\n",paste(absent,collapse="\n"))
  invisible(paths)
}
stage1_packages <- function(names) {
  absent <- names[!vapply(names,requireNamespace,logical(1),quietly=TRUE)]
  if(length(absent)) stop("Install required packages before execution: ",paste(absent,collapse=", "))
}
stage1_output <- function(root,opts,paper) {
  p <- opts$output
  if(is.null(p)) p <- file.path(root,"generated",
    paste0(paper,"_",opts$mode,"_",format(Sys.time(),"%Y%m%d_%H%M%S")))
  p <- normalizePath(p,winslash="/",mustWork=FALSE)
  if(dir.exists(p) && !isTRUE(opts$resume)) stop("Output exists. Choose a new directory or --resume for a full run: ",p)
  if(isTRUE(opts$resume) && !identical(opts$mode,"full")) stop("--resume is for full mode only")
  p
}
stage1_call <- function(script,args) {
  stage1_files(script)
  rscript <- file.path(R.home("bin"),if(.Platform$OS.type=="windows") "Rscript.exe" else "Rscript")
  code <- system2(rscript,c("--vanilla",shQuote(script),vapply(args,shQuote,character(1))))
  if(!identical(as.integer(code),0L)) stop("Existing workflow failed (exit ",code,"): ",basename(script))
  invisible(code)
}
stage1_copy_assets <- function(source,target) {
  if(!dir.exists(source)) stop("Missing reference assets: ",source)
  if(dir.exists(target)) stop("Refusing to overwrite assets: ",target)
  dir.create(target,recursive=TRUE)
  items <- list.files(source,full.names=TRUE,all.files=TRUE,no..=TRUE)
  if(length(items) && !all(file.copy(items,target,recursive=TRUE))) stop("Asset copy failed")
  invisible(target)
}
stage1_paper2_finalize <- function(root,out,reference=FALSE) {
  public_path <- file.path(root,"reference","paper2_appendix_20261120","tables","paper2_public_summary.rds")
  public <- if(reference) {stage1_files(public_path);readRDS(public_path)} else NULL
  final <- if(reference) file.path(root,"reference","paper2_complete_20261104_154042","paper2_final_results.rds") else file.path(out,"paper2_final_results.rds")
  methods <- if(reference) file.path(root,"reference","paper2_methods_20261120","results") else file.path(out,"corrected_methods")
  if(!reference) {
    driver <- file.path(root,"R_codex","paper2_methods","run_existing_methods.R")
    for(method in c("wmcem","wake")) stage1_call(driver,c(
      file.path(root,"paper1.R"),file.path(root,"paper2.R"),final,methods,method))
  }
  checkpoint <- file.path(methods,"completed_methods.rds")
  if(!is.null(public)) {final <- public_path;checkpoint <- public_path}
  stage1_files(c(final,checkpoint))
  appendix <- file.path(out,"appendix_tables")
  if(dir.exists(appendix)) {
    if(!reference && file.exists(file.path(appendix,"table_checks.csv"))) {
      check <- read.csv(file.path(appendix,"table_checks.csv"))
      if(nrow(check)!=4L || !all(check$rows==check$expected_rows)) stop("Existing table checks are incomplete")
      cat("Completed appendix retained; no overwrite.\n")
    } else stop("Appendix directory already exists")
  } else stage1_call(file.path(root,"R_codex","paper2_tables","build_tables.R"),
    c(final,checkpoint,appendix))
  # Historical comparisons are optional for a fresh full run, mandatory in fast mode.
  mapping <- file.path(root,"reference","paper2_appendix_20261120","tables","table_data_and_provenance.csv")
  if(reference || file.exists(mapping)) {
    # This is saved-object agreement, not a fresh inference validation.
    expected <- if(!is.null(public)) public$provenance else read.csv(mapping,stringsAsFactors=FALSE)
    actual <- read.csv(file.path(appendix,"table_data_and_provenance.csv"),stringsAsFactors=FALSE)
    key <- function(z) paste(z$setting,z$N1,z$N_Z1,z$method)
    index <- match(key(expected),key(actual))
    if(anyNA(index)) stop("Expected comparison rows missing")
    actual <- actual[index,]
    fields <- c("OR","CI_low","CI_high")
    checks <- do.call(rbind,lapply(fields,function(field) {
      difference <- max(abs(actual[[field]]-expected[[field]]))
      data.frame(field=field,max_absolute_difference=difference,
        passed=all(abs(actual[[field]]-expected[[field]])<=1e-7+1e-6*abs(expected[[field]])))
    }))
    write.csv(checks,file.path(out,"comparison_with_nov20_reference.csv"),row.names=FALSE)
    if(reference && !all(checks$passed)) stop("Fast verification differs from November 20")
    if(!reference && !all(checks$passed)) warning("Fresh run differs from November 20; preserve outputs and inspect comparison CSV.")
  } else {
    cat("November 20 mapping absent; fresh outputs retained without historical comparison.\n")
  }
  saveRDS(sessionInfo(),file.path(out,"sessionInfo.rds"))
  cat(if(reference) "Fast saved-result verification completed.\n" else "Full pipeline completed; see numerical reference comparison.\n")
  invisible(appendix)
}


# Stage 2 presentation-only alignment. No numerical table cell is changed.
stage2_align_paper1_tables <- function(root,directory) {
  sources <- file.path(root,"reference","paper1_current_20261119","simulation","tables")
  files <- list.files(directory,"^tablePopFix.*[.]tex$",full.names=TRUE)
  checks <- list()
  for(file in files) {
    reference <- file.path(sources,basename(file))
    # Split tables have no reference template; preserve their generated formatting.
    if(!file.exists(reference)) next
    before <- readLines(file,warn=FALSE)
    target <- readLines(reference,warn=FALSE)
    after <- before
    caption <- grep("^\\\\caption\\{",before)
    target_caption <- grep("^\\\\caption\\{",target)
    header <- grep(" & ",before)[1L]
    target_header <- grep(" & ",target)[1L]
    bias <- grep("^\\\\multicolumn.*Signed bias",before)
    target_bias <- grep("^\\\\multicolumn.*Signed bias",target)
    stopifnot(length(caption)==1L,length(target_caption)==1L,
      length(bias)==1L,length(target_bias)==1L,
      lengths(strsplit(before[header],"&",fixed=TRUE))==
        lengths(strsplit(target[target_header],"&",fixed=TRUE)))
    after[caption] <- target[target_caption]
    after[header] <- target[target_header]
    after[bias] <- target[target_bias]
    numeric_rows <- function(x) x[grepl("^(b[12] &|[0-9]+ &)",x)]
    stopifnot(identical(numeric_rows(before),numeric_rows(after)))
    writeLines(after,file)
    checks[[basename(file)]] <- data.frame(file=basename(file),
      caption_matches_reference=identical(after[caption],target[target_caption]),
      header_matches_reference=identical(after[header],target[target_header]),
      numerical_rows_unchanged=TRUE)
  }
  record <- do.call(rbind,checks)
  write.csv(record,file.path(directory,"presentation_alignment_checks.csv"),row.names=FALSE)
  invisible(record)
}
