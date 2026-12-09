# Shared execution helpers: paths, dependencies and output.
# No estimator, sampler, likelihood or variance calculation is defined here.
# Verified HTTPS acquisition only; no estimator or random-number operation.
stage1_download <- function(url,file) {
  if(.Platform$OS.type=="windows" && !isNamespaceLoaded("curl") &&
     !nzchar(Sys.getenv("CURL_SSL_BACKEND")))
    Sys.setenv(CURL_SSL_BACKEND="openssl")
  if(!requireNamespace("curl",quietly=TRUE))
    stop("Install the R package 'curl' before downloading original data")
  curl::curl_download(url,file,quiet=TRUE,
    handle=curl::new_handle(ssl_verifypeer=TRUE,ssl_verifyhost=2L))
  invisible(0L)
}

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
  final <- if(reference) public_path else file.path(out,"paper2_final_results.rds")
  methods <- file.path(out,"corrected_methods")
  if(!reference) {
    driver <- file.path(root,"R","run_existing_methods.R")
    for(method in c("wmcem","wake")) stage1_call(driver,c(
      file.path(root,"simulation-LBW","methods_paper.R"),file.path(root,"microcephaly-ZIKV","zika.R"),final,methods,method))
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
  } else stage1_call(file.path(root,"R","build_tables.R"),
    c(final,checkpoint,appendix))
  if(reference) {
    # This is saved-object agreement, not a fresh inference validation.
    expected <- public$provenance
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
  }
  saveRDS(sessionInfo(),file.path(out,"sessionInfo.rds"))
  cat(if(reference) "Fast saved-result verification completed.\n" else "Full pipeline completed; see numerical reference comparison.\n")
  invisible(appendix)
}


# Align table captions and headings without changing numerical cells.
stage2_align_paper1_tables <- function(root,directory) {
  sources <- file.path(root,"reference","paper1_current_20261119","simulation","tables")
  files <- list.files(directory,"^tablePopFix.*[.]tex$",full.names=TRUE)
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
  }
  invisible(NULL)
}

# Source acquisition and supplementary-table extraction for the ZIKV application.
paper2_acquire_input <- function(root,kind=c("sinasc","annex"),file=NULL,download=TRUE) {
  kind <- match.arg(kind)
  filename <- if(kind=="sinasc") "SINASC_2016_csv.zip" else "de_araujo_2016_mmc1.pdf"
  url <- if(kind=="sinasc")
    "https://s3.sa-east-1.amazonaws.com/ckan.saude.gov.br/SINASC/csv/SINASC_2016_csv.zip" else
    "https://ars.els-cdn.com/content/image/1-s2.0-S1473309916303188-mmc1.pdf"
  env <- if(kind=="sinasc") "SINASC_2016_ZIP" else "PAPER2_ANNEX_PDF"
  expected <- if(kind=="sinasc") "3bd3a62d4e248f70ee803e08290707c3" else NULL
  target <- file.path(root,"inputs","raw",filename)
  manual <- if(kind=="sinasc") paste0(
    "Open https://dadosabertos.saude.gov.br/dataset/sistema-de-informacao-sobre-nascidos-vivos-sinasc; ",
    "select Nascidos Vivos - 2016 (8 May 2026), download the original CSV ZIP unchanged.") else paste0(
    "Open https://doi.org/10.1016/S1473-3099(16)30318-8; select Supplementary material / ",
    "Supplementary webappendix (Annex Table 1, seven-page PDF). Download through the publisher's normal access route; ",
    "do not substitute the article PDF or bypass access controls.")
  guidance <- paste0("\nOfficial download URL: ",url,"\nManual acquisition: ",manual,
    "\nExpected local filename: ",target,". Alternatively set ",env,
    " or supply ",if(kind=="sinasc") "--sinasc2016=ZIP" else "--annex=PDF",
    ". See DATA_SOURCES.md. Do not disable HTTPS verification.")
  verify <- function(path) {
    if(!is.null(expected)) {
      actual <- unname(tools::md5sum(path))
      if(is.na(actual) || actual!=expected) stop("SINASC 2016 MD5 mismatch: expected ",expected,
        "; obtained ",actual,". No reconstruction or replacement performed.",guidance)
      if(!"SINASC_2016.csv" %in% utils::unzip(path,list=TRUE)$Name)
        stop("Original ZIP member SINASC_2016.csv is missing.",guidance)
    } else {
      con <- base::file(path,"rb"); signature <- readBin(con,"raw",5L);close(con)
      if(!identical(signature,charToRaw("%PDF-"))) stop("The annex input is not a PDF.",guidance)
    }
    cat("Verified ",kind," input: ",path,"\nMD5: ",unname(tools::md5sum(path)),"\n",sep="")
    normalizePath(path,winslash="/",mustWork=TRUE)
  }
  if(is.null(file) || !nzchar(file)) file <- Sys.getenv(env,"")
  if(nzchar(file)) {
    if(!file.exists(file)) stop("Specified input does not exist: ",file,guidance)
    return(verify(file))
  }
  candidates <- c(target,file.path(root,filename))
  if(kind=="annex") candidates <- c(candidates,file.path(root,"inputs","raw","mmc1.pdf"))
  present <- candidates[file.exists(candidates)]
  if(length(present)) return(verify(present[1]))
  if(!download) stop("Required original-source input is unavailable.",guidance)
  if(!dir.exists(dirname(target))) dir.create(dirname(target),recursive=TRUE)
  partial <- paste0(target,".part")
  if(file.exists(partial)) stop("Incomplete download requires inspection: ",partial,guidance)
  old <- options(timeout=max(3600,getOption("timeout",60)));on.exit(options(old),add=TRUE)
  status <- tryCatch(stage1_download(url,partial),error=function(e) {
    if(file.exists(partial) && file.info(partial)$size==0) unlink(partial)
    stop("Original-source download failed: ",conditionMessage(e),guidance)
  })
  if(!identical(as.integer(status),0L)) stop("Download failed: ",partial,guidance)
  verify(partial)
  if(!file.rename(partial,target)) stop("Could not rename verified download: ",partial)
  normalizePath(target,winslash="/",mustWork=TRUE)
}

# Deterministic import of the original Annex Table 1, not an estimator.
# Word coordinates refer to this seven-page webappendix; other layouts stop.
paper2_read_annex <- function(file) {
  if(!requireNamespace("pdftools",quietly=TRUE)) stop("Install pdftools before reading the original supplementary PDF.")
  text <- pdftools::pdf_text(file)
  if(length(text)!=7L || !grepl("30318-8",text[1],fixed=TRUE) ||
     !grepl("Annex Table 1",text[3],fixed=TRUE)) stop("Unexpected supplementary PDF or table layout; no transcription substituted.")
  footnote <- paste(text,collapse=" ")
  if(!grepl("Case 9 was stillbirth",footnote,fixed=TRUE) ||
     !grepl("case 10 was neonatal death",footnote,fixed=TRUE) ||
     !grepl("macerated tissues",footnote,fixed=TRUE)) stop("Required case-status/tissue footnote is missing.")
  words <- pdftools::pdf_data(file)
  rows <- list()
  for(page in 3:6) {
    z <- words[[page]];z$cx <- z$x+z$width/2;z$cy <- z$y+z$height/2
    ids <- z[z$x>=30 & z$x<=45 & grepl("^[0-9]{1,2}$",z$text),]
    ids <- ids[order(ids$y),]
    if(!nrow(ids)) stop("No table row identifiers on annex page ",page)
    labels <- z[z$x>=50 & z$x<=85 & z$text %in% c("Case","Control"),]
    anchor <- vapply(ids$cy,function(y) {
      j <- which.min(abs(labels$cy-y))
      if(length(j)!=1L || abs(labels$cy[j]-y)>10) stop("Ambiguous case/control row on annex page ",page)
      labels$cy[j]
    },numeric(1))
    if(anyDuplicated(anchor) || is.unsorted(anchor,strictly=TRUE)) stop("Ambiguous annex row boundaries")
    edges <- c(anchor[1]-12,(head(anchor,-1)+tail(anchor,-1))/2,tail(anchor,1)+12)
    for(i in seq_len(nrow(ids))) {
      row <- z[z$cy>=edges[i] & z$cy<edges[i+1],]
      cell <- function(lo,hi) {
        a <- row[row$cx>=lo & row$cx<hi,];a <- a[order(a$y,a$x),]
        trimws(paste(a$text,collapse=" "))
      }
      integer_cell <- function(lo,hi) {
        s <- cell(lo,hi)
        if(!grepl("^[0-9]+$",s)) stop("Unexpected numeric cell in annex row ",ids$text[i],": ",s)
        as.integer(s)
      }
      lab_cell <- function(lo,hi) {
        s <- cell(lo,hi)
        a <- c(Pos="positive",Neg="negative",`Not collected`="not_collected",`-`="not_sampled")
        if(!s %in% names(a)) stop("Unknown laboratory result in annex row ",ids$text[i],": ",s)
        unname(a[s])
      }
      label <- cell(50,90)
      if(!label %in% c("Case","Control")) stop("Unknown case/control label")
      id <- as.integer(ids$text[i])
      r <- data.frame(id=id,case=as.integer(label=="Case"),maternal_age=integer_cell(425,447),
        maternal_schooling=integer_cell(458,486),igm_serum=lab_cell(535,568),
        rt_pcr_serum=lab_cell(575,616),igm_csf=lab_cell(648,693),
        rt_pcr_csf=lab_cell(695,737),rt_pcr_tissue="not_sampled",stringsAsFactors=FALSE)
      # The starred final results for Cases 9/10 refer to tissue PCR, per footnote.
      composite <- gsub("*","",cell(785,817),fixed=TRUE);composite <- trimws(composite)
      if(!composite %in% c("Neg","Pos")) stop("Unknown composite result in annex row ",id)
      if(id %in% c(9L,10L)) r$rt_pcr_tissue <- if(composite=="Pos") "positive" else "negative"
      r$zika_positive <- as.integer(any(r[c("igm_serum","rt_pcr_serum","igm_csf","rt_pcr_csf","rt_pcr_tissue")]=="positive"))
      if(r$zika_positive!=as.integer(composite=="Pos")) stop("Laboratory/composite disagreement in annex row ",id)
      rows[[length(rows)+1L]] <- r
    }
  }
  d <- do.call(rbind,rows);rownames(d) <- NULL
  if(!identical(d$id,1:94) || sum(d$case)!=32L || sum(d$case==0L)!=62L || anyNA(d))
    stop("Annex row identities/counts failed; no transcription substituted.")
  if(sum(d$zika_positive[d$case==1L])!=13L || any(d$zika_positive[d$case==0L]!=0L)) stop("Unexpected published exposure counts")
  d
}

# Conventional case-control regression and its existing separation diagnostics.
paper2_case_control_glm <- function(data) {
  stopifnot(nrow(data)==93L,sum(data$case==1L)==31L,sum(data$case==0L)==62L)
  age <- as.integer(cut(data$maternal_age,c(-Inf,24,34,Inf)))
  if("age_score" %in% names(data)) stopifnot(identical(as.integer(data$age_score),age))
  data$age_score <- age
  stopifnot(!anyNA(data[,c("case","zika_positive","age_score")]),all(data$zika_positive %in% 0:1))
  cells <- with(data,table(age_score,zika_positive,case))
  # Direction (0,1,0) weakly separates; shared negative profiles rule out
  # strict complete separation. A finite joint ordinary MLE does not exist.
  quasi <- all(data$case[data$zika_positive==1L]==1L) && any(data$zika_positive==1L) &&
    any(cells[,"0","0"]>0 & cells[,"0","1"]>0)
  fit_one <- function(maxit,epsilon) {
    messages <- character()
    fit <- withCallingHandlers(glm(case~zika_positive+age_score,data=data,
      family=binomial(),control=glm.control(maxit=maxit,epsilon=epsilon)),
      warning=function(w) {messages <<- c(messages,conditionMessage(w))})
    b <- coef(fit);se <- sqrt(diag(vcov(fit)))
    list(fit=fit,warnings=unique(messages),
      estimates=data.frame(term=names(b),coefficient=unname(b),SE=unname(se),
        OR=exp(unname(b)),Wald_lower=unname(b-1.96*se),Wald_upper=unname(b+1.96*se),
        OR_lower=exp(unname(b-1.96*se)),OR_upper=exp(unname(b+1.96*se)),
        interpretation=if(quasi) "Solver output: no finite joint MLE under quasi-complete separation" else "Ordinary logistic regression"),
      diagnostics=data.frame(maxit=maxit,epsilon=epsilon,converged=fit$converged,
        iterations=fit$iter,beta_Z=unname(b["zika_positive"]),SE_beta_Z=unname(se["zika_positive"]),
        logLik=as.numeric(logLik(fit)),deviance=deviance(fit),warnings=paste(unique(messages),collapse="; ")))
  }
  baseline <- fit_one(25L,1e-8)
  settings <- expand.grid(maxit=c(10L,25L,100L),epsilon=c(1e-6,1e-8,1e-12))
  runs <- lapply(seq_len(nrow(settings)),function(i) {
    if(settings$maxit[i]==25L && settings$epsilon[i]==1e-8) baseline else
      fit_one(settings$maxit[i],settings$epsilon[i])
  })
  sensitivity <- do.call(rbind,lapply(runs,`[[`,"diagnostics"))
  cat("\nConventional case-control glm: 31 cases, 62 controls; no weights.\n",
      "Model: case ~ zika_positive + age_score; age_score=1,2,3.\n")
  print(cells)
  print(baseline$estimates,digits=10,row.names=FALSE)
  cat("Default glm diagnostics (maxit=25, epsilon=1e-8):\n")
  print(baseline$diagnostics,digits=12,row.names=FALSE)
  cat("Iteration-limit and tolerance sensitivity (same data/model):\n")
  print(sensitivity,digits=12,row.names=FALSE)
  if(quasi) cat("QUASI-COMPLETE SEPARATION: ZIKV-positive controls=0, ZIKV-positive cases=13.\n",
    "The likelihood increases towards a finite supremum as beta_Z tends to +Inf.\n",
    "Solver convergence does not establish a finite MLE; finite coefficients, SEs and Wald intervals are stopping values.\n")
  invisible(list(baseline=baseline,sensitivity=sensitivity,runs=runs,
    sample_cells=cells,quasi_complete_separation=quasi,
    finite_joint_MLE=!quasi,formula="case ~ zika_positive + age_score"))
}
