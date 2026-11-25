# Stage 1 versioned entry point: administrative configuration only.
# Original statistical definitions below are preserved; only source/input paths change.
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
  status <- tryCatch(utils::download.file(url,partial,mode="wb",method="libcurl"),error=function(e) {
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

.stage1_file <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
.stage1_root <- dirname(normalizePath(.stage1_file,winslash="/",mustWork=TRUE))
source(file.path(.stage1_root,"R_codex","reproducibility_io.R"),local=.GlobalEnv)
.stage1_opts <- stage1_options(commandArgs(TRUE))
if(isTRUE(.stage1_opts$help)) {
  cat("Paper 2: Rscript --vanilla paper2.R [--mode=full|fast|check] [--output=NEW_DIR] [--sinasc2016=ZIP] [--annex=PDF] [--resume]\n",
      "Default full: acquire original data, execute existing analyses/corrected methods and build appendix tables. Computationally expensive.\n",
      "fast: November 20 saved-result verification; check: software/source dependencies only.\n")
  quit(save="no",status=0L)
}
if(is.null(.stage1_opts$mode)) .stage1_opts$mode <- "full"
if(!.stage1_opts$mode %in% c("fast","full","check")) stop("Unknown mode")
stage1_packages(c("MASS","matrixStats","survey","pkgload"))
if(.stage1_opts$mode!="fast") stage1_packages("pdftools")
stage1_files(c(file.path(.stage1_root,"popind","DESCRIPTION"),
  file.path(.stage1_root,"paper1.R"),
  file.path(.stage1_root,"R","functions_01.R"),
  file.path(.stage1_root,"R_codex","paper2_support",
    c("paper1_legacy.R","table_loglik.R","validate_paper1_2x4_scenario1.R")),
  file.path(.stage1_root,"R_codex","paper2_methods","run_existing_methods.R"),
  file.path(.stage1_root,"R_codex","paper2_tables","build_tables.R")))
if(.stage1_opts$mode=="check") {
  cat("Paper 2 dependency/path preflight passed. No analysis executed.\n")
  quit(save="no",status=0L)
}
.stage1_child_resume <- "--true-extension-resume" %in% commandArgs(TRUE)
if(.stage1_child_resume) {
  .stage1_out <- normalizePath(.stage1_opts[["resume-dir"]],winslash="/",mustWork=TRUE)
} else .stage1_out <- stage1_output(.stage1_root,.stage1_opts,"paper2")
if(.stage1_opts$mode=="fast") {
  dir.create(.stage1_out,recursive=TRUE)
  stage1_paper2_finalize(.stage1_root,.stage1_out,reference=TRUE)
  quit(save="no",status=0L)
}
.stage1_raw <- paper2_acquire_input(.stage1_root,"sinasc",.stage1_opts$sinasc2016)
if(isTRUE(.stage1_opts$resume) && !.stage1_child_resume) {
  if(!file.exists(file.path(.stage1_out,"paper2_final_results.rds"))) {
    stage1_files(file.path(.stage1_out,c("extension_results.rds","paper2_results.rds")))
    stage1_call(.stage1_file,c("--mode=full",paste0("--output=",.stage1_out),
      paste0("--sinasc2016=",.stage1_raw),"--true-extension-resume",
      paste0("--resume-dir=",.stage1_out)))
  }
  stage1_paper2_finalize(.stage1_root,.stage1_out)
  quit(save="no",status=0L)
}
paper2_annex_pdf <- if(!.stage1_child_resume)
  paper2_acquire_input(.stage1_root,"annex",.stage1_opts$annex) else NULL
# The unchanged full analysis follows. No full work occurs in fast/check modes.

# Conventional unweighted case-control analysis; no population information.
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

# Sample-only execution avoids all population imports and combined-data fits:
# Rscript --vanilla paper2.R --case-control-only
if("--case-control-only" %in% commandArgs(trailingOnly=TRUE)) {
  script <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
  sample_definition <- Filter(function(e) is.call(e) &&
    identical(e[[1]],as.name("<-")) && identical(e[[2]],as.name("d")),as.list(parse(script)))
  if(length(sample_definition)!=1L) stop("Cannot locate the unique existing sample transcription d")
  sample_env <- new.env(parent=.GlobalEnv)
  eval(sample_definition[[1]],envir=sample_env)
  stopifnot(identical(sample_env$d$id,1:94),sample_env$d$case[sample_env$d$id==9L]==1L)
  case_control_glm_results <- paper2_case_control_glm(sample_env$d[sample_env$d$id!=9L,])
  quit(save="no",status=0L)
}

if("--age-is-diagnostics" %in% commandArgs(trailingOnly=TRUE)) {
  f<-sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
  for(e in parse(file=f))if(is.call(e)&&identical(e[[1]],as.name("<-"))&&
    identical(e[[2]],as.name("paper2_age_is_diagnostics")))eval(e,envir=.GlobalEnv)
  paper2_age_is_diagnostics(f)
  quit(save="no",status=0L)
}
# FINAL PAPER 2 ANALYSIS
# Versioned repository root is inferred from this entry-point file.
# Run from a fresh session (any working directory): Rscript --vanilla paper2.R
# Expected runtime on the configured R 4.3.1 environment: about 70-90 minutes.
# Original inputs are acquired/reused; no package installation is performed.
# Inputs: original SINASC_2016_csv.zip and supplementary PDF, local popind source, and the unchanged
# Paper 1 function definitions identified by the preflight checks below.
# Fixed RNG: master_seed=20261026, 5000 accepted IS tables requested;
# incomplete-margin seeds=692394915 (separate), 1318108699 (age only).
# Existing paired binomial sampler: batch_size=20000, max_attempts=5000000.
# Per-scenario joint-method seeds are generated by the preserved master stream
# and saved with results. Reserved RNG draws must not be removed.
# Empty profiles: 0*log(0)=0; an empty profile contributes one to the product.
# Output: one new results/paper2_complete_<timestamp>/ directory per full run.
# Historical outputs and the pre-cleanup backup are never overwritten.
# Optional --age-is-diagnostics repeats the bounded, separately saved age-only checks.
# It changes neither primary estimates nor production sampling settings.
# Optional checkpoint commands --true-extension / --true-extension-resume remain
# available for reproducing/resuming the already completed scenario block.
# Resume a particular saved run without importing SINASC or repeating saved fits:
# Rscript --vanilla paper2.R --true-extension-resume --resume-dir="path/to/existing/run"
# Resume verifies the checkpoint's reference bundle, data, profile order and settings.
# Isolated computational extension: do not rerun the completed comparison.
if(any(c("--true-extension","--true-extension-resume") %in% commandArgs(trailingOnly=TRUE))) {
  f <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
  for(e in parse(file=f)) if(is.call(e) && identical(e[[1]],as.name("<-")) &&
    identical(e[[2]],as.name("paper2_true_extension"))) eval(e,envir=.GlobalEnv)
  paper2_true_extension(f)
  quit(save="no",status=0L)
}
# Paper 2: reproducible Pernambuco ZIKV analysis.
# Run this file with Rscript from any working directory; paths resolve from this file.
# Statistical procedures and shared popind functions are preserved.
# Fixed settings for the reported analysis.
paper2_execution_started <- proc.time()["elapsed"]
paper2_timing_rows <- list()
paper2_record_time <- function(method,N1,N_Z1,started,setting="joint",seed=NA_integer_) {
  paper2_timing_rows[[length(paper2_timing_rows)+1L]] <<- data.frame(
    setting=setting,method=method,N1=N1,N_Z1=N_Z1,seed=seed,
    elapsed_seconds=unname(proc.time()["elapsed"]-started))
}
master_seed <- 20261026L
mc_tables <- 5000L                 # Requested accepted allocations per IS scenario.
stopifnot(length(master_seed)==1L, master_seed>=0L,
          length(mc_tables)==1L, mc_tables>=2L)
set.seed(master_seed)
cat("Paper 2: master seed =", master_seed,
    "; accepted Monte Carlo tables =", mc_tables, "\n")
# Some popind routines require a seed argument and reset RNG internally.
# Supply those arguments from the single master-seeded RNG stream.
next_method_seed <- function() sample.int(.Machine$integer.max,1L)

# Resolve the script path for both Rscript and source() execution.
paper2_file_arg <- grep("^--file=",commandArgs(trailingOnly=FALSE),value=TRUE)
if(length(paper2_file_arg)) {
  paper2_script_path <- sub("^--file=","",paper2_file_arg[1])
} else {
  paper2_source_files <- vapply(sys.frames(),function(frame)
    if(is.null(frame$ofile)) "" else frame$ofile,character(1))
  paper2_source_files <- paper2_source_files[nzchar(paper2_source_files)]
  if(!length(paper2_source_files))
    stop("Run with Rscript or source paper2.R by an explicit path.")
  paper2_script_path <- tail(paper2_source_files,1L)
}
paper2_script_path <- normalizePath(paper2_script_path,winslash="/",mustWork=TRUE)
paper2_dir <- dirname(paper2_script_path)
paper2_project_root <- normalizePath(paper2_dir,winslash="/",mustWork=TRUE)
paper2_joint89_only <- "--joint-N1-89-only" %in% commandArgs(trailingOnly=TRUE)
paper2_joint31_only <- "--joint-N1-31-only" %in% commandArgs(trailingOnly=TRUE)
paper2_complete <- !paper2_joint89_only && !paper2_joint31_only
if(paper2_complete) {
  paper2_output_dir <- .stage1_out
  if(dir.exists(paper2_output_dir)) stop("Output directory already exists: ",paper2_output_dir)
  dir.create(paper2_output_dir,recursive=TRUE)
  sink(file.path(paper2_output_dir,"console_output.txt"),split=TRUE)
  paper2_previous_error_option <- getOption("error")
  options(error=function() {
    candidates <- ls(envir=.GlobalEnv)
    candidates <- candidates[grepl("results$|summary$|runs$|^paper2_timing_rows$",candidates)]
    saveRDS(list(error=geterrmessage(),objects=mget(candidates,envir=.GlobalEnv),
      elapsed_seconds=unname(proc.time()["elapsed"]-paper2_execution_started)),
      file.path(paper2_output_dir,"incomplete_execution.rds"))
    writeLines(geterrmessage(),file.path(paper2_output_dir,"execution_error.txt"))
    if(sink.number()>0L) sink()
    if(!interactive()) quit(save="no",status=1L)
  })
  cat("Output directory: ",paper2_output_dir,"\n",sep="")
}
if(paper2_joint89_only && paper2_joint31_only)
  stop("Choose one scoped joint-margin run mode.",call.=FALSE)
if(paper2_joint89_only)
  cat("Scoped run: fixed joint N_ZA margins, N1=89 only; other Paper 2 analyses are skipped.\n")
if(paper2_joint31_only)
  cat("Scoped run: fixed joint N_ZA margins, N1=n1=31 only; other Paper 2 analyses are skipped.\n")
paper2_package_dir_candidate <- file.path(paper2_dir,"popind")
if(!file.exists(file.path(paper2_package_dir_candidate,"DESCRIPTION")))
  stop("The local popind package source was not found beside paper2.R: ",
       paper2_package_dir_candidate,call.=FALSE)
paper2_package_dir <- normalizePath(paper2_package_dir_candidate,
                                    winslash="/",mustWork=TRUE)
paper2_raw_cache_dir <- file.path(paper2_dir,"raw_cache")
paper2_legacy_sinasc_cache <- file.path(paper2_dir,"inputs","raw","SINASC_2016_csv.zip")

# Reuse the checksum-verified original-source archive resolved at entry.
# Raw inputs remain local; numerical results are written to the selected output directory.
sinasc_cache_candidates <- c(.stage1_raw,file.path(paper2_raw_cache_dir,"SINASC_2016_csv.zip"),
                              paper2_legacy_sinasc_cache)
sinasc_existing <- sinasc_cache_candidates[file.exists(sinasc_cache_candidates)]
if(!length(sinasc_existing))
  stop("The existing SINASC cache was not found. Place the existing ",
       "SINASC_2016_csv.zip at one of these paths (no download is attempted): ",
       paste(normalizePath(sinasc_cache_candidates,winslash="/",mustWork=FALSE),
             collapse="; "),call.=FALSE)
sinasc_file <- normalizePath(sinasc_existing[1],winslash="/",mustWork=TRUE)
sinasc_zip_members <- utils::unzip(sinasc_file,list=TRUE)$Name
if(!"SINASC_2016.csv" %in% sinasc_zip_members)
  stop("The SINASC ZIP does not contain SINASC_2016.csv: ",
       sinasc_file,call.=FALSE)

if(!requireNamespace("pkgload",quietly=TRUE))
  stop("Package 'pkgload' is required. Install it in your local R environment before running.",
       call.=FALSE)
paper2_required_packages <- c("MASS","matrixStats","survey")
paper2_missing_packages <- paper2_required_packages[!vapply(paper2_required_packages,
  requireNamespace,logical(1),quietly=TRUE)]
if(length(paper2_missing_packages))
  stop("Required R package(s) are missing: ",
       paste(paper2_missing_packages,collapse=", "),
       ". Install them in the local R environment before running.",call.=FALSE)
pkgload::load_all(paper2_package_dir,quiet=TRUE)
paper2_required_popind <- c("lt","fit.eMLE","fit.eMLE.IS","p1gx.logis")
paper2_missing_popind <- paper2_required_popind[!vapply(paper2_required_popind,
  function(nm) exists(nm,envir=asNamespace("popind"),inherits=FALSE),logical(1))]
if(length(paper2_missing_popind))
  stop("The local popind source is missing required functions: ",
       paste(paper2_missing_popind,collapse=", "),call.=FALSE)
paper2_function_inputs <- c(file.path(paper2_dir,"R_codex","paper2_support","paper1_legacy.R"),
  file.path(paper2_dir,"R_codex","paper2_support","table_loglik.R"),
  file.path(paper2_dir,"R_codex","paper2_support","validate_paper1_2x4_scenario1.R"),
  file.path(paper2_project_root,"R","functions_01.R"))
paper2_missing_inputs <- paper2_function_inputs[!file.exists(paper2_function_inputs)]
if(length(paper2_missing_inputs)) stop("Required existing function source(s) missing: ",
  paste(paper2_missing_inputs,collapse="; "),call.=FALSE)
cat("Project root: ",paper2_project_root,"\nInput cache: ",sinasc_file,"\n",sep="")

# 1. Data preparation: original individual-level study data.
# de Araujo et al. (2016), DOI 10.1016/S1473-3099(16)30318-8.
# Annex Table 1, printed pp.1-4 (PDF pp.3-6), reviewed page by page.
# Article: https://pmc.ncbi.nlm.nih.gov/articles/PMC7617035/
# Published Annex: https://ars.els-cdn.com/content/image/1-s2.0-S1473309916303188-mmc1.pdf
# Read the original supplementary PDF. No embedded/private transcription fallback.
d <- paper2_read_annex(paper2_annex_pdf)
stopifnot(identical(d$id,1:94),all(d$case==as.integer(d$id<=32)),!anyNA(d))
# Reported qualitative IgM results are used, not OD threshold recoding.
# Control IDs 75 and 88 have OD 2.1 (equivocal range) but reported IgM result Neg.
# Not collected and not sampled remain explicit; neither is recoded as a negative test.
lab <- c("igm_serum","rt_pcr_serum","igm_csf","rt_pcr_csf","rt_pcr_tissue")
stopifnot(all(as.matrix(d[lab]) %in% c("positive","negative","not_collected","not_sampled")))
positive <- rowSums(d[lab]=="positive")>0
negative_test <- rowSums(d[lab]=="negative")>0
stopifnot(all(positive | negative_test),all(d$zika_positive==as.integer(positive)))
# Annex footnote: ID 9 stillbirth, ID 10 neonatal death, PCR on macerated tissue.
stopifnot(all(d$rt_pcr_tissue[d$id %in% c(9,10)]=="negative"),
 all(d$rt_pcr_tissue[!d$id %in% c(9,10)]=="not_sampled"))
# Per-record agreement with the private validated transcription was checked
# during implementation; public execution reconstructs all fields from the PDF.

# Positive if any reported IgM or PCR result is positive.
# Not collected and not sampled remain explicit in the lab columns.
lab <- c("igm_serum","rt_pcr_serum","igm_csf","rt_pcr_csf","rt_pcr_tissue")
positive <- rowSums(d[lab]=="positive")>0
d$zika_positive <- as.integer(positive)

A <- as.integer(cut(d$maternal_age,c(-Inf,24,34,Inf)))

checks <- c(n=nrow(d),cases=sum(d$case==1),controls=sum(d$case==0),
  "ZIKV+ cases"=sum(d$case==1 & d$zika_positive==1),
  "ZIKV+ controls"=sum(d$case==0 & d$zika_positive==1))
stopifnot(all(checks==c(94,32,62,13,0)))
print(checks)

# 1.1 SINASC acquisition and population restrictions.
population_restrictions <- data.frame(source=character(),restriction=character(),
  before=integer(),after=integer(),stringsAsFactors=FALSE)

# SINASC --------------------------------------------------------------
# Source: https://s3.sa-east-1.amazonaws.com/ckan.saude.gov.br/SINASC/csv/SINASC_2016_csv.zip
# Catalogue: https://dadosabertos.saude.gov.br/dataset/sistema-de-informacao-sobre-nascidos-vivos-sinasc
cat("Using the existing SINASC source file.\n")

## Read the required population and selection fields from the existing ZIP member.
hospitals <- c("0000434","2711613","0020516","0000701",
  "3136795","2427427","0000418","0000396")

# Read the fields needed for population selection and age as character.
header <- names(read.csv(unz(sinasc_file,"SINASC_2016.csv"),sep=";",nrows=0,
  colClasses="character",check.names=FALSE))
keep <- toupper(header) %in% c("CODESTAB","CODMUNRES","DTNASC","IDADEMAE","IDANOMAL","CODANOMAL")
live <- read.csv(unz(sinasc_file,"SINASC_2016.csv"),sep=";",quote="\"",comment.char="",
  colClasses=ifelse(keep,"character","NULL"),
  na.strings="",stringsAsFactors=FALSE,check.names=FALSE)
names(live) <- toupper(names(live))
required_sinasc_fields <- c("CODESTAB","CODMUNRES","DTNASC","IDADEMAE",
  "IDANOMAL","CODANOMAL")
missing_sinasc_fields <- setdiff(required_sinasc_fields,names(live))
if(length(missing_sinasc_fields))
  stop("The SINASC file is missing required variables: ",
       paste(missing_sinasc_fields,collapse=", "),call.=FALSE)
if(!nrow(live)) stop("The SINASC file contains no records.",call.=FALSE)
for(nm in names(live)) {
  live[[nm]] <- trimws(live[[nm]])
  live[[nm]][live[[nm]]=="" & !is.na(live[[nm]])] <- NA_character_
}


cat("SINASC raw records =",nrow(live),"\n")

# Delivery in the eight study maternity units.
n_before <- nrow(live)
live <- live[live$CODESTAB %in% hospitals,]
population_restrictions <- rbind(population_restrictions,
  data.frame(source="SINASC",restriction="Eight maternity units",
    before=n_before,after=nrow(live)))
cat("SINASC study maternity units =",nrow(live),"\n")

# Mother resident in Pernambuco (valid six-digit municipality, UF 26).
pe <- grepl("^[0-9]{6}$",live$CODMUNRES) & substr(live$CODMUNRES,1,2) %in% "26"
n_before <- nrow(live)
live <- live[pe,]
population_restrictions <- rbind(population_restrictions,
  data.frame(source="SINASC",restriction="Pernambuco residence",
    before=n_before,after=nrow(live)))
cat("SINASC Pernambuco residents =",nrow(live),"\n")

# Birth date: 15 January through 2 May 2016, inclusive.
dt <- as.Date(live$DTNASC,"%d%m%Y")
stopifnot(!anyNA(dt),all(format(dt,"%d%m%Y")==live$DTNASC))
n_before <- nrow(live)
live <- live[dt>=as.Date("2016-01-15") & dt<=as.Date("2016-05-02"),]
population_restrictions <- rbind(population_restrictions,
  data.frame(source="SINASC",restriction="Study birth dates",
    before=n_before,after=nrow(live)))

stopifnot(nrow(live)==9592)
cat("SINASC n =",nrow(live),"\n")


# Recorded Q02 is a sensitivity anchor, not a verified clinical case count.
q02_live <- !is.na(live$CODANOMAL) & grepl("Q02",live$CODANOMAL,fixed=TRUE)
stopifnot(sum(q02_live)==89L)
SINASC_Q02_records <- live[q02_live,]
cat("SINASC Q02 records =",sum(q02_live),"\n")

# 2. Population margins and scenario definitions.
# -------------------------------------------------------------------------
# External population information: maternal age
# -------------------------------------------------------------------------
# Maternal age in the SINASC-only live-birth population.
# The case-control analysis uses three age categories: <25, 25-34, >=35.
# Mothers younger than 15 remain eligible and are included in <25.
# The finer <15 / 15-24 split documents their contribution without changing scores.

age_live <- suppressWarnings(as.integer(live$IDADEMAE))
age_population <- age_live
stopifnot(!anyNA(age_population),all(age_population>=0L),all(age_population<99L))

age_fine <- cut(age_population,
  breaks=c(-Inf,14,24,34,Inf),
  labels=c("<15","15-24","25-34",">=35"),right=TRUE)

age_fine_counts <- c(table(age_fine,useNA="no"),
  unknown=sum(is.na(age_population)))
print(age_fine_counts)

# SINASC-only descriptive counts, independently checked against the source.
expected_age_fine <- c("<15"=110L,"15-24"=4661L,"25-34"=3691L,
  ">=35"=1130L,"unknown"=0L)
stopifnot(identical(as.integer(age_fine_counts),as.integer(expected_age_fine)))

# Coarsen to the age categories used in the case-control model.
age_population_cat <- cut(age_population,
  breaks=c(-Inf,24,34,Inf),
  labels=c("<25","25-34",">=35"),right=TRUE)
age_margin <- c(table(age_population_cat,useNA="no"),
  unknown=sum(is.na(age_population)))
print(age_margin)

expected_age_margin <- c("<25"=4771L,"25-34"=3691L,">=35"=1130L,
  "unknown"=0L)
stopifnot(identical(as.integer(age_margin),as.integer(expected_age_margin)))
stopifnot(sum(age_margin)==nrow(live))

# Hospital audit of the SINASC-only live-birth population.
population_hospital <- data.frame(source=rep("SINASC",nrow(live)),
  CODESTAB=live$CODESTAB,maternal_age=age_population,stringsAsFactors=FALSE)
population_hospital$age_fine <- age_fine
population_hospital$age_group <- age_population_cat
hospital_counts <- with(population_hospital,
  table(CODESTAB=factor(CODESTAB,levels=hospitals),source=factor(source,levels="SINASC")))
hospital_age_counts <- with(population_hospital,
  table(CODESTAB=factor(CODESTAB,levels=hospitals),source,age_fine,useNA="ifany"))
hospital_age_margins <- with(population_hospital,
  table(CODESTAB=factor(CODESTAB,levels=hospitals),source,age_group,useNA="ifany"))
hospital_known_age <- with(population_hospital,
  table(CODESTAB=factor(CODESTAB,levels=hospitals),source,known_age=!is.na(maternal_age)))
population_restrictions <- rbind(population_restrictions,
  data.frame(source="SINASC",restriction="Known maternal age",
    before=nrow(live),after=sum(!is.na(age_live))))
stopifnot(identical(as.integer(hospital_counts[,"SINASC"]),
  c(1828L,1375L,1294L,1085L,752L,1263L,1086L,909L)),
  identical(as.integer(colSums(hospital_counts)),9592L))
print(population_restrictions,row.names=FALSE)
print(hospital_counts); print(hospital_age_counts)
print(hospital_age_margins); print(hospital_known_age)
d$age_score <- A

# 3. Estimation methods: original individual-level exact logistic procedure.
# Condition on sum(Y)=32 and, when adjusted, sum(Y*covariate).
# No matching strata. Published model comparisons; original age coding is undocumented.
# Dynamic programming counts subsets with k cases and covariate sum s.
# This is deterministic enumeration in floating-point arithmetic, not MCMC.
# Median-unbiased boundary estimate solves P_beta(T>=Tobs)=.5;
# equal-tail 95% lower endpoint solves the same upper tail=.025; upper=Inf.
# T=sum(Y*Zika), Tobs=13=max support. No mid-P or Firth correction.
# Hirji, Tsiatis & Mehta (1989), American Statistician 43:7-11;
# https://www.stata.com/manuals13/rexlogistic.pdf, Methods and formulas.
subset_counts <- function(v,kmax,smax) {
  a <- matrix(0,kmax+1,smax+1); a[1,1] <- 1
  seen <- 0L
  for(w in v) {
    seen <- seen+1L
    if(w>smax) next
    src <- seq_len(smax-w+1L)
    for(k in seq.int(min(seen,kmax),1L))
      a[k+1L,src+w] <- a[k+1L,src+w]+a[k,src]
  }
  a
}
exact_zika <- function(v) {
  stopifnot(length(v)==nrow(d),all(is.finite(v)),all(v==floor(v)))
  v <- v-min(v) # Centering leaves the conditioned nuisance statistic unchanged.
  m <- sum(d$case); total <- sum(v*d$case); t <- 0:sum(d$zika_positive)
  a <- subset_counts(v[d$zika_positive==1],max(t),total)
  b <- subset_counts(v[d$zika_positive==0],m,total)
  counts <- sapply(t,function(k)sum(a[k+1,]*rev(b[m-k+1,])))
  stopifnot(all(is.finite(counts)),all(counts>=0),tail(counts,1)>0)
  observed <- sum(d$case*d$zika_positive)
  keep <- counts>0; lc <- log(counts[keep]); tt <- t[keep]
  stopifnot(observed==max(tt),length(tt)>1)
  tailprob <- function(beta) {
    q <- lc+beta*tt; q <- exp(q-max(q)); sum(q[tt>=observed])/sum(q)
  }
  beta <- uniroot(function(x)tailprob(x)-.5,c(-30,30),tol=1e-12)$root
  lower <- uniroot(function(x)tailprob(x)-.025,c(-30,30),tol=1e-12)$root
  stopifnot(abs(tailprob(beta)-.5)<1e-10,abs(tailprob(lower)-.025)<1e-10)
  list(beta=beta,OR=exp(beta),lower=exp(lower),upper=Inf,counts=counts,
    nuisance_sum=total,support=tt)
}
## Original case-control analysis: crude and ordinal-age models.
if(!paper2_joint89_only && !paper2_joint31_only) {
stopifnot(!anyNA(A))
d$age_score <- A
{
fits <- list(crude=exact_zika(rep(0,nrow(d))),age=exact_zika(A))


results <- do.call(rbind,lapply(seq_along(fits),function(i) {
 f <- fits[[i]]
 data.frame(model=c("M0","MA")[i],
  beta_Z=f$beta,OR=f$OR,CI_lower=f$lower,CI_upper=f$upper)
}))
cat("Crude and ordinal-age original-study reproductions.\n")
print(results,digits=10,row.names=FALSE)

# Maternal-age specification check for the original-study comparison only.
# Article Methods/Table 3 do not state the regression coding. Annex Table 1
# (printed pp.1-4; PDF pp.3-6) records individual maternal ages in years.
# Keep the ordinal MA result above and A=1,2,3 used by population analyses.
stopifnot(!anyNA(d$maternal_age),all(is.finite(d$maternal_age)),
 all(d$maternal_age==floor(d$maternal_age)),
 identical(A,as.integer(cut(d$maternal_age,c(-Inf,24,34,Inf)))))
# Two category indicators have separate nuisance coefficients. With sum(Y)=32,
# base=33 encodes both indicator sums uniquely; it is only an enumeration index,
# not a numerical age trend or a matching stratum.
age_category_base <- sum(d$case)+1L
age_category_index <- as.integer(A==2L)+age_category_base*as.integer(A==3L)
age_specification_fits <- list(continuous_years=exact_zika(d$maternal_age),
 ordinal_123=fits$age,categorical_indicators=exact_zika(age_category_index))
age_specification_results <- do.call(rbind,lapply(names(age_specification_fits),function(n) {
 f <- age_specification_fits[[n]]
 data.frame(age_specification=n,n=nrow(d),cases=sum(d$case),
  controls=sum(d$case==0),beta_Z=f$beta,OR=f$OR,CI_lower=f$lower,CI_upper=f$upper,
  OR_minus_published_rounded=f$OR-55.6,
  OR_rounds_to_published=round(f$OR,1)==55.6,
  CI_lower_rounds_to_published=round(f$lower,1)==8.5)
}))
cat("Age specifications: unchanged observations and exact median-unbiased procedure.\n")
print(age_specification_results,digits=10,row.names=FALSE)
cat("Published age-adjusted OR 55.6 (8.5-Inf): rounding agreement does not establish the original coding.\n")

}
}


# -------------------------------------------------------------------------
# Live-birth adaptation: subsequent combined-data analyses use d_live only.
# Annex Table 1 footnote explicitly identifies Case 9 as the stillbirth.
# Keep d and the preceding original-study reproduction unchanged.
# Controls were live-born; SINASC supplies the corresponding population frame.
# -------------------------------------------------------------------------
stopifnot(sum(d$id==9L)==1L,d$case[d$id==9L]==1L,
 d$zika_positive[d$id==9L]==0L,d$maternal_age[d$id==9L]==24L)
d_live <- d[d$id!=9L,]
n1_live <- sum(d_live$case==1L)
n0_live <- sum(d_live$case==0L)
stopifnot(nrow(d_live)==93L,n1_live==31L,n0_live==62L,
 sum(d_live$case==1L & d_live$zika_positive==1L)==13L,
 sum(d_live$case==0L & d_live$zika_positive==1L)==0L,
 identical(d_live$id,d$id[d$id!=9L]))
live_sample_checks <- c(n=nrow(d_live),cases=n1_live,controls=n0_live,
 ZIKV_positive_cases=sum(d_live$case==1L & d_live$zika_positive==1L),
 ZIKV_positive_controls=sum(d_live$case==0L & d_live$zika_positive==1L))
print(live_sample_checks)
case_control_glm_results <- paper2_case_control_glm(d_live)
N1_scenarios <- c(baseline=n1_live,Q02_sensitivity=sum(q02_live))
stopifnot(identical(as.integer(N1_scenarios),c(31L,89L)))
fixed_case_scenarios <- data.frame(scenario=names(N1_scenarios),N=nrow(live),
 n1=n1_live,n0=n0_live,N1=as.integer(N1_scenarios),
 N0=nrow(live)-as.integer(N1_scenarios),
 interpretation=c("All population cases sampled: assumption",
 "SINASC Q02 count: sensitivity assumption, not verified clinical total"))
stopifnot(all(fixed_case_scenarios$N1>=n1_live),
 all(fixed_case_scenarios$N0>=n0_live))
print(fixed_case_scenarios,row.names=FALSE)

# Source: paper2_final_models_v2.R:380-884.

# -------------------------------------------------------------------------
# Exact likelihood Zika analysis: fixed N1 and maternal age
# -------------------------------------------------------------------------
# Existing census-case evaluator; original numerical calculation is retained.
# Only the maternal-age margin is supplied; joint ZIKV x age totals are unknown.
# With N1=n1=31, population case cells equal the observed live-born case cells.
# The Q02 sensitivity total is prepared above; it cannot fix case cells at n1.
N_age <- sum(!is.na(age_population_cat))
N1_age <- n1_live
N0_age <- N_age - N1_age
NAge <- as.integer(table(age_population_cat,useNA="no"))
stopifnot(N_age==9592L,identical(NAge,c(4771L,3691L,1130L)),
 N1_age>=n1_live,N0_age>=n0_live,N0_age+N1_age==N_age)
if(N1_age!=n1_live)
 stop("N1>n1 needs compatible additional case allocations. The retained census-case evaluators require N1=n1; no unverified likelihood is substituted.")

# Sample cells, rows=age score 1:3 and columns=Zika 0:1.
z <- d_live$zika_positive
case_az <- with(d_live[d_live$case == 1L, ],
  table(age_score = factor(age_score, levels = 1:3),
        zika_positive = factor(zika_positive, levels = 0:1)))

ctrl_az <- with(d_live[d_live$case == 0L, ],
  table(age_score = factor(age_score, levels = 1:3),
        zika_positive = factor(zika_positive, levels = 0:1)))

# Validate both the reconstructed cells and the matrix ordering used below.
stopifnot(
  identical(as.integer(case_az), c(9L,6L,3L,10L,3L,0L)),
  identical(as.integer(ctrl_az), c(34L,20L,8L,0L,0L,0L))
)
stopifnot(identical(as.integer(case_az),c(9L,6L,3L,10L,3L,0L)),
  identical(as.integer(ctrl_az),c(34L,20L,8L,0L,0L,0L)))

live_sample_table <- cbind(Z0_controls=ctrl_az[,1],Z0_cases=case_az[,1],
 Z1_controls=ctrl_az[,2],Z1_cases=case_az[,2])
rownames(live_sample_table) <- levels(age_population_cat)
stopifnot(sum(case_az)==n1_live,sum(ctrl_az)==n0_live,
 all(rowSums(case_az)+rowSums(ctrl_az)<=NAge))
print(live_sample_table)
# Paper 1 profile order: (<25,Z0),(<25,Z1),(25-34,Z0),(25-34,Z1),(>=35,Z0),(>=35,Z1).
live_profiles <- expand.grid(zika_positive=0:1,age_score=1:3)
nyx_live <- cbind(controls=as.integer(t(ctrl_az)),cases=as.integer(t(case_az)))
stopifnot(identical(as.integer(colSums(nyx_live)),c(62L,31L)))
paper1_live_inputs <- list(x=as.matrix(live_profiles),nyx=nyx_live,N_A=NAge,
 Ny=lapply(N1_scenarios,function(N1)c(N_age-N1,N1)),N_ZA=NULL)
# N_ZA=NULL records that no joint margin was observed. The four explicit
# proportional-age tables below are hypothetical sensitivity inputs.
# 4. Scenario calculations: joint-margin methods and existing N1=31 true likelihoods.
# -------------------------------------------------------------------------
# Complete-joint-margin analyses: validated N1=31 direct MLE, then N1=89 eMLE
# -------------------------------------------------------------------------
N_Z1_values <- c(111L,223L,446L,891L)
make_joint_margin <- function(N_Z1) {
  quota <- N_Z1*NAge/N_age
  positive <- floor(quota)
  left <- N_Z1-sum(positive)
  if(left>0L) {
    ix <- order(quota-positive,decreasing=TRUE)[seq_len(left)]
    positive[ix] <- positive[ix]+1L
  }
  as.integer(as.vector(t(cbind(NAge-positive,positive))))
}
joint_margins <- setNames(lapply(N_Z1_values,make_joint_margin),as.character(N_Z1_values))
joint_margin_checks <- do.call(rbind,lapply(N_Z1_values,function(N_Z1) {
  Nx <- joint_margins[[as.character(N_Z1)]]
  by_age <- matrix(Nx,nrow=3,ncol=2,byrow=TRUE)
  data.frame(scenario_N_Z1=N_Z1,N=sum(Nx),N_A1=sum(by_age[1,]),N_A2=sum(by_age[2,]),`N_{+1+}`=sum(by_age[,2]),N_A3=sum(by_age[3,]),N_Z0=sum(by_age[,1]),check.names=FALSE)
}))
expected_joint_margins <- list(
  `111`=c(4716L,55L,3648L,43L,1117L,13L),
  `223`=c(4660L,111L,3605L,86L,1104L,26L),
  `446`=c(4549L,222L,3519L,172L,1078L,52L),
  `891`=c(4328L,443L,3348L,343L,1025L,105L))
stopifnot(identical(joint_margins,expected_joint_margins),
  all(vapply(joint_margins,function(Nx) all(Nx>=0L),logical(1))),
  all(joint_margin_checks$N==N_age),
  all(as.integer(joint_margin_checks$N_A1)==unname(NAge[1])),
  all(as.integer(joint_margin_checks$N_A2)==unname(NAge[2])),
  all(as.integer(joint_margin_checks$N_A3)==unname(NAge[3])),
  identical(as.integer(joint_margin_checks$`N_{+1+}`),N_Z1_values),
  all(vapply(joint_margins,function(Nx)
    all(Nx>=nyx_live[,1]+nyx_live[,2]),logical(1))))
cat("\nHypothetical joint margins; profile order is age within Z0/Z1 as documented.\n")
print(data.frame(N_Z1=N_Z1_values,do.call(rbind,joint_margins)),row.names=FALSE)

# Fixed initial values carried over from prior fits; these are starting values,
# not comparison targets or reported results.
direct_joint_start_values <- data.frame(N_Z1=N_Z1_values,
  beta0=c(-5.75334661529,-5.75729985380,-5.73864535149,-5.68961580955),
  beta_Z=c(4.25039797020,3.47264400778,2.72362359115,1.96664305053),
  beta_A=c(-0.330631793146,-0.319901847462,-0.316195505204,-0.315570757810))
 x_joint <- as.matrix(live_profiles[,c("zika_positive","age_score")])
if(!paper2_joint89_only) {
{
  Ny31 <- c(N0=N_age-n1_live,N1=n1_live)
  direct_joint_optimizer_objects <- vector("list",length(N_Z1_values))
  direct_joint_fits <- lapply(seq_along(N_Z1_values),function(i) {
    .paper2_started <- proc.time()["elapsed"]
    on.exit(paper2_record_time("Direct_MLE",31L,N_Z1_values[i],.paper2_started,"joint"),add=TRUE)

    N_Z1 <- N_Z1_values[i]; Nx <- joint_margins[[as.character(N_Z1)]]
    N1x <- as.integer(nyx_live[,2])
    ll <- function(b) as.numeric(popind::lt(b,x_joint,Ny31,Nx,nyx_live,N1x)$fn)
    gr <- function(b) as.numeric(popind::lt(b,x_joint,Ny31,Nx,nyx_live,N1x,
                                               deriv=TRUE)$dfn)
    initial_coefficients <- direct_joint_start_values[i,c("beta0","beta_Z","beta_A")]
    starts <- rbind(as.numeric(unlist(initial_coefficients)),c(-6,4,0),c(-5,2.5,-.5),c(-7,5,.2))
    fits <- lapply(seq_len(nrow(starts)),function(j)
      optim(starts[j,],function(b)-ll(b),gr=function(b)-gr(b),method="BFGS",
        hessian=TRUE,control=list(maxit=2000,reltol=1e-12)))
    best <- fits[[which.min(vapply(fits,`[[`,numeric(1),"value"))]]
    converged_pars <- do.call(rbind,lapply(fits[vapply(fits,
      function(z)z$convergence==0L,logical(1))],`[[`,"par"))
    start_parameter_spread <- if(is.null(dim(converged_pars)) ||
      nrow(converged_pars)<2L) Inf else
        max(abs(sweep(converged_pars,2L,best$par,"-")))
    starts_stable <- is.finite(start_parameter_spread) &&
      start_parameter_spread<1e-4
    # Use the observed information returned by the original lt() derivatives;
    # optim's BFGS Hessian is a numerical optimizer diagnostic, not the
    # established likelihood-information calculation used for inference.
    fit_derivatives <- popind::lt(best$par,x_joint,Ny31,Nx,nyx_live,N1x,
                                  deriv=TRUE)
    info <- -matrix(fit_derivatives$d2fn,nrow=length(best$par),
                    ncol=length(best$par))
    info <- (info+t(info))/2
    eig <- eigen(info,symmetric=TRUE,only.values=TRUE)$values
    if(best$convergence!=0L || any(eig<=0) || !starts_stable)
      stop("A direct N1=31 joint-margin refit failed convergence, multi-start stability, or information checks.")
    se <- sqrt(diag(solve(info)))
    ci <- exp(best$par[2]+qnorm(c(.025,.975))*se[2])
    direct_joint_optimizer_objects[[i]] <<- list(N_Z1=N_Z1,starts=starts,
      fits=fits,best=best,derivatives=fit_derivatives,information=info)
    data.frame(N_Z1=N_Z1,beta0=best$par[1],beta_Z=best$par[2],beta_A=best$par[3],
      SE_beta0=se[1],SE_beta_Z=se[2],SE_beta_A=se[3],OR=exp(best$par[2]),
      OR_CI_low=ci[1],OR_CI_high=ci[2],logLik=-best$value,
      convergence=best$convergence,gradient_max=max(abs(gr(best$par))),
      information_min_eigenvalue=min(eig),starts_converged=sum(vapply(fits,
        function(z)z$convergence==0L,logical(1))),
      start_parameter_spread=start_parameter_spread,starts_stable=starts_stable)
  })
  direct_joint_results <- do.call(rbind,direct_joint_fits)
  stopifnot(max(abs(direct_joint_results$OR-exp(direct_joint_results$beta_Z)))<1e-10,
    max(abs(direct_joint_results$OR_CI_low-exp(direct_joint_results$beta_Z-
      qnorm(.975)*direct_joint_results$SE_beta_Z)))<1e-8,
    max(abs(direct_joint_results$OR_CI_high-exp(direct_joint_results$beta_Z+
      qnorm(.975)*direct_joint_results$SE_beta_Z)))<1e-8,
    all(direct_joint_results$starts_stable))
  cat("\nN1=31 direct MLEs (distinct from exploratory N1=89 eMLE).\n")
  print(direct_joint_results,digits=10,row.names=FALSE)
}
}

# The N1=89 proposal and method block is skipped for the N1=31 scoped run.
if(!paper2_joint31_only) {
# Proposal-only starting allocation: start at the observed case-cell lower
# bounds and distribute the remaining 58 cases equally across six profiles.
# These are proposal centers, not estimates of the population case allocation.
proposal_case_lower <- as.numeric(nyx_live[,2])
proposal_case_center <- proposal_case_lower + (89-sum(proposal_case_lower))/6
stopifnot(abs(sum(proposal_case_center)-89)<1e-12,
          all(proposal_case_center>proposal_case_lower))
proposal_inputs <- lapply(N_Z1_values,function(N_Z1) {
  Nx <- joint_margins[[as.character(N_Z1)]]
  upper <- Nx-as.numeric(nyx_live[,1])
  stopifnot(all(proposal_case_center<upper))
  p <- proposal_case_center/Nx
  stopifnot(all(p>0 & p<1))
  list(p1.j=as.numeric(p),target_cases=proposal_case_center,
       expected_cases=sum(Nx*p))
})
names(proposal_inputs) <- as.character(N_Z1_values)
proposal_probability_table <- do.call(rbind,lapply(N_Z1_values,function(N_Z1) {
  z <- proposal_inputs[[as.character(N_Z1)]]
  data.frame(N_Z1=N_Z1,m1=z$target_cases[1],m2=z$target_cases[2],
    m3=z$target_cases[3],m4=z$target_cases[4],m5=z$target_cases[5],
    m6=z$target_cases[6],p1_1=z$p1.j[1],p1_2=z$p1.j[2],
    p1_3=z$p1.j[3],p1_4=z$p1.j[4],p1_5=z$p1.j[5],p1_6=z$p1.j[6],
    expected_cases=z$expected_cases)
}))
cat("\nCalibrated proposal probabilities (tuning values, not estimates).\n")
print(proposal_probability_table,digits=11,row.names=FALSE)

{
  # Preserve this reserved RNG draw: it fixes the completed scenario seeds.
  emle_candidate_seeds <- next_method_seed() # legacy one-seed metadata; scenarios receive stream-derived seeds
  emle_s <- mc_tables
  emle_runs <- list()
  run_joint_emleb <- function(N_Z1,distr,seed) {
  .paper2_started <- proc.time()["elapsed"]
  on.exit(paper2_record_time("eMLEb",89L,N_Z1,.paper2_started,"joint",seed),add=TRUE)

    Nx <- joint_margins[[as.character(N_Z1)]]
    p_canonical <- proposal_inputs[[as.character(N_Z1)]]$p1.j
    # N1j.IS forces the final binomial profile to absorb the remainder.
    # Put the high-capacity (<25,Z=0) profile last for binomial proposals.
    perm <- if(distr=="binomial") c(2L,3L,4L,5L,6L,1L) else seq_len(6L)
    Nx_run <- Nx[perm]; x_run <- x_joint[perm,,drop=FALSE]
    nyx_run <- nyx_live[perm,,drop=FALSE]; p_run <- p_canonical[perm]
    init <- as.numeric(unlist(direct_joint_start_values[direct_joint_start_values$N_Z1==N_Z1,
                                               c("beta0","beta_Z","beta_A")]))
    stopifnot(length(init)==3L,all(is.finite(init)))
    warning_messages <- character()
    call_output <- character()
    ans <- withCallingHandlers(
      tryCatch(capture.output(
        fit <- popind::fit.eMLE.IS(param=init,x=x_run,Ny=c(N_age-89L,89L),
          Nx=Nx_run,nyx=nyx_run,s=emle_s,p1.j=p_run,distr=distr,
          max.zero.rounds=3L,seed=seed),type="output"),
        error=function(e)e),
      warning=function(w) {
        warning_messages <<- c(warning_messages,conditionMessage(w))
      })
    if(!inherits(ans,"error")) call_output <- ans
    if(inherits(ans,"error"))
      return(list(ok=FALSE,N_Z1=N_Z1,distr=distr,seed=seed,
        error=conditionMessage(ans),warnings=paste(warning_messages,collapse=" | "),
        console=paste(call_output,collapse=" | "),
        rejected_candidates=if(is.null(ans$all_rejected_candidates))
          ans$rejected_candidates else ans$all_rejected_candidates,
        accepted_candidates=ans$accepted_candidates,
        total_candidates=ans$total_candidates,
        rejection_rate=ans$rejection_rate,
        replacement_rounds=ans$replacement_rounds,
        max_consecutive_zero_rounds=ans$zero_rounds,
        max_zero_rounds=ans$max_zero_rounds))
    # capture.output() returns text; the fit object is created in the caller's
    # evaluation frame. Re-run the call explicitly if capture did not bind it.
    if(!exists("fit",inherits=FALSE))
      return(list(ok=FALSE,N_Z1=N_Z1,distr=distr,seed=seed,
        error="The captured eMLE call did not retain its fit object.",
        warnings=paste(warning_messages,collapse=" | ")))
    q <- fit$proposal; w <- fit$weights
    # Restore canonical profile order before validating and reporting allocations.
    inv_perm <- order(perm)
    N1j_canonical <- q$N1j[,inv_perm,drop=FALSE]
    Njk_canonical <- q$N_jk[,inv_perm,drop=FALSE]
    n1lower <- matrix(nyx_live[,2],nrow=emle_s,ncol=6,byrow=TRUE)
    n0lower <- matrix(nyx_live[,1],nrow=emle_s,ncol=6,byrow=TRUE)
    allocation_valid <- all(rowSums(N1j_canonical)==89L) &&
      all(N1j_canonical>=n1lower) &&
      all(Njk_canonical-N1j_canonical>=n0lower) &&
      all(Njk_canonical==matrix(Nx,emle_s,6,byrow=TRUE))
    if(!allocation_valid)
      return(list(ok=FALSE,N_Z1=N_Z1,distr=distr,seed=seed,
        error="Returned allocations failed population/sample-cell validation.",
        warnings=paste(warning_messages,collapse=" | ")))
    f <- fit$fit; diag <- f$diagnostics
    list(ok=TRUE,N_Z1=N_Z1,distr=distr,seed=seed,accepted=nrow(q$N1j),
      proposal_mass_min=min(q$di),proposal_mass_max=max(q$di),
      weight_min=min(w),weight_max=max(w),ESS=1/sum(w^2),
      ESS_fraction=(1/sum(w^2))/length(w),top5_weight_share=sum(sort(w,decreasing=TRUE)[1:5]),
      unique_allocations=nrow(unique(as.data.frame(q$N1j))),
      rejection_rate=if(is.null(q$rejection_info$rejection_rate)) 0 else
        q$rejection_info$rejection_rate,
      rejected_candidates=if(is.null(q$rejection_info$rejected_candidates_total)) 0 else
        q$rejection_info$rejected_candidates_total,
      total_candidates=if(is.null(q$rejection_info$total_candidates)) emle_s else
        q$rejection_info$total_candidates,
      replacement_rounds=q$rejection_info$replacement_rounds,
      max_consecutive_zero_rounds=q$rejection_info$max_consecutive_zero_rounds,
      max_zero_rounds=q$rejection_info$max_zero_rounds,
      estimate=fit$fit$estimate,SE=fit$fit$SE,CI=fit$fit$confint,
      OR=exp(fit$fit$estimate[2]),OR_CI=exp(fit$fit$confint[2,]),
      logLik=fit$fit$logLik,convergence=diag$code,iterations=diag$iterations,
       optimizer_converged=isTRUE(diag$converged),
       inference_valid=isTRUE(diag$inference_valid),
      gradient_max=max(abs(diag$gradient)),information_eigenvalues=diag$information_eigenvalues,
       allocation_valid=allocation_valid,initial_value=init,
       allocations=N1j_canonical,normalized_weights=as.numeric(w),
       proposal_masses=as.numeric(q$di),
       fitted_model=fit$fit,
       warnings=paste(warning_messages,collapse=" | "),
      console=paste(call_output,collapse=" | "),
      logLik_scale=fit$logLik_scale)
  }
  # Keep only the supported binomial proposal in this N1=89 analysis.
  emle_configs <- data.frame(N_Z1=N_Z1_values,distr="binomial",
    seed=vapply(N_Z1_values,function(z)next_method_seed(),integer(1)),
    stringsAsFactors=FALSE)
  for(i in seq_len(nrow(emle_configs))) {
    cc <- emle_configs[i,]
    nm <- paste(cc$N_Z1,cc$distr,cc$seed,sep="_")
    emle_runs[[nm]] <- run_joint_emleb(cc$N_Z1,cc$distr,cc$seed)
  }
    # Build each summary column explicitly. This preserves failed proposal
  # configurations as diagnostic rows without relying on rbind name matching.
  num_value <- function(z,nm,index=1L,default=NA_real_) {
    v <- z[[nm]]
    if(is.null(v) || length(v)<index || is.na(v[index])) default
    else as.numeric(v[index])
  }
  char_value <- function(z,nm,default="") {
    v <- z[[nm]]
    if(is.null(v) || !length(v) || is.na(v[1])) default else as.character(v[1])
  }
  emle_run_summary <- data.frame(
    N_Z1=vapply(emle_runs,num_value,numeric(1),nm="N_Z1"),
    distr=vapply(emle_runs,char_value,character(1),nm="distr"),
    seed=vapply(emle_runs,num_value,numeric(1),nm="seed"),
    success=vapply(emle_runs,function(z)isTRUE(z$ok),logical(1)),
    error=vapply(emle_runs,char_value,character(1),nm="error"),
    accepted=vapply(emle_runs,num_value,numeric(1),nm="accepted"),
    rejection_rate=vapply(emle_runs,num_value,numeric(1),nm="rejection_rate"),
    rejected_candidates=vapply(emle_runs,num_value,numeric(1),nm="rejected_candidates"),
    total_candidates=vapply(emle_runs,num_value,numeric(1),nm="total_candidates"),
    proposal_mass_min=vapply(emle_runs,num_value,numeric(1),nm="proposal_mass_min"),
    proposal_mass_max=vapply(emle_runs,num_value,numeric(1),nm="proposal_mass_max"),
    weight_min=vapply(emle_runs,num_value,numeric(1),nm="weight_min"),
    weight_max=vapply(emle_runs,num_value,numeric(1),nm="weight_max"),
    ESS=vapply(emle_runs,num_value,numeric(1),nm="ESS"),
    ESS_fraction=vapply(emle_runs,num_value,numeric(1),nm="ESS_fraction"),
    top5_weight_share=vapply(emle_runs,num_value,numeric(1),nm="top5_weight_share"),
    unique_allocations=vapply(emle_runs,num_value,numeric(1),nm="unique_allocations"),
    replacement_rounds=vapply(emle_runs,num_value,numeric(1),nm="replacement_rounds"),
    max_consecutive_zero_rounds=vapply(emle_runs,num_value,numeric(1),nm="max_consecutive_zero_rounds"),
    max_zero_rounds=vapply(emle_runs,num_value,numeric(1),nm="max_zero_rounds"),
    convergence=vapply(emle_runs,num_value,numeric(1),nm="convergence"),
    optimizer_converged=vapply(emle_runs,function(z)isTRUE(z$optimizer_converged),logical(1)),
    inference_valid=vapply(emle_runs,function(z)isTRUE(z$inference_valid),logical(1)),
    iterations=vapply(emle_runs,num_value,numeric(1),nm="iterations"),
    gradient_max=vapply(emle_runs,num_value,numeric(1),nm="gradient_max"),
    information_min_eigenvalue=vapply(emle_runs,function(z) {
      e <- z$information_eigenvalues
      if(is.null(e) || !length(e)) NA_real_ else min(e)
    },numeric(1)),
    beta0=vapply(emle_runs,num_value,numeric(1),nm="estimate",index=1L),
    beta_Z=vapply(emle_runs,num_value,numeric(1),nm="estimate",index=2L),
    beta_A=vapply(emle_runs,num_value,numeric(1),nm="estimate",index=3L),
    SE_beta0=vapply(emle_runs,num_value,numeric(1),nm="SE",index=1L),
    SE_beta_Z=vapply(emle_runs,num_value,numeric(1),nm="SE",index=2L),
    SE_beta_A=vapply(emle_runs,num_value,numeric(1),nm="SE",index=3L),
    OR=vapply(emle_runs,num_value,numeric(1),nm="OR"),
    OR_CI_low=vapply(emle_runs,num_value,numeric(1),nm="OR_CI",index=1L),
    OR_CI_high=vapply(emle_runs,num_value,numeric(1),nm="OR_CI",index=2L),
    logLik=vapply(emle_runs,num_value,numeric(1),nm="logLik"),
    warnings=vapply(emle_runs,char_value,character(1),nm="warnings"),
    console=vapply(emle_runs,char_value,character(1),nm="console"),
    stringsAsFactors=FALSE)
  emle_run_summary$N1 <- 89L
  emle_run_summary$proposal_status <- "Diagnostic pilot only; review weight and seed stability before inference"
  cat("\nN1=89 fixed-joint-margin eMLEb results and existing diagnostics.\n")

  print(emle_run_summary,digits=8,row.names=FALSE)
}

# Paper 1 methods for N1=89 with a supplied complete joint N_ZA margin.
# The two covariates are represented by six ordered profiles, with the same
# two-column design (ZIKV status, ordinal maternal-age score) used by lt().
{
  n1_89_joint_method_Ny <- c(N_age-89L,89L)
  n1_89_joint_method_start <- function(N_Z1) {
    as.numeric(unlist(direct_joint_start_values[
      direct_joint_start_values$N_Z1==N_Z1,c("beta0","beta_Z","beta_A")]))
  }

  # Paper 1's known-joint-margin weighted likelihood (IPW) uses the original
  # outcome-stratum weights and the supplied profile totals in popind::lw().
  fit_paper1_ipw_joint <- function(N_Z1) {
  .paper2_started <- proc.time()["elapsed"]
  on.exit(paper2_record_time("wMLENX",89L,N_Z1,.paper2_started),add=TRUE)

    Nx <- joint_margins[[as.character(N_Z1)]]
    init <- n1_89_joint_method_start(N_Z1)
    warnings <- character()
    ans <- tryCatch(withCallingHandlers({
      data_svy <- popind::data.to.units(y=0:1,x=x_joint,
        Ny=n1_89_joint_method_Ny,nyx=nyx_live)
      opt <- stats::nlm(popind::minuslw,p=init,x=x_joint,
        Ny=n1_89_joint_method_Ny,Nx=Nx,nyx=nyx_live,data_svy=data_svy,
        deriv=TRUE,hessian=TRUE)
      score_cov <- popind::lw(param=opt$estimate,x=x_joint,
        Ny=n1_89_joint_method_Ny,Nx=Nx,nyx=nyx_live,data_svy=data_svy,
        deriv=TRUE)$covU
      inv_info <- solve(opt$hessian)
      sandwich <- inv_info %*% score_cov %*% inv_info
      info_eigen <- eigen(opt$hessian,symmetric=TRUE,only.values=TRUE)$values
      cov_eigen <- eigen(sandwich,symmetric=TRUE,only.values=TRUE)$values
      inference_ok <- opt$code %in% c(1,2) &&
        all(is.finite(opt$estimate)) && all(is.finite(sandwich)) &&
        all(is.finite(opt$gradient)) && all(info_eigen>0) &&
        all(cov_eigen>0)
      se <- if(inference_ok) sqrt(diag(sandwich)) else rep(NA_real_,3L)
      ci_beta <- if(inference_ok) cbind(
        lower=opt$estimate-1.96*se,upper=opt$estimate+1.96*se) else
        matrix(NA_real_,nrow=3L,ncol=2L,
          dimnames=list(NULL,c("lower","upper")))
      list(N_Z1=N_Z1,N1=89L,N0=N_age-89L,estimate=opt$estimate,
        SE=se,CI=ci_beta,OR=exp(opt$estimate[2L]),
        OR_CI=exp(ci_beta[2L,]),objective=-opt$minimum,
        convergence=opt$code,iterations=opt$iterations,
        gradient_max=max(abs(opt$gradient)),
        information_eigenvalues=info_eigen,
        covariance_eigenvalues=cov_eigen,inference_valid=inference_ok,
        warnings="")
    },warning=function(w) {
      warnings <<- c(warnings,conditionMessage(w))
    }),error=function(e)e)
    if(inherits(ans,"error")) return(list(N_Z1=N_Z1,N1=89L,ok=FALSE,
      error=conditionMessage(ans),warnings=paste(unique(warnings),collapse=" | ")))
    ans$ok <- TRUE
    ans$warnings <- paste(unique(warnings),collapse=" | ")
    ans
  }
  n1_89_joint_ipw <- lapply(N_Z1_values,fit_paper1_ipw_joint)
  names(n1_89_joint_ipw) <- as.character(N_Z1_values)
  n1_89_joint_ipw_summary <- do.call(rbind,lapply(n1_89_joint_ipw,function(z) {
    if(!isTRUE(z$ok)) return(data.frame(N_Z1=z$N_Z1,N1=z$N1,
      beta0=NA_real_,beta_Z=NA_real_,beta_A=NA_real_,SE_beta_Z=NA_real_,
      OR=NA_real_,OR_CI_low=NA_real_,OR_CI_high=NA_real_,
      objective=NA_real_,convergence=NA_integer_,iterations=NA_integer_,
      gradient_max=NA_real_,information_min_eigenvalue=NA_real_,
      inference_valid=FALSE,warnings=z$warnings,error=z$error))
    data.frame(N_Z1=z$N_Z1,N1=z$N1,beta0=z$estimate[1L],
      beta_Z=z$estimate[2L],beta_A=z$estimate[3L],SE_beta_Z=z$SE[2L],
      OR=z$OR,OR_CI_low=z$OR_CI[1L],OR_CI_high=z$OR_CI[2L],
      objective=z$objective,convergence=z$convergence,iterations=z$iterations,
      gradient_max=z$gradient_max,
      information_min_eigenvalue=min(z$information_eigenvalues),
      inference_valid=z$inference_valid,warnings=z$warnings,error="")
  }))
  cat("\nPaper 1 known-joint-margin IPW (N1=89); profile totals are fixed.\n")
  print(n1_89_joint_ipw_summary,digits=9,row.names=FALSE)

  # Load only the original Paper 1 Wakefield function definitions into a private
  # environment. The source file is read, never modified; no Paper 1 workflow
  # or simulation is sourced or executed.
  paper1_functions_file <- normalizePath(file.path(paper2_dir,"R",
    "functions_01.R"),winslash="/",mustWork=FALSE)
  if(!file.exists(paper1_functions_file))
    stop("Paper 1 Wakefield source was not found: ",paper1_functions_file,
         call.=FALSE)
  wakefield_env <- new.env(parent=globalenv())
  wakefield_names <- c("AloglikNEW","AloglikNEW.setK","maxAlikNEW","ATRUE2JK")
  for(expr in parse(file=paper1_functions_file)) {
    if(is.call(expr) && identical(expr[[1L]],as.name("<-")) &&
       length(expr)==3L && is.symbol(expr[[2L]]) &&
       is.call(expr[[3L]]) && identical(expr[[3L]][[1L]],as.name("function")) &&
       as.character(expr[[2L]]) %in% wakefield_names)
      eval(expr,envir=wakefield_env)
  }
  if(!all(vapply(wakefield_names,function(nm)
    exists(nm,envir=wakefield_env,inherits=FALSE),logical(1))))
    stop("The Paper 1 Wakefield implementation is incomplete in ",
         paper1_functions_file,call.=FALSE)
  # ATRUE2JK() only uses parp for a simulation coverage flag. It is NA here
  # because this application has no known true coefficient vector.
  wakefield_env$parp <- rep(NA_real_,ncol(cbind(1,x_joint)))

  fit_paper1_wakefield_joint <- function(N_Z1) {
  .paper2_started <- proc.time()["elapsed"]
  on.exit(paper2_record_time("Wakeb",89L,N_Z1,.paper2_started),add=TRUE)

    Nx <- joint_margins[[as.character(N_Z1)]]
    init <- n1_89_joint_method_start(N_Z1)
    warnings <- character()
    ans <- tryCatch(withCallingHandlers({
      reference <- wakefield_env$ATRUE2JK(param=init,x=x_joint,
        Ni=n1_89_joint_method_Ny,nijk=nyx_live,Nj=Nx,apprx="binom")
      # ATRUE2JK() returns estimates and Hessian SEs but not nlm diagnostics.
      # Repeat its same maxAlikNEW/nlm call to expose convergence and curvature.
      nj <- rowSums(nyx_live); ni <- colSums(nyx_live)
      unsampled_margin <- Nx-nj
      unsampled_outcomes <- n1_89_joint_method_Ny-ni
      opt <- stats::nlm(wakefield_env$maxAlikNEW,p=init,x=x_joint,
        Ni=unsampled_outcomes,nijk=nyx_live,Njk=unsampled_margin,K=NULL,
        apprx="binom",paramxz=NULL,hessian=TRUE)
      estimate <- opt$estimate
      info_eigen <- eigen(opt$hessian,symmetric=TRUE,only.values=TRUE)$values
      se <- sqrt(diag(solve(opt$hessian)))
      reference_se <- as.numeric(reference[,"SEu"])
      agrees <- max(abs(estimate-as.numeric(reference[,"Coef"])))<1e-7 &&
        max(abs(se-reference_se))<1e-7
      inference_ok <- opt$code %in% c(1,2) && all(is.finite(estimate)) &&
        all(is.finite(se)) && all(info_eigen>0) && agrees
      ci_beta <- if(inference_ok) cbind(lower=estimate-1.96*se,
        upper=estimate+1.96*se) else matrix(NA_real_,nrow=3L,ncol=2L,
          dimnames=list(NULL,c("lower","upper")))
      list(N_Z1=N_Z1,N1=89L,N0=N_age-89L,estimate=estimate,SE=se,
        CI=ci_beta,OR=exp(estimate[2L]),OR_CI=exp(ci_beta[2L,]),
        logLik=-opt$minimum,convergence=opt$code,iterations=opt$iterations,
        gradient_max=max(abs(opt$gradient)),information_eigenvalues=info_eigen,
        reference_agreement=agrees,inference_valid=inference_ok,warnings="")
    },warning=function(w) {
      warnings <<- c(warnings,conditionMessage(w))
    }),error=function(e)e)
    if(inherits(ans,"error")) return(list(N_Z1=N_Z1,N1=89L,ok=FALSE,
      error=conditionMessage(ans),warnings=paste(unique(warnings),collapse=" | ")))
    ans$ok <- TRUE
    ans$warnings <- paste(unique(warnings),collapse=" | ")
    ans
  }
  n1_89_joint_wakefield <- lapply(N_Z1_values,fit_paper1_wakefield_joint)
  names(n1_89_joint_wakefield) <- as.character(N_Z1_values)
  n1_89_joint_wakefield_summary <- do.call(rbind,lapply(
    n1_89_joint_wakefield,function(z) {
      if(!isTRUE(z$ok)) return(data.frame(N_Z1=z$N_Z1,N1=z$N1,
        beta0=NA_real_,beta_Z=NA_real_,beta_A=NA_real_,SE_beta_Z=NA_real_,
        OR=NA_real_,OR_CI_low=NA_real_,OR_CI_high=NA_real_,logLik=NA_real_,
        convergence=NA_integer_,iterations=NA_integer_,gradient_max=NA_real_,
        information_min_eigenvalue=NA_real_,reference_agreement=FALSE,
        inference_valid=FALSE,warnings=z$warnings,error=z$error))
      data.frame(N_Z1=z$N_Z1,N1=z$N1,beta0=z$estimate[1L],
        beta_Z=z$estimate[2L],beta_A=z$estimate[3L],SE_beta_Z=z$SE[2L],
        OR=z$OR,OR_CI_low=z$OR_CI[1L],OR_CI_high=z$OR_CI[2L],
        logLik=z$logLik,convergence=z$convergence,iterations=z$iterations,
        gradient_max=z$gradient_max,
        information_min_eigenvalue=min(z$information_eigenvalues),
        reference_agreement=z$reference_agreement,
        inference_valid=z$inference_valid,warnings=z$warnings,error="")
    }))
  cat("\nPaper 1 Wakefield binomial approximation (N1=89, fixed N_ZA).\n")
  print(n1_89_joint_wakefield_summary,digits=9,row.names=FALSE)

  if(paper2_joint89_only || paper2_complete) {
  paper2_rng_before_extra89 <- .Random.seed
  # Load the unchanged Paper 1 wMCEM implementation and its table-likelihood
  # dependencies into a private environment. The current x matrix has six
  # profiles and three regression coefficients; no Paper 1 source is edited.
  paper1_method_env <- new.env(parent=globalenv())
  paper1_method_env$nyx <- nyx_live
  paper1_method_env$parp <- rep(NA_real_,3L)
  paper1_method_dependencies <- c("p1gx.logis","deriv.ell","ALLcombsPROD",
    "data.to.units","data.to.counts","vec.to.binmatrix","minuslw","lw")
  for(nm in paper1_method_dependencies) {
    if(!exists(nm,envir=asNamespace("popind"),inherits=FALSE))
      stop("Required existing popind method dependency is missing: ",nm,
           call.=FALSE)
    assign(nm,get(nm,envir=asNamespace("popind"),inherits=FALSE),
           envir=paper1_method_env)
  }
  load_paper1_function_definitions <- function(file,names,env) {
    if(!file.exists(file)) stop("Paper 1 method source is missing: ",file,
                                call.=FALSE)
    found <- character()
    visit <- function(expr) {
      if(is.call(expr) && identical(expr[[1L]],as.name("<-")) &&
         length(expr)==3L && is.symbol(expr[[2L]]) &&
         is.call(expr[[3L]]) && identical(expr[[3L]][[1L]],as.name("function")) &&
         as.character(expr[[2L]]) %in% names) {
        eval(expr,envir=env)
        found <<- c(found,as.character(expr[[2L]]))
        return(invisible(NULL))
      }
      if(is.call(expr) || is.expression(expr))
        for(ii in seq_along(expr)) visit(expr[[ii]])
      invisible(NULL)
    }
    for(expr in parse(file=file)) visit(expr)
    missing <- setdiff(names,found)
    if(length(missing)) stop("Paper 1 function(s) not found in ",file,": ",
                             paste(missing,collapse=", "),call.=FALSE)
    invisible(NULL)
  }
  load_paper1_function_definitions(file.path(paper2_dir,"R_codex","paper2_support","table_loglik.R"),
    c("ell.table","ell.EM","minus.ell.EM","MCEM2way_cc"),paper1_method_env)
  load_paper1_function_definitions(file.path(paper2_dir,"R_codex","paper2_support","paper1_legacy.R"),
    "fit.wmcem.application",paper1_method_env)
  load_paper1_function_definitions(file.path(paper2_dir,"R_codex","paper2_support",
    "validate_paper1_2x4_scenario1.R"),c("fit.MCrake","fit.svy.calibrated"),
    paper1_method_env)

  # A common result row keeps attempted errors, warnings and non-estimable
  # methods alongside returned solver values without treating them as inference.
  new_joint_method_row <- function(method,N_Z1,seed=NA_real_,beta0=NA_real_,
      beta_Z=NA_real_,beta_A=NA_real_,SE_beta_Z=NA_real_,OR=NA_real_,
      OR_CI_low=NA_real_,OR_CI_high=NA_real_,logLik=NA_real_,
      convergence=NA_real_,iterations=NA_real_,gradient_max=NA_real_,
      information_min_eigenvalue=NA_real_,
      inference_valid=FALSE,status="not_run",error="",warnings="",
      elapsed_seconds=NA_real_,accepted=NA_real_,rejection_rate=NA_real_,
      ESS=NA_real_,weight_max=NA_real_,top5_weight_share=NA_real_) {
    data.frame(method=method,N1=89L,N_Z1=as.integer(N_Z1),
      N_Z0=as.integer(N_age-N_Z1),seed=as.numeric(seed),beta0=beta0,
      beta_Z=beta_Z,beta_A=beta_A,SE_beta_Z=SE_beta_Z,OR=OR,
      OR_CI_low=OR_CI_low,OR_CI_high=OR_CI_high,logLik=logLik,
      convergence=convergence,iterations=iterations,gradient_max=gradient_max,
      information_min_eigenvalue=information_min_eigenvalue,
      inference_valid=isTRUE(inference_valid),status=status,error=error,
      warnings=warnings,elapsed_seconds=elapsed_seconds,accepted=accepted,
      rejection_rate=rejection_rate,ESS=ESS,weight_max=weight_max,
      top5_weight_share=top5_weight_share,stringsAsFactors=FALSE)
  }
  method_num_or_na <- function(object,name) {
    value <- object[[name]]
    if(is.null(value) || !length(value) || !is.finite(value[1]))
      NA_real_ else as.numeric(value[1])
  }
  n1_89_joint_method_rows <- list()

  # One eMLEb run per margin; do not repeat fits for seed checking.
  emle_reproducibility <- NULL
  emle_repro_repeat_runs <- NULL
  for(N_Z1 in N_Z1_values) {
    for(seed in emle_configs$seed[emle_configs$N_Z1==N_Z1]) {
      z <- emle_runs[[paste(N_Z1,"binomial",seed,sep="_")]]
      n1_89_joint_method_rows[[length(n1_89_joint_method_rows)+1L]] <-
        new_joint_method_row("eMLEb",N_Z1,seed,
          beta0=if(z$ok)z$estimate[1] else NA_real_,
          beta_Z=if(z$ok)z$estimate[2] else NA_real_,
          beta_A=if(z$ok)z$estimate[3] else NA_real_,
          SE_beta_Z=if(z$ok)z$SE[2] else NA_real_,
          OR=if(z$ok)z$OR else NA_real_,
          OR_CI_low=if(z$ok)z$OR_CI[1] else NA_real_,
          OR_CI_high=if(z$ok)z$OR_CI[2] else NA_real_,
          logLik=if(z$ok)z$logLik else NA_real_,
          convergence=if(z$ok)z$convergence else NA_real_,
          iterations=if(z$ok)z$iterations else NA_real_,
          gradient_max=if(z$ok)z$gradient_max else NA_real_,
          inference_valid=if(z$ok)z$inference_valid else FALSE,
          status=if(z$ok)"returned; exploratory diagnostic" else "failed",
          error=if(z$ok)"" else z$error,warnings=z$warnings,
          accepted=if(z$ok)z$accepted else method_num_or_na(z,"accepted_candidates"),
          rejection_rate=method_num_or_na(z,"rejection_rate"),
          ESS=method_num_or_na(z,"ESS"),
          weight_max=method_num_or_na(z,"weight_max"),
          top5_weight_share=method_num_or_na(z,"top5_weight_share"))
    }
  }
  # Monte Carlo adequacy is evaluated by separate full-script executions
  # at mc_tables = 5000L and 10000L, never by choosing between seeds.

  # Wakeb and wMLENX use the original Paper 1 implementations already called
  # above. Preserve the original SE procedures and diagnostics.
  for(i in seq_along(N_Z1_values)) {
    z <- n1_89_joint_ipw[[as.character(N_Z1_values[i])]]
    n1_89_joint_method_rows[[length(n1_89_joint_method_rows)+1L]] <-
      new_joint_method_row("wMLENX",N_Z1_values[i],beta0=if(z$ok)z$estimate[1] else NA_real_,
        beta_Z=if(z$ok)z$estimate[2] else NA_real_,
        beta_A=if(z$ok)z$estimate[3] else NA_real_,
        SE_beta_Z=if(z$ok)z$SE[2] else NA_real_,OR=if(z$ok)z$OR else NA_real_,
        OR_CI_low=if(z$ok)z$OR_CI[1] else NA_real_,
        OR_CI_high=if(z$ok)z$OR_CI[2] else NA_real_,
        logLik=if(z$ok)z$objective else NA_real_,
        convergence=if(z$ok)z$convergence else NA_real_,
        iterations=if(z$ok)z$iterations else NA_real_,
        gradient_max=if(z$ok)z$gradient_max else NA_real_,
        information_min_eigenvalue=if(z$ok)
          min(z$information_eigenvalues) else NA_real_,
        inference_valid=if(z$ok)z$inference_valid else FALSE,
        status=if(z$ok)"returned" else "failed",error=if(z$ok)"" else z$error,
        warnings=z$warnings)
    z <- n1_89_joint_wakefield[[as.character(N_Z1_values[i])]]
    n1_89_joint_method_rows[[length(n1_89_joint_method_rows)+1L]] <-
      new_joint_method_row("Wakeb",N_Z1_values[i],beta0=if(z$ok)z$estimate[1] else NA_real_,
        beta_Z=if(z$ok)z$estimate[2] else NA_real_,
        beta_A=if(z$ok)z$estimate[3] else NA_real_,
        SE_beta_Z=if(z$ok)z$SE[2] else NA_real_,OR=if(z$ok)z$OR else NA_real_,
        OR_CI_low=if(z$ok)z$OR_CI[1] else NA_real_,
        OR_CI_high=if(z$ok)z$OR_CI[2] else NA_real_,
        logLik=if(z$ok)z$logLik else NA_real_,
        convergence=if(z$ok)z$convergence else NA_real_,
        iterations=if(z$ok)z$iterations else NA_real_,
        gradient_max=if(z$ok)z$gradient_max else NA_real_,
        information_min_eigenvalue=if(z$ok)
          min(z$information_eigenvalues) else NA_real_,
        inference_valid=if(z$ok)z$inference_valid else FALSE,
        status=if(z$ok)"returned" else "failed",error=if(z$ok)"" else z$error,
        warnings=z$warnings)
  }

  # Run the unchanged Paper 1 wMCEM wrapper for each eMLEb allocation sample.
  # This captures any method error as a result row; no proposal weights or
  # likelihood calculations are altered here.
  for(N_Z1 in N_Z1_values) for(seed in emle_configs$seed[emle_configs$N_Z1==N_Z1]) {
    emle <- emle_runs[[paste(N_Z1,"binomial",seed,sep="_")]]
    started <- proc.time()["elapsed"]
    warnings <- character()
    ans <- if(!isTRUE(emle$ok)) simpleError("wMCEM requires a successful eMLEb allocation sample") else
      tryCatch(withCallingHandlers({
        Nx <- joint_margins[[as.character(N_Z1)]]
        ISb <- list(N1j=emle$allocations,
          N_jk=matrix(rep(Nx,emle$accepted),nrow=emle$accepted,byrow=TRUE))
        wake <- matrix(n1_89_joint_wakefield[[as.character(N_Z1)]]$estimate,
          ncol=1L,dimnames=list(NULL,"Coef"))
        paper1_method_env$fit.wmcem.application(
          param=n1_89_joint_method_start(N_Z1),x=x_joint,
          Ny=n1_89_joint_method_Ny,nyx=nyx_live,IS=ISb,
          wt=emle$normalized_weights,s=emle$accepted,wake=wake)
      },warning=function(w)warnings <<- c(warnings,conditionMessage(w))),
        error=function(e)e)
    if(inherits(ans,"error")) {
      n1_89_joint_method_rows[[length(n1_89_joint_method_rows)+1L]] <-
        new_joint_method_row("wMCEM",N_Z1,seed,status="error",
          error=conditionMessage(ans),warnings=paste(unique(warnings),collapse=" | "),
          elapsed_seconds=unname(proc.time()["elapsed"]-started),
          accepted=if(emle$ok)emle$accepted else NA_real_,
          rejection_rate=method_num_or_na(emle,"rejection_rate"),
          ESS=method_num_or_na(emle,"ESS"),
          weight_max=method_num_or_na(emle,"weight_max"),
          top5_weight_share=method_num_or_na(emle,"top5_weight_share"))
    } else {
      raw <- ans$raw; b <- as.numeric(ans$estimate); se <- as.numeric(ans$se)
      ci <- exp(b[2]+qnorm(c(.025,.975))*se[2])
      n1_89_joint_method_rows[[length(n1_89_joint_method_rows)+1L]] <-
        new_joint_method_row("wMCEM",N_Z1,seed,b[1],b[2],b[3],se[2],
          exp(b[2]),ci[1],ci[2],-raw$minimum,raw$code,
          raw$number.iterations,max(abs(raw$gradient)),
          min(eigen(raw$hessian,symmetric=TRUE,only.values=TRUE)$values),
          raw$code %in% c(1,2) && all(is.finite(c(b,se))),
          if(raw$code %in% c(1,2))"returned" else "optimizer_not_converged",
          warnings=paste(unique(warnings),collapse=" | "),
          elapsed_seconds=unname(proc.time()["elapsed"]-started),
          accepted=emle$accepted,rejection_rate=emle$rejection_rate,
          ESS=emle$ESS,weight_max=emle$weight_max,
          top5_weight_share=emle$top5_weight_share)
    }
  }

  # MCrake's original single-X helper cannot take a matrix design. This
  # six-profile adapter retains its original profile-cell calibration-weight
  # calculation and then uses the existing Paper 1 weighted likelihood with
  # the ZIKV + ordinal-age design. Singular cell calibration is captured.
  fit_mcrake_joint <- function(N_Z1,emle) {
    Nx <- joint_margins[[as.character(N_Z1)]]
    Ny <- n1_89_joint_method_Ny; profile_id <- seq_len(6L)
    data_count <- paper1_method_env$data.to.counts(y=0:1,x=profile_id,
      Ny=Ny,nyx=nyx_live)
    xy <- paste(data_count$x,data_count$y,sep="")
    Ixy <- paper1_method_env$vec.to.binmatrix(xy,xy)
    Nxy_est <- colSums(Ixy*data_count$w*data_count$counts)
    IxyIxyT <- paper1_method_env$ALLcombsPROD(Ixy,2)
    ISb <- list(N1j=emle$allocations,
      N_jk=matrix(rep(Nx,emle$accepted),nrow=emle$accepted,byrow=TRUE))
    Nxy_MC <- colSums(cbind(ISb$N1j,ISb$N_jk-ISb$N1j)*
      emle$normalized_weights)
    cell_info <- matrix(colSums(data_count$w*IxyIxyT*data_count$counts),
      ncol=length(xy),nrow=length(xy),byrow=TRUE)
    lambda <- (Nxy_MC-Nxy_est) %*% chol2inv(cell_info)
    cw <- data_count$w*(1+rowSums(matrix(lambda,nrow=nrow(data_count),
      ncol=length(xy),byrow=TRUE)*Ixy))
    cw_cases <- cw[as.character(data_count$y)=="1"]
    cw_controls <- cw[as.character(data_count$y)=="0"]
    data_units <- as.data.frame(paper1_method_env$data.to.units(y=0:1,
      x=x_joint,Ny=Ny,nyx=nyx_live))
    profile <- match(paste(data_units$zika_positive,data_units$age_score),
      paste(live_profiles$zika_positive,live_profiles$age_score))
    data_units$w <- ifelse(data_units$y==1,cw_cases[profile],cw_controls[profile])
    opt <- stats::nlm(popind::minuslw,p=n1_89_joint_method_start(N_Z1),
      x=x_joint,Ny=Ny,nyx=nyx_live,data_svy=data_units,
      deriv=TRUE,hessian=TRUE)
    score_cov <- popind::lw(param=opt$estimate,x=x_joint,Ny=Ny,
      nyx=nyx_live,data_svy=data_units,deriv=TRUE)$covU
    invinfo <- solve(opt$hessian)
    sandcov <- invinfo%*%score_cov%*%invinfo
    list(opt=opt,se=sqrt(diag(sandcov)),covariance=sandcov,
      information_eigenvalues=eigen(opt$hessian,symmetric=TRUE,
        only.values=TRUE)$values,weights=data_units$w)
  }
  for(N_Z1 in N_Z1_values) for(seed in emle_configs$seed[emle_configs$N_Z1==N_Z1]) {
    emle <- emle_runs[[paste(N_Z1,"binomial",seed,sep="_")]]
    started <- proc.time()["elapsed"]; warnings <- character()
    ans <- if(!isTRUE(emle$ok)) simpleError("MCrake requires a successful eMLEb allocation sample") else
      tryCatch(withCallingHandlers(fit_mcrake_joint(N_Z1,emle),
        warning=function(w)warnings <<- c(warnings,conditionMessage(w))),
        error=function(e)e)
    if(inherits(ans,"error")) {
      n1_89_joint_method_rows[[length(n1_89_joint_method_rows)+1L]] <-
        new_joint_method_row("MCrake_wMLE",N_Z1,seed,status="error",
          error=conditionMessage(ans),warnings=paste(unique(warnings),collapse=" | "),
          elapsed_seconds=unname(proc.time()["elapsed"]-started),
          accepted=if(emle$ok)emle$accepted else NA_real_,
          rejection_rate=method_num_or_na(emle,"rejection_rate"),
          ESS=method_num_or_na(emle,"ESS"),
          weight_max=method_num_or_na(emle,"weight_max"),
          top5_weight_share=method_num_or_na(emle,"top5_weight_share"))
    } else {
      b <- ans$opt$estimate; se <- ans$se
      ci <- exp(b[2]+qnorm(c(.025,.975))*se[2])
      valid <- ans$opt$code %in% c(1,2) && all(is.finite(c(b,se))) &&
        all(ans$information_eigenvalues>0) && all(eigen(ans$covariance,
          symmetric=TRUE,only.values=TRUE)$values>0)
      n1_89_joint_method_rows[[length(n1_89_joint_method_rows)+1L]] <-
        new_joint_method_row("MCrake_wMLE",N_Z1,seed,b[1],b[2],b[3],se[2],
          exp(b[2]),ci[1],ci[2],-ans$opt$minimum,ans$opt$code,
          ans$opt$iterations,max(abs(ans$opt$gradient)),
          min(ans$information_eigenvalues),valid,
          if(valid)"returned" else "inference_check_failed",
          warnings=paste(unique(warnings),collapse=" | "),
          elapsed_seconds=unname(proc.time()["elapsed"]-started),
          accepted=emle$accepted,rejection_rate=emle$rejection_rate,
          ESS=emle$ESS,weight_max=emle$weight_max,
          top5_weight_share=emle$top5_weight_share)
    }
  }

  # Paper 1 svy/svyx/svyyx: the six-profile design retains the same case-control
  # weights and model. svyx and svyyx calibrate to the supplied profile margin,
  # with svyyx also including the outcome margin. All errors are retained.
  fit_joint_survey <- function(N_Z1,method) {
    Nx <- joint_margins[[as.character(N_Z1)]]
    ds <- d_live[,c("case","zika_positive","age_score")]
    ds$profile <- factor(match(paste(ds$zika_positive,ds$age_score),
      paste(live_profiles$zika_positive,live_profiles$age_score)),levels=1:6)
    ds$base_weight <- ifelse(ds$case==1L,89/n1_live,(N_age-89)/n0_live)
    des <- survey::svydesign(id=~1,strata=~case,weights=~base_weight,data=ds)
    if(method!="svy") {
      p <- c("(Intercept)"=N_age,
        setNames(as.numeric(Nx[2:6]),paste0("profile",2:6)))
      formula <- if(method=="svyx") ~profile else ~profile+case
      if(method=="svyyx") p <- c(p,case=89)
      des <- survey::calibrate(des,formula=formula,population=p,
                               bounds=c(1e-4,Inf))
    }
    fit <- survey::svyglm(case~zika_positive+age_score,design=des,
                          family=stats::quasibinomial())
    co <- stats::coef(fit); vc <- stats::vcov(fit)
    se <- sqrt(diag(vc)); ci <- tryCatch(stats::confint(fit),error=function(e)
      matrix(NA_real_,nrow=length(co),ncol=2L,dimnames=list(names(co),NULL)))
    list(fit=fit,estimate=co,se=se,CI=ci)
  }
  n1_89_joint_survey <- list()
  for(N_Z1 in N_Z1_values) for(method in c("svy","svyx","svyyx")) {
    started <- proc.time()["elapsed"]; warnings <- character()
    ans <- tryCatch(withCallingHandlers(fit_joint_survey(N_Z1,method),
      warning=function(w)warnings <<- c(warnings,conditionMessage(w))),
      error=function(e)e)
    n1_89_joint_survey[[paste(N_Z1,method,sep="_")]] <- ans
    if(inherits(ans,"error")) {
      n1_89_joint_method_rows[[length(n1_89_joint_method_rows)+1L]] <-
        new_joint_method_row(method,N_Z1,status="error",
          error=conditionMessage(ans),warnings=paste(unique(warnings),collapse=" | "),
          elapsed_seconds=unname(proc.time()["elapsed"]-started))
    } else {
      co <- ans$estimate; se <- ans$se
      cirow <- ans$CI["zika_positive",]
      n1_89_joint_method_rows[[length(n1_89_joint_method_rows)+1L]] <-
        new_joint_method_row(method,N_Z1,
          beta0=unname(co["(Intercept)"]),beta_Z=unname(co["zika_positive"]),
          beta_A=unname(co["age_score"]),SE_beta_Z=unname(se["zika_positive"]),
          OR=exp(unname(co["zika_positive"])),
          OR_CI_low=exp(cirow[1]),OR_CI_high=exp(cirow[2]),
          convergence=if(is.null(ans$fit$converged))NA_real_ else
            as.numeric(ans$fit$converged),iterations=ans$fit$iter,
          inference_valid=FALSE,status="solver_returned; complete separation",
          warnings=paste(unique(warnings),collapse=" | "),
          elapsed_seconds=unname(proc.time()["elapsed"]-started))
    }
  }
  n1_89_joint_method_results <- do.call(rbind,n1_89_joint_method_rows)
  cat("\nPaper 1 method attempts for fixed N_ZA, N1=89. eMLEm was excluded.\n")
  print(n1_89_joint_method_results,digits=8,row.names=FALSE)
  if(paper2_complete) .Random.seed <- paper2_rng_before_extra89
  }
}
}

# Scoped execution ends here. It saves a separate timestamped output set and
# never enters the N1=31, separate-margin, age-only, or general calibration
# sections below.
if(paper2_joint89_only) {
  profile_labels <- c("<25,Z0","<25,Z1","25-34,Z0","25-34,Z1",
                      ">=35,Z0",">=35,Z1")
  age_labels <- rep(c("<25","25-34",">=35"),each=2L)
  z_labels <- rep(c(0L,1L),times=3L)
  joint_margin_output <- do.call(rbind,lapply(N_Z1_values,function(N_Z1) {
    Nx <- joint_margins[[as.character(N_Z1)]]
    data.frame(N1=89L,N_Z1=N_Z1,profile_order=seq_len(6L),
      profile=profile_labels,age_group=age_labels,zika_status=z_labels,
      population_count=as.integer(Nx),stringsAsFactors=FALSE)
  }))
  stopifnot(identical(sort(unique(n1_89_joint_method_results$N_Z1)),
      N_Z1_values),
    all(n1_89_joint_method_results$N1==89L),
    !any(n1_89_joint_method_results$method=="eMLEm"),
    all(vapply(joint_margins,function(Nx)sum(Nx)==N_age,logical(1))))

  cat("\nScoped N1=89 results: console only; no files written.\n")
  cat("\nMethods with returned numerical results (separation remains flagged):\n")
  print(n1_89_joint_method_results[,c("method","N_Z1","seed","beta_Z",
    "SE_beta_Z","OR","OR_CI_low","OR_CI_high","convergence",
    "inference_valid","status","error","warnings")],digits=8,row.names=FALSE)
  if(!interactive()) quit(save="no",status=0L)
  stop("Scoped --joint-N1-89-only mode is intended for Rscript execution.",
       call.=FALSE)
}

# Scoped N1=n1=31 complete-joint-margin methods. The direct likelihood above is
# the existing validated fit; eMLEb is also called, but its allocation is
# deterministic because the observed case cells exhaust the population case
# total. No N1=89 or incomplete-margin analysis is entered in this mode.
if(paper2_joint31_only || paper2_complete) {
  paper2_rng_before_extra31 <- .Random.seed
  if(paper2_complete) set.seed(master_seed)
  Ny31 <- c(N0=N_age-31L,N1=31L)
  seeds31 <- next_method_seed()
  accepted31 <- mc_tables
  n1_31_method_rows <- list()
  add31 <- function(method,N_Z1,seed=NA_real_,beta0=NA_real_,beta_Z=NA_real_,
      beta_A=NA_real_,SE_beta_Z=NA_real_,OR=NA_real_,OR_CI_low=NA_real_,
      OR_CI_high=NA_real_,logLik=NA_real_,convergence=NA_real_,
      iterations=NA_real_,gradient_max=NA_real_,inference_valid=FALSE,
      status="returned",error="",warnings="",elapsed_seconds=NA_real_,
      accepted=NA_real_,rejection_rate=NA_real_,ESS=NA_real_) {
    data.frame(method=method,N1=31L,N_Z1=as.integer(N_Z1),
      N_Z0=as.integer(N_age-N_Z1),seed=as.numeric(seed),beta0=beta0,
      beta_Z=beta_Z,beta_A=beta_A,SE_beta_Z=SE_beta_Z,OR=OR,
      OR_CI_low=OR_CI_low,OR_CI_high=OR_CI_high,logLik=logLik,
      convergence=convergence,iterations=iterations,gradient_max=gradient_max,
      inference_valid=isTRUE(inference_valid),status=status,error=error,
      warnings=warnings,elapsed_seconds=elapsed_seconds,accepted=accepted,
      rejection_rate=rejection_rate,ESS=ESS,stringsAsFactors=FALSE)
  }
  # Preserve the direct MLE results produced by the existing Paper 2 block.
  for(i in seq_along(N_Z1_values)) {
    z <- direct_joint_results[i,]
    n1_31_method_rows[[length(n1_31_method_rows)+1L]] <- add31(
      "Direct_MLE",z$N_Z1,beta0=z$beta0,beta_Z=z$beta_Z,beta_A=z$beta_A,
      SE_beta_Z=z$SE_beta_Z,OR=z$OR,OR_CI_low=z$OR_CI_low,
      OR_CI_high=z$OR_CI_high,logLik=z$logLik,convergence=z$convergence,
      iterations=NA_real_,gradient_max=z$gradient_max,
      inference_valid=z$starts_stable && z$information_min_eigenvalue>0,
      status="existing direct-likelihood result")
  }

  # Original Paper 1 definitions are loaded into a private environment; source
  # files are read only. Shared likelihood functions remain in popind.
  paper1_functions_file <- normalizePath(file.path(paper2_dir,"R",
    "functions_01.R"),winslash="/",mustWork=TRUE)
  wakefield_env31 <- new.env(parent=globalenv())
  wake_names31 <- c("AloglikNEW","AloglikNEW.setK","maxAlikNEW","ATRUE2JK")
  for(expr in parse(file=paper1_functions_file))
    if(is.call(expr) && identical(expr[[1L]],as.name("<-")) &&
       length(expr)==3L && is.symbol(expr[[2L]]) &&
       is.call(expr[[3L]]) && identical(expr[[3L]][[1L]],as.name("function")) &&
       as.character(expr[[2L]]) %in% wake_names31) eval(expr,envir=wakefield_env31)
  wakefield_env31$parp <- rep(NA_real_,ncol(cbind(1,x_joint)))
  method_env31 <- new.env(parent=globalenv())
  method_env31$nyx <- nyx_live
  method_env31$parp <- rep(NA_real_,3L)
  for(nm in c("p1gx.logis","deriv.ell","ALLcombsPROD","data.to.units",
              "data.to.counts","vec.to.binmatrix","minuslw","lw"))
    assign(nm,get(nm,envir=asNamespace("popind"),inherits=FALSE),
           envir=method_env31)
  load_defs31 <- function(file,names,env) {
    found <- character()
    visit <- function(expr) {
      if(is.call(expr) && identical(expr[[1L]],as.name("<-")) &&
         length(expr)==3L && is.symbol(expr[[2L]]) &&
         is.call(expr[[3L]]) && identical(expr[[3L]][[1L]],as.name("function")) &&
         as.character(expr[[2L]]) %in% names) {
        eval(expr,envir=env); found <<- c(found,as.character(expr[[2L]])); return()
      }
      if(is.call(expr) || is.expression(expr))
        for(j in seq_along(expr)) visit(expr[[j]])
    }
    for(expr in parse(file=file)) visit(expr)
    if(length(setdiff(names,found))) stop("Missing Paper 1 definition(s): ",
      paste(setdiff(names,found),collapse=", ")," in ",file,call.=FALSE)
  }
  load_defs31(file.path(paper2_dir,"R_codex","paper2_support","table_loglik.R"),
    c("ell.table","ell.EM","minus.ell.EM","MCEM2way_cc"),method_env31)
  load_defs31(file.path(paper2_dir,"R_codex","paper2_support","paper1_legacy.R"),"fit.wmcem.application",method_env31)
  load_defs31(file.path(paper2_dir,"R_codex","paper2_support","validate_paper1_2x4_scenario1.R"),
    c("fit.MCrake","fit.svy.calibrated"),method_env31)
  start31 <- function(N_Z1) as.numeric(unlist(direct_joint_start_values[
    direct_joint_start_values$N_Z1==N_Z1,c("beta0","beta_Z","beta_A")]))

  # eMLEb uses N1j.IS's deterministic zero-remainder branch. p1.j is therefore
  # unused; the two established seeds are retained as reproducibility checks.
  for(N_Z1 in N_Z1_values) for(seed in seeds31) {
    Nx <- joint_margins[[as.character(N_Z1)]]; started <- proc.time()["elapsed"]
    ans <- tryCatch(popind::fit.eMLE.IS(param=start31(N_Z1),x=x_joint,
      Ny=Ny31,Nx=Nx,nyx=nyx_live,s=accepted31,p1.j=rep(.5,6L),
      distr="binomial",max.zero.rounds=3L,seed=seed),error=function(e)e)
    if(inherits(ans,"error")) {
      n1_31_method_rows[[length(n1_31_method_rows)+1L]] <- add31(
        "eMLEb",N_Z1,seed,status="error",error=conditionMessage(ans),
        elapsed_seconds=unname(proc.time()["elapsed"]-started))
    } else {
      f <- ans$fit; dg <- f$diagnostics; b <- f$estimate; se <- f$SE
      ci <- exp(f$confint[2L,]); pp <- ans$proposal
      fixed <- all(pp$N1j==matrix(nyx_live[,2],nrow=accepted31,
                                   ncol=6L,byrow=TRUE))
      stopifnot(fixed,all(ans$weights==1/accepted31),all(pp$di==1))
      n1_31_method_rows[[length(n1_31_method_rows)+1L]] <- add31(
        "eMLEb",N_Z1,seed,b[1],b[2],b[3],se[2],exp(b[2]),ci[1],ci[2],
        f$logLik,dg$code,dg$iterations,max(abs(dg$gradient)),
        isTRUE(dg$inference_valid),"deterministic allocations; returned",
        elapsed_seconds=unname(proc.time()["elapsed"]-started),
        accepted=nrow(pp$N1j),rejection_rate=0,ESS=1/sum(ans$weights^2))
    }
  }

  # Wakefield binomial approximation: with zero unsampled cases this reduces
  # to its boundary case; retain the original function and record any failure.
  n1_31_wake <- list()
  for(N_Z1 in N_Z1_values) {
    Nx <- joint_margins[[as.character(N_Z1)]]; started <- proc.time()["elapsed"]
    warns <- character()
    ans <- tryCatch(withCallingHandlers({
      ref <- wakefield_env31$ATRUE2JK(param=start31(N_Z1),x=x_joint,Ni=Ny31,
        nijk=nyx_live,Nj=Nx,apprx="binom")
      opt <- stats::nlm(wakefield_env31$maxAlikNEW,p=start31(N_Z1),x=x_joint,
        Ni=Ny31-colSums(nyx_live),nijk=nyx_live,Njk=Nx-rowSums(nyx_live),
        K=NULL,apprx="binom",paramxz=NULL,hessian=TRUE)
      se <- sqrt(diag(solve(opt$hessian))); eig <- eigen(opt$hessian,
        symmetric=TRUE,only.values=TRUE)$values
      agree <- max(abs(opt$estimate-as.numeric(ref[,"Coef"])))<1e-7 &&
        max(abs(se-as.numeric(ref[,"SEu"])))<1e-7
      list(ref=ref,opt=opt,se=se,eig=eig,agree=agree)
    },warning=function(w) warns <<- c(warns,conditionMessage(w))),
      error=function(e)e)
    if(inherits(ans,"error")) {
      n1_31_wake[[as.character(N_Z1)]] <- ans
      n1_31_method_rows[[length(n1_31_method_rows)+1L]] <- add31(
        "Wakeb",N_Z1,status="error",error=conditionMessage(ans),
        warnings=paste(unique(warns),collapse=" | "),
        elapsed_seconds=unname(proc.time()["elapsed"]-started))
    } else {
      o <- ans$opt; b <- o$estimate; ci <- exp(b[2]+qnorm(c(.025,.975))*ans$se[2])
      n1_31_wake[[as.character(N_Z1)]] <- ans
      n1_31_method_rows[[length(n1_31_method_rows)+1L]] <- add31(
        "Wakeb",N_Z1,beta0=b[1],beta_Z=b[2],beta_A=b[3],
        SE_beta_Z=ans$se[2],OR=exp(b[2]),OR_CI_low=ci[1],OR_CI_high=ci[2],
        logLik=-o$minimum,convergence=o$code,iterations=o$iterations,
        gradient_max=max(abs(o$gradient)),inference_valid=o$code%in%c(1,2) &&
          all(ans$eig>0) && ans$agree,status=if(ans$agree)"returned" else
          "reference comparison failed",warnings=paste(unique(warns),collapse=" | "),
        elapsed_seconds=unname(proc.time()["elapsed"]-started))
    }
  }

  # Known-joint-margin weighted likelihood using existing popind functions.
  n1_31_ipw <- list()
  for(N_Z1 in N_Z1_values) {
    Nx <- joint_margins[[as.character(N_Z1)]]; started <- proc.time()["elapsed"]
    warns <- character()
    ans <- tryCatch(withCallingHandlers({
      data_svy <- popind::data.to.units(y=0:1,x=x_joint,Ny=Ny31,nyx=nyx_live)
      opt <- stats::nlm(popind::minuslw,p=start31(N_Z1),x=x_joint,Ny=Ny31,
        Nx=Nx,nyx=nyx_live,data_svy=data_svy,deriv=TRUE,hessian=TRUE)
      score_cov <- popind::lw(param=opt$estimate,x=x_joint,Ny=Ny31,Nx=Nx,
        nyx=nyx_live,data_svy=data_svy,deriv=TRUE)$covU
      ii <- solve(opt$hessian); vc <- ii%*%score_cov%*%ii
      eig <- eigen(opt$hessian,symmetric=TRUE,only.values=TRUE)$values
      se <- sqrt(diag(vc)); ci <- exp(opt$estimate[2]+qnorm(c(.025,.975))*se[2])
      list(opt=opt,se=se,ci=ci,eig=eig)
    },warning=function(w) warns <<- c(warns,conditionMessage(w))),
      error=function(e)e)
    if(inherits(ans,"error")) {
      n1_31_ipw[[as.character(N_Z1)]] <- ans
      n1_31_method_rows[[length(n1_31_method_rows)+1L]] <- add31(
        "wMLENX",N_Z1,status="error",error=conditionMessage(ans),
        warnings=paste(unique(warns),collapse=" | "),
        elapsed_seconds=unname(proc.time()["elapsed"]-started))
    } else {
      o <- ans$opt; b <- o$estimate; ev <- ans$eig
      valid <- o$code%in%c(1,2) && all(is.finite(c(b,ans$se))) && all(ev>0)
      n1_31_ipw[[as.character(N_Z1)]] <- ans
      n1_31_method_rows[[length(n1_31_method_rows)+1L]] <- add31(
        "wMLENX",N_Z1,beta0=b[1],beta_Z=b[2],beta_A=b[3],SE_beta_Z=ans$se[2],
        OR=exp(b[2]),OR_CI_low=ans$ci[1],OR_CI_high=ans$ci[2],
        logLik=-o$minimum,convergence=o$code,iterations=o$iterations,
        gradient_max=max(abs(o$gradient)),inference_valid=valid,
        warnings=paste(unique(warns),collapse=" | "),
        elapsed_seconds=unname(proc.time()["elapsed"]-started))
    }
  }

  # MCEM and MCrake receive the same deterministic case allocation for both
  # established seeds; errors from their existing implementations are retained.
  n1_31_emle <- list()
  for(N_Z1 in N_Z1_values) for(seed in seeds31) {
    Nx <- joint_margins[[as.character(N_Z1)]]
    ans <- tryCatch(popind::fit.eMLE.IS(param=start31(N_Z1),x=x_joint,
      Ny=Ny31,Nx=Nx,nyx=nyx_live,s=accepted31,p1.j=rep(.5,6L),
      distr="binomial",max.zero.rounds=3L,seed=seed),error=function(e)e)
    n1_31_emle[[paste(N_Z1,seed,sep="_")]] <- ans
  }
  for(N_Z1 in N_Z1_values) for(seed in seeds31) {
    key <- paste(N_Z1,seed,sep="_"); ans <- n1_31_emle[[key]]
    started <- proc.time()["elapsed"]
    res <- if(inherits(ans,"error")) ans else tryCatch({
      IS <- list(N1j=ans$proposal$N1j,
        N_jk=matrix(rep(joint_margins[[as.character(N_Z1)]],accepted31),
                    nrow=accepted31,byrow=TRUE))
      wake <- matrix(n1_31_wake[[as.character(N_Z1)]]$opt$estimate,ncol=1L,
                     dimnames=list(NULL,"Coef"))
      method_env31$fit.wmcem.application(param=start31(N_Z1),x=x_joint,
        Ny=Ny31,nyx=nyx_live,IS=IS,wt=ans$weights,s=accepted31,wake=wake)
    },error=function(e)e)
    if(inherits(res,"error")) {
      n1_31_method_rows[[length(n1_31_method_rows)+1L]] <- add31(
        "wMCEM",N_Z1,seed,status="error",error=conditionMessage(res),
        accepted=if(!inherits(ans,"error"))accepted31 else NA_real_,
        ESS=if(!inherits(ans,"error"))1/sum(ans$weights^2) else NA_real_,
        elapsed_seconds=unname(proc.time()["elapsed"]-started))
    } else {
      raw <- res$raw; b <- as.numeric(res$estimate); se <- as.numeric(res$se)
      ci <- exp(b[2]+qnorm(c(.025,.975))*se[2])
      n1_31_method_rows[[length(n1_31_method_rows)+1L]] <- add31(
        "wMCEM",N_Z1,seed,b[1],b[2],b[3],se[2],exp(b[2]),ci[1],ci[2],
        -raw$minimum,raw$code,raw$number.iterations,max(abs(raw$gradient)),
        raw$code%in%c(1,2)&&all(is.finite(c(b,se))),
        elapsed_seconds=unname(proc.time()["elapsed"]-started),
        accepted=accepted31,rejection_rate=0,ESS=1/sum(ans$weights^2))
    }
  }
  fit_mcrake31 <- function(N_Z1,ans) {
    Nx <- joint_margins[[as.character(N_Z1)]]
    counts <- method_env31$data.to.counts(y=0:1,x=seq_len(6L),Ny=Ny31,
                                           nyx=nyx_live)
    xy <- paste(counts$x,counts$y,sep="")
    Ixy <- method_env31$vec.to.binmatrix(xy,xy)
    IxyIxyT <- method_env31$ALLcombsPROD(Ixy,2)
    Nxy_est <- colSums(Ixy*counts$w*counts$counts)
    Nxy_MC <- colSums(cbind(ans$proposal$N1j,
      matrix(rep(Nx,accepted31),accepted31,byrow=TRUE)-ans$proposal$N1j)*
      ans$weights)
    cell_info <- matrix(colSums(counts$w*IxyIxyT*counts$counts),
      ncol=length(xy),nrow=length(xy),byrow=TRUE)
    lambda <- (Nxy_MC-Nxy_est)%*%chol2inv(cell_info)
    cw <- counts$w*(1+rowSums(matrix(lambda,nrow=nrow(counts),
      ncol=length(xy),byrow=TRUE)*Ixy))
    units <- as.data.frame(method_env31$data.to.units(y=0:1,x=x_joint,
      Ny=Ny31,nyx=nyx_live))
    profile <- match(paste(units$zika_positive,units$age_score),
      paste(live_profiles$zika_positive,live_profiles$age_score))
    units$w <- ifelse(units$y==1,cw[as.character(counts$y)=="1"][profile],
                      cw[as.character(counts$y)=="0"][profile])
    opt <- stats::nlm(popind::minuslw,p=start31(N_Z1),x=x_joint,Ny=Ny31,
      nyx=nyx_live,data_svy=units,deriv=TRUE,hessian=TRUE)
    score <- popind::lw(param=opt$estimate,x=x_joint,Ny=Ny31,nyx=nyx_live,
      data_svy=units,deriv=TRUE)$covU
    inv <- solve(opt$hessian); vc <- inv%*%score%*%inv
    list(opt=opt,se=sqrt(diag(vc)),eig=eigen(opt$hessian,symmetric=TRUE,
      only.values=TRUE)$values,vc=vc)
  }
  for(N_Z1 in N_Z1_values) for(seed in seeds31) {
    ans <- n1_31_emle[[paste(N_Z1,seed,sep="_")]]
    started <- proc.time()["elapsed"]
    res <- if(inherits(ans,"error")) ans else tryCatch(fit_mcrake31(N_Z1,ans),
      error=function(e)e)
    if(inherits(res,"error")) {
      n1_31_method_rows[[length(n1_31_method_rows)+1L]] <- add31(
        "MCrake_wMLE",N_Z1,seed,status="error",error=conditionMessage(res),
        accepted=if(!inherits(ans,"error"))accepted31 else NA_real_,
        rejection_rate=0,ESS=if(!inherits(ans,"error"))
          1/sum(ans$weights^2) else NA_real_,
        elapsed_seconds=unname(proc.time()["elapsed"]-started))
    } else {
      o <- res$opt; b <- o$estimate; ci <- exp(b[2]+qnorm(c(.025,.975))*res$se[2])
      valid <- o$code%in%c(1,2) && all(is.finite(c(b,res$se))) && all(res$eig>0)
      n1_31_method_rows[[length(n1_31_method_rows)+1L]] <- add31(
        "MCrake_wMLE",N_Z1,seed,b[1],b[2],b[3],res$se[2],exp(b[2]),ci[1],ci[2],
        -o$minimum,o$code,o$iterations,max(abs(o$gradient)),valid,
        accepted=accepted31,rejection_rate=0,ESS=1/sum(ans$weights^2),
        elapsed_seconds=unname(proc.time()["elapsed"]-started))
    }
  }

  # Paper 1 survey and calibration variants are attempted with the fixed joint
  # profile targets. Empty sample profiles may make calibration infeasible.
  fit_survey31 <- function(N_Z1,method) {
    Nx <- joint_margins[[as.character(N_Z1)]]
    ds <- d_live[,c("case","zika_positive","age_score")]
    ds$profile <- factor(match(paste(ds$zika_positive,ds$age_score),
      paste(live_profiles$zika_positive,live_profiles$age_score)),levels=1:6)
    ds$base_weight <- ifelse(ds$case==1L,31/n1_live,(N_age-31L)/n0_live)
    des <- survey::svydesign(id=~1,strata=~case,weights=~base_weight,data=ds)
    if(method!="svy") {
      targets <- c("(Intercept)"=N_age,
        setNames(as.numeric(Nx[2:6]),paste0("profile",2:6)))
      f <- if(method=="svyx") ~profile else ~profile+case
      if(method=="svyyx") targets <- c(targets,case=31)
      des <- survey::calibrate(des,formula=f,population=targets,bounds=c(1e-4,Inf))
    }
    fit <- survey::svyglm(case~zika_positive+age_score,design=des,
                          family=stats::quasibinomial())
    list(fit=fit,b=stats::coef(fit),se=sqrt(diag(stats::vcov(fit))),
         ci=tryCatch(stats::confint(fit),error=function(e)NULL))
  }
  survey31 <- list()
  for(N_Z1 in N_Z1_values) for(method in c("svy","svyx","svyyx")) {
    started <- proc.time()["elapsed"]; warns <- character()
    res <- tryCatch(withCallingHandlers(fit_survey31(N_Z1,method),
      warning=function(w)warns <<- c(warns,conditionMessage(w))),error=function(e)e)
    survey31[[paste(N_Z1,method,sep="_")]] <- res
    if(inherits(res,"error")) n1_31_method_rows[[length(n1_31_method_rows)+1L]] <-
      add31(method,N_Z1,status="error",error=conditionMessage(res),
        warnings=paste(unique(warns),collapse=" | "),
        elapsed_seconds=unname(proc.time()["elapsed"]-started)) else {
      ci <- res$ci; lo <- if(is.null(ci)) NA_real_ else ci["zika_positive",1]
      hi <- if(is.null(ci)) NA_real_ else ci["zika_positive",2]
      n1_31_method_rows[[length(n1_31_method_rows)+1L]] <- add31(method,N_Z1,
        beta0=res$b[1],beta_Z=res$b[2],beta_A=res$b[3],
        SE_beta_Z=res$se[2],OR=exp(res$b[2]),OR_CI_low=exp(lo),
        OR_CI_high=exp(hi),convergence=as.numeric(res$fit$converged),
        iterations=res$fit$iter,inference_valid=FALSE,
        status="solver result; complete separation",
        warnings=paste(unique(warns),collapse=" | "),
        elapsed_seconds=unname(proc.time()["elapsed"]-started))
    }
  }
  n1_31_joint_method_results <- do.call(rbind,n1_31_method_rows)
  stopifnot(identical(sort(unique(n1_31_joint_method_results$N_Z1)),N_Z1_values),
    all(n1_31_joint_method_results$N1==31L),
    !any(n1_31_joint_method_results$method=="eMLEm"))
  cat("\nPaper 1 method attempts for fixed N_ZA, N1=n1=31. eMLEm excluded.\n")
  print(n1_31_joint_method_results,digits=8,row.names=FALSE)

  labels31 <- c("<25,Z0","<25,Z1","25-34,Z0","25-34,Z1",">=35,Z0",">=35,Z1")
  margins31 <- do.call(rbind,lapply(N_Z1_values,function(N_Z1)
    data.frame(N1=31L,N_Z1=N_Z1,profile_order=seq_len(6L),
      profile=labels31,population_count=joint_margins[[as.character(N_Z1)]])))
  if(paper2_joint31_only) cat("\nScoped N1=31 method results: console only; no files written.\n") else
    cat("\nN1=31 joint-margin methods completed; results will be included in the run outputs.\n")

  if(paper2_complete) .Random.seed <- paper2_rng_before_extra31
  if(paper2_joint31_only) {
    if(!interactive()) quit(save="no",status=0L)
    stop("Scoped --joint-N1-31-only mode is intended for Rscript execution.",call.=FALSE)
  }
}

# Exact factorised incomplete-table log-likelihood.
# M_a is the unknown population Zika-positive count in age group a.
# Constants are retained so the reported maximised log-likelihood is reproducible.
logchoose0 <- function(n,k) lchoose(n,k)
xlogxN <- function(x,N) ifelse(x==0,0,x*log(x/N))

log_h <- function(t,cc,dd,p,N) {
  xlogxN(t,N) + cc*log(p) + (t-cc)*log1p(-p) -
    lgamma(t-cc-dd+1) - lgamma(dd+1) - lgamma(cc+1)
}

logsumexp <- function(x) {
  if(all(x == -Inf)) return(-Inf)
  m <- max(x)
  m + log(sum(exp(x-m)))
}

# Exact N1=31 likelihood with separate N_Z and N_A margins.
# For each N_Z1, enumerate every age allocation of the N_Z1 ZIKV-positive records
# that can contain the observed sample profile counts. Population case cells
# are fixed at the observed liveborn case counts because N1=n1=31.
enumerate_separate_ZA_margins <- function(N_Z1) {
  sample_by_age_Z <- matrix(rowSums(nyx_live),nrow=3,ncol=2,byrow=TRUE)
  z_lower <- sample_by_age_Z[,2]
  z_upper <- NAge-sample_by_age_Z[,1]
  first_lower <- max(z_lower[1],N_Z1-z_upper[2]-z_upper[3])
  first_upper <- min(z_upper[1],N_Z1-z_lower[2]-z_lower[3])
  pieces <- lapply(seq.int(first_lower,first_upper),function(z1) {
    second_lower <- max(z_lower[2],N_Z1-z1-z_upper[3])
    second_upper <- min(z_upper[2],N_Z1-z1-z_lower[3])
    if(second_lower>second_upper) return(NULL)
    z2 <- seq.int(second_lower,second_upper)
    cbind(z1=rep.int(z1,length(z2)),z2=z2,z3=N_Z1-z1-z2)
  })
  z <- do.call(rbind,Filter(Negate(is.null),pieces))
  storage.mode(z) <- "integer"
  Nx <- matrix(NA_integer_,nrow=nrow(z),ncol=6L)
  for(a in 1:3) {
    Nx[,2*a-1L] <- NAge[a]-z[,a]
    Nx[,2*a] <- z[,a]
  }
  sample_lower <- rowSums(nyx_live)
  stopifnot(all(rowSums(Nx)==N_age),
            all(sweep(Nx,2L,sample_lower,`>=`)),
            all(rowSums(z)==N_Z1),all(z>=matrix(z_lower,nrow(z),3L,byrow=TRUE)),
            all(z<=matrix(z_upper,nrow(z),3L,byrow=TRUE)))
  Nx
}

prepare_separate_margin_likelihood <- function(Nx_candidates,
                                               Ny=c(N_age-31L,31L)) {
  S <- nrow(Nx_candidates)
  N1x <- matrix(as.numeric(nyx_live[,2]),nrow=S,ncol=6L,byrow=TRUE)
  n0x <- matrix(as.numeric(nyx_live[,1]),nrow=S,ncol=6L,byrow=TRUE)
  n1x <- matrix(as.numeric(nyx_live[,2]),nrow=S,ncol=6L,byrow=TRUE)
  pop_term <- matrix(0,nrow=S,ncol=6L)
  positive <- Nx_candidates>0
  pop_term[positive] <- Nx_candidates[positive]*
    log(Nx_candidates[positive]/N_age)
  fixed_term <- pop_term - lgamma(Nx_candidates-N1x-n0x+1) -
    lgamma(N1x-n1x+1) - lgamma(n0x+1) - lgamma(n1x+1)
  constant <- lgamma(N_age+1) - lchoose(Ny[2],sum(nyx_live[,2])) -
    lchoose(Ny[1],sum(nyx_live[,1]))
  list(fixed=rowSums(fixed_term)+constant,
       cases=as.numeric(nyx_live[,2]),controls=Nx_candidates-N1x)
}

separate_margin_loglik <- function(beta,cache,chunk_size=50000L) {
  if(length(beta)!=3L || any(!is.finite(beta)))
    stop("beta must contain three finite coefficients.")
  p <- as.numeric(popind::p1gx.logis(param=beta,x=x_joint))
  logp <- log(p); log1mp <- log1p(-p)
  logp_matrix <- matrix(rep(logp,each=chunk_size),nrow=chunk_size,ncol=6L)
  log1mp_matrix <- matrix(rep(log1mp,each=chunk_size),nrow=chunk_size,ncol=6L)
  starts <- seq.int(1L,length(cache$fixed),by=chunk_size)
  chunk_log_sums <- vapply(starts,function(first) {
    ix <- first:min(length(cache$fixed),first+chunk_size-1L)
    controls <- cache$controls[ix,,drop=FALSE]
    cases <- matrix(cache$cases,nrow=length(ix),ncol=6L,byrow=TRUE)
    lp <- logp_matrix[seq_along(ix),,drop=FALSE]
    lq <- log1mp_matrix[seq_along(ix),,drop=FALSE]
    log_terms <- matrix(0,nrow=length(ix),ncol=6L)
    positive_controls <- controls>0
    positive_cases <- cases>0
    log_terms[positive_controls] <- controls[positive_controls]*lq[positive_controls]
    log_terms[positive_cases] <- log_terms[positive_cases] +
      cases[positive_cases]*lp[positive_cases]
    logsumexp(cache$fixed[ix]+rowSums(log_terms))
  },numeric(1))
  logsumexp(chunk_log_sums)
}

{
  separate_N1_31_candidates <- setNames(lapply(N_Z1_values,
    enumerate_separate_ZA_margins),as.character(N_Z1_values))
  separate_N1_31_candidate_counts <- vapply(separate_N1_31_candidates,nrow,integer(1))
  expected_separate_counts <- choose(N_Z1_values-11L,2L)
  stopifnot(identical(unname(separate_N1_31_candidate_counts),
                      as.integer(expected_separate_counts)))
  separate_N1_31_likelihood_cache <- lapply(separate_N1_31_candidates,
    prepare_separate_margin_likelihood)
  separate_N1_31_starts <- rbind(c(-6,4,0),c(-5,2.5,-.5),c(-7,5,.2))
  separate_N1_31_optimizer_objects <- vector("list",length(N_Z1_values))
  separate_N1_31_fits <- lapply(seq_along(N_Z1_values),function(i) {
    .paper2_started <- proc.time()["elapsed"]
    on.exit(paper2_record_time("Exact finite sum",31L,N_Z1_values[i],.paper2_started,"separate"),add=TRUE)

    N_Z1 <- N_Z1_values[i]
    Nx_candidates <- separate_N1_31_candidates[[as.character(N_Z1)]]
    likelihood_cache <- separate_N1_31_likelihood_cache[[as.character(N_Z1)]]
    initial_coefficients <- as.numeric(unlist(direct_joint_start_values[i,
      c("beta0","beta_Z","beta_A")]))
    starts <- rbind(initial_coefficients,separate_N1_31_starts)
    fit_time <- system.time({
      fits <- lapply(seq_len(nrow(starts)),function(j)
        optim(starts[j,],function(b)-separate_margin_loglik(b,likelihood_cache),
          method="BFGS",hessian=TRUE,
          control=list(maxit=2000,reltol=1e-10)))
    })["elapsed"]
    values <- vapply(fits,`[[`,numeric(1),"value")
    best <- fits[[which.min(values)]]
    converged_pars <- do.call(rbind,lapply(fits[vapply(fits,
      function(f)f$convergence==0L,logical(1))],`[[`,"par"))
    start_parameter_spread <- if(is.null(dim(converged_pars)) ||
      nrow(converged_pars)<2L) Inf else
        max(abs(sweep(converged_pars,2L,best$par,"-")))
    starts_stable <- is.finite(start_parameter_spread) &&
      start_parameter_spread<1e-4
    info <- (best$hessian+t(best$hessian))/2
    eig <- eigen(info,symmetric=TRUE,only.values=TRUE)$values
    inferential <- best$convergence==0L && starts_stable &&
      all(is.finite(eig)) && all(eig>0)
    se <- if(inferential) sqrt(diag(solve(info))) else rep(NA_real_,3L)
    ci <- exp(best$par[2]+qnorm(c(.025,.975))*se[2])
    separate_N1_31_optimizer_objects[[i]] <<- list(N_Z1=N_Z1,
      starts=starts,fits=fits,best=best,information=info,
      start_parameter_spread=start_parameter_spread,starts_stable=starts_stable)
    data.frame(N_Z1=N_Z1,N_Z0=N_age-N_Z1,N_Z1=N_Z1,
      compatible_joint_margins=nrow(Nx_candidates),
      beta0=best$par[1],beta_Z=best$par[2],beta_A=best$par[3],
      SE_beta0=se[1],SE_beta_Z=se[2],SE_beta_A=se[3],OR=exp(best$par[2]),
      OR_CI_low=ci[1],OR_CI_high=ci[2],logLik= -best$value,
      logMeanLik= -best$value-log(nrow(Nx_candidates)),
      runtime_seconds=as.numeric(fit_time),
      convergence=best$convergence,information_min_eigenvalue=min(eig),
      starts_converged=sum(vapply(fits,function(f)f$convergence==0L,logical(1))),
      start_parameter_spread=start_parameter_spread,starts_stable=starts_stable,
      inference_valid=inferential)
  })
  separate_N1_31_results <- do.call(rbind,separate_N1_31_fits)
  valid_separate <- separate_N1_31_results$inference_valid
  if(any(valid_separate)) stopifnot(
    max(abs(separate_N1_31_results$OR[valid_separate]-
      exp(separate_N1_31_results$beta_Z[valid_separate])))<1e-10,
    max(abs(separate_N1_31_results$OR_CI_low[valid_separate]-
      exp(separate_N1_31_results$beta_Z[valid_separate]-
        qnorm(.975)*separate_N1_31_results$SE_beta_Z[valid_separate])))<1e-8,
    max(abs(separate_N1_31_results$OR_CI_high[valid_separate]-
      exp(separate_N1_31_results$beta_Z[valid_separate]+
        qnorm(.975)*separate_N1_31_results$SE_beta_Z[valid_separate])))<1e-8)
  cat("\nExact separate-margin likelihood, N1=n1=31; equal contribution per compatible N_ZA margin.\n")
  print(separate_N1_31_candidate_counts)
  print(separate_N1_31_results,digits=10,row.names=FALSE)
}

# N1=89 incomplete-margin eMLE. Draw the population margin and case allocation
# jointly, rejecting the entire pair when it is inadmissible. This preserves
# the equal contribution of each non-NaN compatible margin; the package's
# fixed-margin replacement sampler is not used for this outer-margin target.
# Empty profiles are admissible. The caller supplies the validated boundary
# evaluator, which removes empty profiles before evaluating unchanged lt().
make_n1_89_proposal <- function(mean_Nx,beta_Z,beta_A,N1=89L) {
  z <- x_joint[,1]; a <- x_joint[,2]
  beta0 <- uniroot(function(b0)
    sum(mean_Nx*plogis(b0+beta_Z*z+beta_A*a))-N1,
    interval=c(-40,20),tol=1e-12)$root
  list(param=c(beta0=beta0,beta_Z=beta_Z,beta_A=beta_A),
       p1.j=plogis(beta0+beta_Z*z+beta_A*a),
       expected_cases=sum(mean_Nx*plogis(beta0+beta_Z*z+beta_A*a)))
}

run_n1_89_incomplete_is <- function(margin_draw,margin_count,mean_Nx,
                                    proposal_slopes,init,s,seed,
                                    batch_size=20000L,max_attempts=5000000L,fit_function) {
  .paper2_started <- proc.time()["elapsed"]
  on.exit(paper2_record_time("eMLEb",89L,if(identical(margin_draw,draw_age_only_margins)) NA_real_ else round(sum(mean_Nx[c(2,4,6)])),.paper2_started,if(identical(margin_draw,draw_age_only_margins)) "age_only" else "separate",seed),add=TRUE)

  stopifnot(is.function(margin_draw),is.finite(margin_count),margin_count>0,
    length(mean_Nx)==6L,all(mean_Nx>0),length(proposal_slopes)==2L,
    length(init)==3L,s>=2L,seed>=0L)
  prop <- make_n1_89_proposal(mean_Nx,proposal_slopes[1],proposal_slopes[2])
  p1.j <- prop$p1.j
  stopifnot(all(is.finite(p1.j)),all(p1.j>0 & p1.j<1),
    abs(prop$expected_cases-89)<1e-8)
  perm <- c(2L,3L,4L,5L,6L,1L)
  inv_perm <- order(perm)
  # The caller has already initialised the master RNG stream.
  # The seed argument is retained for provenance only; do not reseed here.
  accepted_Nx <- matrix(integer(),nrow=0L,ncol=6L)
  accepted_N1x <- matrix(integer(),nrow=0L,ncol=6L)
  accepted_logq <- numeric()
  attempts <- zero_profile_rejected <- allocation_rejected <- allocation_accepted <- 0L
  while(nrow(accepted_N1x)<s && attempts<max_attempts) {
    n_batch <- min(batch_size,max_attempts-attempts,
                   max(1000L,2L*(s-nrow(accepted_N1x))))
    Nx <- margin_draw(n_batch)
    if(!is.matrix(Nx) || !identical(dim(Nx),c(as.integer(n_batch),6L)) ||
       any(!is.finite(Nx)) || any(Nx<0) || any(Nx!=floor(Nx)) ||
       any(rowSums(Nx)!=N_age) || any(Nx<matrix(rowSums(nyx_live),n_batch,6L,byrow=TRUE)))
      stop("Margin proposal returned invalid or sample-incompatible tables.")
    attempts <- attempts+n_batch
    keep_profile <- rep(TRUE,nrow(Nx))
    zero_profile_rejected <- zero_profile_rejected+sum(!keep_profile)
    if(!any(keep_profile)) next
    Nx <- Nx[keep_profile,,drop=FALSE]
    Nx_run <- Nx[,perm,drop=FALSE]
    n <- nrow(Nx_run)
    N1_run <- matrix(0L,nrow=n,ncol=6L)
    logq <- numeric(n)
    for(j in 1:5) {
      N1_run[,j] <- rbinom(n,size=Nx_run[,j],prob=p1.j[perm[j]])
      logq <- logq+dbinom(N1_run[,j],size=Nx_run[,j],
                          prob=p1.j[perm[j]],log=TRUE)
    }
    N1_run[,6L] <- 89L-rowSums(N1_run[,1:5,drop=FALSE])
    N1 <- N1_run[,inv_perm,drop=FALSE]
    controls <- Nx-N1
    ok <- rowSums(N1)==89L &
      apply(N1>=matrix(nyx_live[,2L],n,6L,byrow=TRUE),1,all) &
      apply(controls>=matrix(nyx_live[,1L],n,6L,byrow=TRUE),1,all) &
      apply(N1<=Nx,1,all)
    allocation_rejected <- allocation_rejected+sum(!ok)
    allocation_accepted <- allocation_accepted+sum(ok)
    if(any(ok)) {
      take <- which(ok)[seq_len(min(sum(ok),s-nrow(accepted_N1x)))]
      accepted_Nx <- rbind(accepted_Nx,Nx[take,,drop=FALSE])
      accepted_N1x <- rbind(accepted_N1x,N1[take,,drop=FALSE])
      # q_X is constant on the proposed margin support and cancels when the
      # inverse joint proposal weights are normalised.
      accepted_logq <- c(accepted_logq,logq[take])
    }
  }
  n_accepted <- nrow(accepted_N1x)
  if(n_accepted==0L)
    stop(sprintf("N1=89 incomplete-margin sampler reached max_attempts=%d without a valid draw.",
                 max_attempts))
  sampling_complete <- n_accepted>=s
  stopifnot(all(accepted_Nx>=0L),all(rowSums(accepted_Nx)==N_age),
    all(rowSums(accepted_N1x)==89L),
    all(accepted_N1x>=matrix(nyx_live[,2L],n_accepted,6L,byrow=TRUE)),
    all(accepted_Nx-accepted_N1x>=matrix(nyx_live[,1L],n_accepted,6L,byrow=TRUE)))
  log_invq <- -accepted_logq
  scaled <- exp(log_invq-max(log_invq))
  weights <- scaled/sum(scaled)
  if(any(!is.finite(weights)) || any(weights<=0))
    stop("Normalised inverse-proposal weights are invalid.")
  fit_attempts <- list()
  starts <- rbind(init,c(-6,3,0),c(-7,4,-.2))
  for(i in seq_len(nrow(starts))) {
    z <- tryCatch(fit_function(param=as.numeric(starts[i,]),x=x_joint,
      Ny=c(N_age-89L,89L),Nx=accepted_Nx,nyx=nyx_live,
      Nt1x=accepted_N1x,wt=weights),error=function(e)e)
    fit_attempts[[i]] <- z
    if(!inherits(z,"error") && isTRUE(z$diagnostics$converged) &&
       isTRUE(z$diagnostics$inference_valid)) break
  }
  good <- which(vapply(fit_attempts,function(z)
    !inherits(z,"error") && isTRUE(z$diagnostics$converged) &&
      isTRUE(z$diagnostics$inference_valid),logical(1)))
  if(length(good)) fit <- fit_attempts[[good[1L]]]
  else fit <- fit_attempts[[length(fit_attempts)]]
  fit_start_index <- if(length(good)) good[1L] else length(fit_attempts)
  # Include all generated candidates in the rate denominator, including
  # accepted candidates beyond the requested retained sample size.
  rejection_rate <- (zero_profile_rejected+allocation_rejected)/attempts
  ess <- 1/sum(weights^2)
  if(inherits(fit,"error")) return(list(Nx=accepted_Nx,N1x=accepted_N1x,weights=weights,ok=FALSE,seed=seed,s=s,
    requested_s=s,sampling_complete=sampling_complete,
    error=conditionMessage(fit),attempts=attempts,accepted=n_accepted,
    allocation_accepted=allocation_accepted,
    zero_profile_rejected=zero_profile_rejected,
    allocation_rejected=allocation_rejected,rejection_rate=rejection_rate,
    log_proposal_mass_range=range(accepted_logq-log(margin_count)),
    weight_min=min(weights),weight_max=max(weights),
    top5_weight_share=sum(sort(weights,decreasing=TRUE)[seq_len(min(5L,n_accepted))]),
    ESS=ess,ESS_fraction=ess/n_accepted,proposal=prop))
  list(Nx=accepted_Nx,N1x=accepted_N1x,weights=weights,fit=fit,ok=TRUE,seed=seed,s=s,requested_s=s,sampling_complete=sampling_complete,
    attempts=attempts,accepted=n_accepted,
    allocation_accepted=allocation_accepted,
    zero_profile_rejected=zero_profile_rejected,
    allocation_rejected=allocation_rejected,rejection_rate=rejection_rate,
    proposal=prop,margin_count=margin_count,
    log_proposal_mass_range=range(accepted_logq-log(margin_count)),
    weight_min=min(weights),weight_max=max(weights),
    top5_weight_share=sum(sort(weights,decreasing=TRUE)[seq_len(min(5L,n_accepted))]),
    ESS=ess,ESS_fraction=ess/n_accepted,
    unique_margins=nrow(unique(as.data.frame(accepted_Nx))),
    unique_case_allocations=nrow(unique(as.data.frame(accepted_N1x))),
    estimate=fit$estimate,SE=fit$SE,CI=fit$confint,
    OR=exp(fit$estimate[2L]),OR_CI=exp(fit$confint[2L,]),
    logLik=fit$logLik,
    logLik_scale="log(mean(table likelihood times normalised weight)); includes 1/s",
    convergence=fit$diagnostics$code,iterations=fit$diagnostics$iterations,
    gradient_max=max(abs(fit$diagnostics$gradient)),
    information_eigenvalues=fit$diagnostics$information_eigenvalues,
    inference_valid=fit$diagnostics$inference_valid,
    fit_start=starts[fit_start_index,],proposal_param=prop$param,
    proposal_probabilities=p1.j,
    allocation_checks=TRUE)
}

zika_age_fixedN1_loglik <- function(beta) {
  if(N1_age!=sum(case_az))
    stop("This existing evaluator requires census cases (N1=n1); N1>n1 needs additional case allocations.")
  stopifnot(length(beta)==3L)
  b0 <- beta[1]; bz <- beta[2]; ba <- beta[3]
  ans <- lgamma(N_age+1) - logchoose0(N0_age,sum(ctrl_az))
  for(a in 1:3) {
    lo <- case_az[a,2] + ctrl_az[a,2]
    hi <- NAge[a] - case_az[a,1] - ctrl_az[a,1]
    m <- lo:hi
    p0 <- plogis(b0 + ba*a)
    p1 <- plogis(b0 + bz + ba*a)
    v <- log_h(NAge[a]-m,case_az[a,1],ctrl_az[a,1],p0,N_age) +
      log_h(m,case_az[a,2],ctrl_az[a,2],p1,N_age)
    ans <- ans + logsumexp(v)
  }
  ans
}

{
starts <- rbind(c(-6,2,.1),c(-7,4,.2),c(-5,1,-.2),c(-6,0,0),c(-8,6,0),c(-3,1,-1))
paper2_age_started <- proc.time()["elapsed"]
fits_age <- lapply(seq_len(nrow(starts)),function(i)
  optim(starts[i,],function(b)-zika_age_fixedN1_loglik(b),method="Nelder-Mead",
    control=list(maxit=5000,reltol=1e-12)))
best <- fits_age[[which.min(vapply(fits_age,function(x)x$value,numeric(1)))]]
beta_age <- best$par
ll_age <- -best$value
age_start_diagnostics <- data.frame(start=seq_len(nrow(starts)),
  initial_beta0=starts[,1],initial_beta_Z=starts[,2],initial_beta_A=starts[,3],
  convergence=vapply(fits_age,`[[`,numeric(1),"convergence"),
  iterations=vapply(fits_age,function(x)unname(x$counts["function"]),numeric(1)),
  logLik=vapply(fits_age,function(x)-x$value,numeric(1)),
  stringsAsFactors=FALSE)
stopifnot(best$convergence==0L,all(is.finite(beta_age)),is.finite(ll_age),
  all(is.finite(age_start_diagnostics$logLik)))
}

# Numerical Hessian of the exact log-likelihood (central differences).
hessian_fd <- function(f,x,h=5e-4) {
  p <- length(x); H <- matrix(0,p,p); f0 <- f(x)
  for(i in seq_len(p)) {
    ei <- rep(0,p); ei[i] <- h
    H[i,i] <- (f(x+ei)-2*f0+f(x-ei))/h^2
    if(i<p) for(j in (i+1):p) {
      ej <- rep(0,p); ej[j] <- h
      H[i,j] <- H[j,i] <-
        (f(x+ei+ej)-f(x+ei-ej)-f(x-ei+ej)+f(x-ei-ej))/(4*h^2)
    }
  }
  H
}

{
H_age <- hessian_fd(zika_age_fixedN1_loglik,beta_age,h=5e-4)
I_age <- -H_age
eig_age <- eigen(I_age,symmetric=TRUE,only.values=TRUE)$values
stopifnot(all(eig_age>0))
V_age <- solve(I_age)
se_age <- sqrt(diag(V_age))
converged_age_pars <- do.call(rbind,lapply(fits_age[vapply(fits_age,
  function(f)f$convergence==0L,logical(1))],`[[`,"par"))
age_start_parameter_spread <- if(is.null(dim(converged_age_pars)) ||
  nrow(converged_age_pars)<2L) Inf else
    max(abs(sweep(converged_age_pars,2L,beta_age,"-")))
age_starts_stable <- is.finite(age_start_parameter_spread) &&
  age_start_parameter_spread<1e-4
age_inference_valid <- best$convergence==0L && all(eig_age>0) && age_starts_stable
if(!age_inference_valid)
  stop("The age-only fit failed convergence, positive-information, or multi-start stability checks.")
wald_betaZ <- beta_age[2] + qnorm(c(.025,.975))*se_age[2]
OR_age <- exp(beta_age[2])
OR_age_CI <- exp(wald_betaZ)
age_likelihood_results <- data.frame(N=N_age,N1=N1_age,N0=N0_age,
  beta0=beta_age[1],beta_Z=beta_age[2],beta_A=beta_age[3],
  SE_beta0=se_age[1],SE_beta_Z=se_age[2],SE_beta_A=se_age[3],
  OR=OR_age,OR_CI_low=OR_age_CI[1],OR_CI_high=OR_age_CI[2],
  logLik=ll_age,convergence=best$convergence,
  iterations=unname(best$counts["function"]),
  starts_converged=sum(age_start_diagnostics$convergence==0L),
  start_parameter_spread=age_start_parameter_spread,
  starts_stable=age_starts_stable,
  information_min_eigenvalue=min(eig_age),inference_valid=age_inference_valid)
stopifnot(all(is.finite(unlist(age_likelihood_results[1,
  c("beta0","beta_Z","beta_A","SE_beta0","SE_beta_Z","SE_beta_A",
    "OR","OR_CI_low","OR_CI_high","logLik")]))) &&
  all(age_likelihood_results[1,c("SE_beta0","SE_beta_Z","SE_beta_A")]>=0) &&
  abs(age_likelihood_results$OR-exp(age_likelihood_results$beta_Z))<1e-10 &&
  max(abs(c(age_likelihood_results$OR_CI_low,age_likelihood_results$OR_CI_high)-
    exp(age_likelihood_results$beta_Z+qnorm(c(.025,.975))*
      age_likelihood_results$SE_beta_Z)))<1e-8 &&
  age_likelihood_results$information_min_eigenvalue>0)

cat("\nMA fit: exact incomplete-table likelihood\n")
print(c(intercept=beta_age[1],beta_Z=beta_age[2],beta_A=beta_age[3],
  OR_Zika=OR_age,logLik=ll_age,SE_beta_Z=se_age[2],
  OR_CI_low=OR_age_CI[1],OR_CI_high=OR_age_CI[2]))
print(eig_age)
cat("Age-only likelihood fit by starting value:\n")
print(age_start_diagnostics,digits=8,row.names=FALSE)


}

paper2_record_time("Factorised finite sum",31L,NA_integer_,paper2_age_started,"age_only")
# 4.1 Existing IPW and survey calibration comparisons.
{
# -------------------------------------------------------------------------
# Survey/IPW and calibration under both explicit population-case totals
# -------------------------------------------------------------------------
if(!requireNamespace("survey",quietly=TRUE))
  stop("Package 'survey' is required for the survey/calibration block.")
stopifnot(sum(d_live$case==1L & d_live$zika_positive==1L)==13L,
          sum(d_live$case==0L & d_live$zika_positive==1L)==0L)

run_survey_scenario <- function(scenario) {
  N1_now <- unname(N1_scenarios[scenario])
  N0_now <- N_age-N1_now
  ds <- d_live
  ds$age_factor <- factor(ds$age_score,levels=c(1,2,3),
                          labels=c("<25","25-34",">=35"))
  ds$yf <- factor(ds$case,levels=c(0,1))
  ds$survey_w <- ifelse(ds$case==1L,N1_now/n1_live,N0_now/n0_live)
  design0 <- survey::svydesign(id=~1,strata=~yf,weights=~survey_w,data=ds)
  pop_A <- c("(Intercept)"=N_age,"age_factor25-34"=NAge[2],
             "age_factor>=35"=NAge[3])
  pop_AY <- c("(Intercept)"=N_age,"age_factor25-34"=NAge[2],
              "age_factor>=35"=NAge[3],"yf1"=N1_now)
  design_A <- survey::calibrate(design0,formula=~age_factor,
                                population=pop_A,bounds=c(1e-4,Inf))
  design_AY <- survey::calibrate(design0,formula=~age_factor+yf,
                                 population=pop_AY,bounds=c(1e-4,Inf))
  designs <- list(Survey=design0,`Cal(A)`=design_A,`Cal(A,Y)`=design_AY)
  weighted_totals <- function(design) {
    w <- as.numeric(stats::weights(design))
    v <- design$variables
    data.frame(N0=sum(w[v$case==0L]),N1=sum(w[v$case==1L]),
      age_lt25=sum(w[v$age_factor=="<25"]),
      age_25_34=sum(w[v$age_factor=="25-34"]),
      age_ge35=sum(w[v$age_factor==">=35"]))
  }
  checks <- do.call(rbind,lapply(designs,weighted_totals))
  rownames(checks) <- names(designs)
  stopifnot(max(abs(unlist(checks["Survey",c("N0","N1")])-c(N0_now,N1_now)))<1e-8,
    max(abs(unlist(checks["Cal(A)",c("age_lt25","age_25_34","age_ge35")])-NAge))<1e-8,
    max(abs(unlist(checks["Cal(A,Y)",])-c(N0_now,N1_now,NAge)))<1e-8,
    all(vapply(designs,function(des)all(is.finite(stats::weights(des))) &&
      all(stats::weights(des)>0),logical(1))))
  weight_checks <- do.call(rbind,lapply(names(designs),function(m) {
    w <- as.numeric(stats::weights(designs[[m]]))
    data.frame(N1=N1_now,method=m,min_weight=min(w),max_weight=max(w),
      all_finite=all(is.finite(w)),all_positive=all(w>0),
      Kish_ESS=sum(w)^2/sum(w^2))
  }))
  fit_objects <- list()
  fit_one <- function(formula,design,model,method) {
  .paper2_started <- proc.time()["elapsed"]
  on.exit(paper2_record_time(paste(model,method,sep=": "),N1_now,NA_integer_,.paper2_started,"survey"),add=TRUE)

    warns <- character()
    result <- tryCatch(withCallingHandlers({
      fit <- survey::svyglm(formula,design=design,family=quasibinomial())
      fit_objects[[paste(model,method,sep="_")]] <<- fit
      b <- unname(stats::coef(fit)["zika_positive"])
      se <- sqrt(stats::vcov(fit)["zika_positive","zika_positive"])
      ci <- stats::confint(fit)["zika_positive",]
      co <- stats::coef(fit)
      data.frame(model=model,method=method,N1=N1_now,N0=N0_now,
        beta_0=NA_real_,beta_Z=NA_real_,beta_A=NA_real_,SE_beta_Z=NA_real_,
        OR=NA_real_,OR_CI_low=NA_real_,OR_CI_high=NA_real_,
        solver_beta_0=unname(co["(Intercept)"]),solver_beta_Z=b,
        solver_beta_A=if("age_score"%in%names(co))unname(co["age_score"]) else NA_real_,
        solver_SE_beta_Z=se,solver_OR=exp(b),solver_OR_CI_low=exp(ci[1]),
        solver_OR_CI_high=exp(ci[2]),iterations=fit$iter,
        converged=isTRUE(fit$converged),separation=TRUE,inference_valid=FALSE,
        interpretation="Diagnostic solver output only: complete separation prevents a finite inferential estimate.",
        warnings="",stringsAsFactors=FALSE)
    },warning=function(w) {
      warns <<- c(warns,conditionMessage(w))
    }),error=function(e)e)
    if(inherits(result,"error"))
      return(data.frame(model=model,method=method,N1=N1_now,N0=N0_now,
        beta_0=NA_real_,beta_Z=NA_real_,beta_A=NA_real_,SE_beta_Z=NA_real_,
        OR=NA_real_,OR_CI_low=NA_real_,OR_CI_high=NA_real_,
        solver_beta_0=NA_real_,solver_beta_Z=NA_real_,solver_beta_A=NA_real_,
        solver_SE_beta_Z=NA_real_,solver_OR=NA_real_,solver_OR_CI_low=NA_real_,
        solver_OR_CI_high=NA_real_,iterations=NA_real_,converged=FALSE,
        separation=TRUE,inference_valid=FALSE,
        interpretation=paste("Diagnostic fit unavailable:",conditionMessage(result)),
        warnings=paste(unique(warns),collapse=" | "),stringsAsFactors=FALSE))
    result$warnings <- paste(unique(warns),collapse=" | ")
    result
  }
  results <- do.call(rbind,list(
    fit_one(case~zika_positive,design0,"M0","IPW/Survey"),
    fit_one(case~zika_positive,design_A,"M0","Cal(A)"),
    fit_one(case~zika_positive,design_AY,"M0","Cal(A,Y)"),
    fit_one(case~zika_positive+age_score,design0,"MA","IPW/Survey"),
    fit_one(case~zika_positive+age_score,design_A,"MA","Cal(A)"),
    fit_one(case~zika_positive+age_score,design_AY,"MA","Cal(A,Y)")
  ))
  results$N1_scenario <- scenario
  results$sample_n <- nrow(ds)
  checks$N1_scenario <- scenario
  checks$N1 <- N1_now
  list(results=results,checks=checks,weight_checks=weight_checks,
       fitted_models=fit_objects,designs=designs)
}

survey_by_scenario <- setNames(lapply(names(N1_scenarios),run_survey_scenario),
                               names(N1_scenarios))
survey_results <- do.call(rbind,lapply(survey_by_scenario,`[[`,"results"))
calibration_checks <- do.call(rbind,lapply(survey_by_scenario,`[[`,"checks"))
survey_weight_checks <- do.call(rbind,lapply(survey_by_scenario,`[[`,"weight_checks"))
stopifnot(all(survey_results$separation),all(!survey_results$inference_valid),
  all(is.na(survey_results$beta_Z)),all(is.na(survey_results$OR)),
  all(is.na(survey_results$OR_CI_low)),all(is.na(survey_results$OR_CI_high)))
cat("\nIPW/survey and calibration balance checks for both N1 assumptions\n")
print(calibration_checks,digits=10)
print(survey_weight_checks,digits=8,row.names=FALSE)
cat("\nIPW/survey and calibration estimates; intervals do not resolve separation.\n")
print(survey_results,digits=10,row.names=FALSE)

# Final comparison tables are generated once in Section 6 below.
}

# Local run command (from any working directory):
# Public entry point: Rscript --vanilla paper2.R --mode=full --sinasc2016=<existing-ZIP>

# 5. Checkpoint the completed joint methods and N1=31 true likelihoods.
if(paper2_complete) {
  result_names<-ls(envir=.GlobalEnv)
  result_names<-result_names[grepl("^(n1_|emle_|direct_|separate_|age_|survey_)|results$|diagnostics$|checks$|^joint_margins$|^N1_scenarios$|^NAge$|^nyx_live$|^d_live$",result_names)]
  result_objects<-mget(result_names,envir=.GlobalEnv)
  result_objects<-result_objects[!vapply(result_objects,is.function,logical(1))]
  timing<-do.call(rbind,paper2_timing_rows)
  for(nm in c("n1_89_joint_method_results","n1_31_joint_method_results")) {
    z<-get(nm);zz<-z[is.finite(z$elapsed_seconds),c("method","N1","N_Z1","seed","elapsed_seconds"),drop=FALSE]
    if(nrow(zz))timing<-rbind(timing,data.frame(setting="joint",zz))
  }
  saveRDS(list(objects=result_objects,timing=timing,
    total_elapsed_seconds=unname(proc.time()["elapsed"]-paper2_execution_started),
    master_seed=master_seed,mc_tables=mc_tables,sessionInfo=sessionInfo(),input_file=sinasc_file,
    annex_file=paper2_annex_pdf,annex_md5=unname(tools::md5sum(paper2_annex_pdf))),
    file.path(paper2_output_dir,"paper2_results.rds"))
  options(error=paper2_previous_error_option)
  if(sink.number()>0L)sink()
}

# 6. Scenario calculations, validation and final output tables.
# Final scenario implementation: true likelihood and eMLEb for all information settings.
# Rscript paper2.R --true-extension validates bounded examples and then runs
# the extension only, loading the completed data/results without a SINASC import.
paper2_true_extension <- function(file,reference=NULL,output_dir=NULL) {
  root <- dirname(normalizePath(file,winslash="/",mustWork=TRUE))
  pkgload::load_all(file.path(root,"popind"),quiet=TRUE)
  out <- file.path(root,"results",paste0("paper2_true_extension_",format(Sys.time(),"%Y%m%d_%H%M%S")))
  resume <- "--true-extension-resume" %in% commandArgs(trailingOnly=TRUE)
  if(resume) {
    requested <- grep("^--resume-dir=",commandArgs(trailingOnly=TRUE),value=TRUE)
    if(length(requested)>1L) stop("Supply only one --resume-dir")
    if(length(requested)) output_dir <- sub("^--resume-dir=","",requested)
    if(!is.null(output_dir)) out <- normalizePath(output_dir,winslash="/",mustWork=TRUE) else {
      paths <- c(Sys.glob(file.path(root,"results","paper2_complete_*","extension_results.rds")),
                 Sys.glob(file.path(root,"results","paper2_true_extension_*","extension_results.rds")))
      if(!length(paths)) stop("No scenario checkpoint exists")
      out <- dirname(paths[which.max(file.info(paths)$mtime)])
    }
    checkpoint <- file.path(out,"extension_results.rds")
    if(!file.exists(checkpoint)) stop("No scenario checkpoint exists: ",checkpoint)
    ck <- readRDS(checkpoint)
    if(is.null(reference)) reference <- ck$reference
    if(!identical(normalizePath(reference,winslash="/",mustWork=TRUE),
                  normalizePath(ck$reference,winslash="/",mustWork=TRUE)))
      stop("Checkpoint reference does not match the requested run")
  } else if(!is.null(output_dir)) out<-output_dir else dir.create(out,recursive=TRUE)
  if(is.null(reference)) reference <- file.path(root,"results","paper2_complete_20261104_071121","paper2_results.rds")
  if(!file.exists(reference)) stop("Completed reference bundle is required: ",reference)
  old <- readRDS(reference)
  n <- old$objects$nyx_live; NAge <- old$objects$NAge; N <- sum(NAge)
  x <- cbind(Z=rep(0:1,3),A=rep(1:3,each=2))
  if(resume) {
    stopifnot(identical(ck$settings$NAge,NAge),identical(ck$settings$nyx,n),
      identical(ck$settings$x,x),identical(ck$settings$mc_tables,old$mc_tables),
      identical(ck$settings$RNGkind,RNGkind()),N==9592,
      all(NAge==c(4771,3691,1130)),all(colSums(n)==c(62,31)),
      old$master_seed==20261026L,old$mc_tables==5000L)
    cat("Verified checkpoint: ",checkpoint,"\nReference run: ",reference,"\n",sep="")
  }
  sink(file.path(out,if(resume)"console_resume.txt" else "scenario_console.txt"),append=resume,split=TRUE)
  on.exit(sink(),add=TRUE)
  total_start <- proc.time()["elapsed"]
  results <- list(); fits <- list(); validation <- list()
  if(resume) {
    fits <- ck$fits; validation <- ck$validation
    results <- setNames(lapply(seq_len(nrow(ck$results)),function(i)ck$results[i,,drop=FALSE]),
      vapply(seq_len(nrow(ck$results)),function(i)paste(ck$results$setting[i],
        ck$results$N1[i],ck$results$N_Z1[i],ck$results$method[i],sep="_"),character(1)))
    total_start <- total_start-ck$elapsed
  }
  lse <- function(v) { a<-max(v); if(!is.finite(a)) return(a); a+log(sum(exp(v-a))) }
  logadd <- function(a,b) { m<-pmax(a,b); z<-m+log(exp(a-m)+exp(b-m)); z[!is.finite(m)] <- -Inf; z }
  convlog <- function(a,b,R) vapply(0:R,function(r) {
    k<-0:r; lse(a[k+1]+b[r-k+1]) },numeric(1))
  xlog <- function(v,N) { z<-numeric(length(v)); ok<-v>0; z[ok]<-v[ok]*log(v[ok]/N); z }
  const <- function(N,Ny,n) lgamma(N+1)-lchoose(Ny[1],sum(n[,1]))-lchoose(Ny[2],sum(n[,2]))
  # Estimation methods: full lt contributions through finite polynomial coefficients.
  joint_ll <- function(beta,Nx,Ny,n,x) {
    R<-Ny[2]-sum(n[,2]); M<-Nx-rowSums(n); eta<-c(cbind(1,x)%*%beta)
    logp<- -pmax(-eta,0)-log1p(exp(-abs(eta)))
    logq<- -pmax(eta,0)-log1p(exp(-abs(eta)))
    v<-c(0,rep(-Inf,R))
    for(j in seq_along(Nx)) {
      r<-0:R; a<-rep(-Inf,R+1); ok<-r<=M[j]
      a[ok]<-lchoose(M[j],r[ok])+r[ok]*logp[j]+(M[j]-r[ok])*logq[j]
      v<-convlog(v,a,R)
    }
    const(sum(Ny),Ny,n)+sum(xlog(Nx,sum(Ny))-lgamma(M+1)-
      lgamma(n[,1]+1)-lgamma(n[,2]+1)+n[,2]*logp+n[,1]*logq)+v[R+1]
  }
  # Existing empty-profile convention: an empty profile contributes one.
  # Reduce zero profiles before calling unchanged lt(), including derivatives.
  table_lt <- function(beta,Nx,N1,Ny,n,x,deriv=FALSE) {
    keep<-Nx>0
    popind::lt(beta,x[keep,,drop=FALSE],Ny,Nx[keep],n[keep,,drop=FALSE],N1[keep],deriv=deriv)
  }
  compositions <- function(R,J) {
    if(J==1L) return(matrix(R,ncol=1))
    do.call(rbind,lapply(0:R,function(k)cbind(k,compositions(R-k,J-1L))))
  }
  margins <- function(ages,n,N_Z1=NULL) {
    lo<-n[seq(2,nrow(n),2),1]+n[seq(2,nrow(n),2),2]
    hi<-ages-rowSums(n)[seq(1,nrow(n),2)]
    if(is.null(N_Z1)) {
      if(prod(hi-lo+1)>10000)stop("Explicit grid is restricted to bounded validation examples")
      grid<-as.matrix(expand.grid(lapply(seq_along(lo),function(a)seq.int(lo[a],hi[a]))))
    } else {
      # Existing separate-margin enumeration: determine the final age cell by subtraction.
      pieces<-lapply(seq.int(max(lo[1],N_Z1-hi[2]-hi[3]),min(hi[1],N_Z1-lo[2]-lo[3])),function(m1) {
        lower<-max(lo[2],N_Z1-m1-hi[3]);upper<-min(hi[2],N_Z1-m1-lo[3])
        if(lower>upper)return(NULL)
        m2<-seq.int(lower,upper);cbind(m1,m2,N_Z1-m1-m2)
      })
      grid<-do.call(rbind,Filter(Negate(is.null),pieces))
    }
    Nx<-matrix(0,nrow(grid),2*length(ages)); Nx[,seq(2,ncol(Nx),2)]<-grid
    Nx[,seq(1,ncol(Nx),2)]<-matrix(ages,nrow(grid),length(ages),byrow=TRUE)-grid
    Nx
  }
  explicit <- function(beta,Nxs,Ny,n,x) {
    extra<-compositions(Ny[2]-sum(n[,2]),nrow(n)); logs<-numeric()
    for(i in seq_len(nrow(Nxs))) for(k in seq_len(nrow(extra))) {
      N1<-n[,2]+extra[k,]; Nx<-Nxs[i,]
      if(all(Nx-N1>=n[,1])) logs<-c(logs,table_lt(beta,Nx,N1,Ny,n,x)$fn)
    }
    list(loglik=lse(logs),tables=length(logs))
  }
  # Cache age-specific profile sizes and factorial terms, independent of beta.
  cache_age <- function(ages,n,R,N_Z1=NULL) lapply(seq_along(ages),function(a) {
    ix<-c(2*a-1,2*a); lo<-sum(n[ix[2],]); hi<-ages[a]-sum(n[ix[1],])
    if(!is.null(N_Z1)) hi<-min(hi,N_Z1)
    m<-lo:hi; Nx<-cbind(ages[a]-m,m); M<-sweep(Nx,2,rowSums(n[ix,,drop=FALSE]),"-")
    B<-lapply(1:2,function(j)sapply(0:R,function(r)lchoose(M[,j],r)))
    fixed<-rowSums(matrix(xlog(as.vector(Nx),sum(ages)),nrow(Nx),2)-lgamma(M+1))-
      sum(lgamma(n[ix,1]+1)+lgamma(n[ix,2]+1))
    list(m=m,Nx=Nx,M=M,B=B,fixed=fixed,ix=ix)
  })
  local_logs <- function(beta,ca,n,x,R) {
    eta<-c(cbind(1,x)%*%beta); logq<- -pmax(eta,0)-log1p(exp(-abs(eta)))
    logp<-eta+logq
    lapply(ca,function(ca) {
      ix<-ca$ix; A<-matrix(-Inf,length(ca$m),R+1)
      pref<-ca$fixed+as.vector(ca$Nx%*%logq[ix])+sum(n[ix,2]*eta[ix])
      for(r in 0:R) {
        v<-rep(-Inf,length(ca$m))
        for(k in 0:r) v<-logadd(v,ca$B[[1]][,r-k+1]+ca$B[[2]][,k+1]+(r-k)*eta[ix[1]]+k*eta[ix[2]])
        A[,r+1]<-pref+v
      }
      list(log=A,m=ca$m)
    })
  }
  # Algebraic coefficient extraction: tilt only rescales coefficients.
  coeff <- function(arr,R,N_Z1=NULL) {
    if(is.null(N_Z1)) {
      v<-c(0,rep(-Inf,R))
      for(a in arr) v<-convlog(v,apply(a$log,2,lse),R)
      return(v[R+1])
    }
    moments <- function(t,gradient=FALSE) {
      value<-0; gr<-c(-N_Z1,-R)
      for(a in arr) {
        L<-a$log+outer(a$m*t[1],(0:R)*t[2],"+"); z<-lse(L)
        w<-exp(L-z); value<-value+z
        gr<-gr+c(sum(rowSums(w)*a$m),sum(colSums(w)*(0:R)))
      }
      if(gradient) gr else value-N_Z1*t[1]-R*t[2]
    }
    tilt<-optim(c(0,0),moments,function(t)moments(t,TRUE),method="BFGS",
      control=list(reltol=1e-11,maxit=100))$par
    A<-matrix(0,N_Z1+1,R+1); A[1,1]<-1; scale<-0
    for(a in arr) {
      L<-a$log+outer(a$m*tilt[1],(0:R)*tilt[2],"+"); shift<-max(L)
      B<-matrix(0,N_Z1+1,R+1); B[a$m+1,]<-exp(L-shift)
      # Padded 2D FFT is a numerical convolution of the same finite polynomials.
      nr<-2^ceiling(log2(2*N_Z1+1)); nc<-2^ceiling(log2(2*R+1))
      aa<-bb<-matrix(0,nr,nc); aa[1:(N_Z1+1),1:(R+1)]<-A; bb[1:(N_Z1+1),1:(R+1)]<-B
      C<-Re(fft(fft(aa)*fft(bb),inverse=TRUE))/(nr*nc)
      A<-C[1:(N_Z1+1),1:(R+1),drop=FALSE]
      if(min(A)< -1e-10*max(A)) stop("Convolution numerical negativity exceeds roundoff bound")
      A[A<0]<-0; v<-max(A); if(!is.finite(v)||v<=0)stop("Coefficient scaling failed")
      A<-A/v; scale<-scale+shift+log(v)
    }
    if(A[N_Z1+1,R+1]<=0)stop("Requested coefficient lost numerical precision")
    log(A[N_Z1+1,R+1])+scale-N_Z1*tilt[1]-R*tilt[2]
  }
  age_ll <- function(beta,ca,Ny,n,x,N_Z1=NULL) {
    R<-Ny[2]-sum(n[,2]); const(sum(Ny),Ny,n)+coeff(local_logs(beta,ca,n,x,R),R,N_Z1)
  }
  save_checkpoint <- function() {
    cols<-unique(unlist(lapply(results,names)))
    tab<-if(length(results))do.call(rbind,lapply(results,function(z){for(k in setdiff(cols,names(z)))z[[k]]<-NA;z[,cols,drop=FALSE]})) else data.frame()
    saveRDS(list(results=tab,fits=fits,validation=validation,reference=reference,
      settings=list(mc_tables=old$mc_tables,RNGkind=RNGkind(),NAge=NAge,nyx=n,x=x),sessionInfo=sessionInfo(),
      elapsed=unname(proc.time()["elapsed"]-total_start)),file.path(out,"extension_results.rds"))
    write.csv(tab,file.path(out,"extension_results.csv"),row.names=FALSE)
  }
  # Validation: explicit small sums and the completed N1=31 calculations.
  cat("Bounded validation against unchanged lt(), reducing empty profiles.\n")
  ns<-matrix(c(1,1,0,1,1,0,0,0,1,0,0,0),6,2,byrow=TRUE)
  ages<-c(6,5,4); bs<-c(-2,.7,-.2); Ny<-c(11,4); ms<-margins(ages,ns)
  for(N_Z1 in list(NULL,3L,5L)) {
    mm<-if(is.null(N_Z1))ms else ms[rowSums(ms[,c(2,4,6),drop=FALSE])==N_Z1,,drop=FALSE]
    ref<-explicit(bs,mm,Ny,ns,x); ca<-cache_age(ages,ns,2,N_Z1)
    got<-age_ll(bs,ca,Ny,ns,x,N_Z1)
    stopifnot(abs(got-ref$loglik)<1e-8)
    unit_arrays<-lapply(ca,function(a) {
      L<-sapply(0:2,function(r)log(pmax(0,pmin(r,a$M[,2])-pmax(0,r-a$M[,1])+1)))
      list(log=L,m=a$m)
    })
    stopifnot(abs(exp(coeff(unit_arrays,2,N_Z1))-ref$tables)<1e-7)
    validation[[paste0("small_",if(is.null(N_Z1))"age" else N_Z1)]]<-c(ref$loglik,got,ref$tables)
  }
  for(i in c(1L,nrow(ms))) {
    ref<-explicit(bs,ms[i,,drop=FALSE],Ny,ns,x)
    got<-joint_ll(bs,ms[i,],Ny,ns,x);stopifnot(abs(got-ref$loglik)<1e-9)
  }
  validation$small_passed<-TRUE; save_checkpoint(); print(validation)
  fit_one <- function(setting,N1,N_Z1,ll,start,method="True_likelihood") {
    tm<-proc.time()["elapsed"]; key<-paste(setting,N1,if(is.null(N_Z1))"NA" else N_Z1,method,sep="_")
    previous<-results[[key]]
    if(!is.null(previous) && identical(previous$error,"")) return(invisible(previous))
    ans<-tryCatch({
      probe<-system.time(value<-ll(start))["elapsed"]
      if(!is.finite(value))stop("Initial objective is not finite")
      cat(key,": initial log likelihood",value,"; evaluation seconds",probe,"\n")
      if(probe>20) stop("Bounded evaluation exceeds 20 seconds; full fit not launched")
      starts<-rbind(start,c(-6,3,0))
      fs<-lapply(1:nrow(starts),function(i)optim(starts[i,],function(b)-ll(b),method="BFGS",
        control=list(maxit=300,reltol=1e-10)))
      best<-fs[[which.min(sapply(fs,`[[`,"value"))]]
      # Existing observed-information central-difference convention (h=5e-4).
      b<-best$par; h<-5e-4; H<-matrix(0,3,3); f0<-ll(b)
      for(i in 1:3) { ei<-rep(0,3); ei[i]<-h
        H[i,i]<-(ll(b+ei)-2*f0+ll(b-ei))/h^2
        if(i<3)for(j in (i+1):3) {ej<-rep(0,3);ej[j]<-h
          H[i,j]<-H[j,i]<-(ll(b+ei+ej)-ll(b+ei-ej)-ll(b-ei+ej)+ll(b-ei-ej))/(4*h^2)}
      }
      info<- -H; ev<-eigen(info,symmetric=TRUE)$values
      se<-if(all(ev>0))sqrt(diag(solve(info))) else rep(NA_real_,3)
      ci<-exp(b[2]+qnorm(c(.025,.975))*se[2])
      fits[[key]]<<-list(starts=starts,optimizers=fs,information=info,eigenvalues=ev)
      data.frame(setting=setting,N1=N1,N_Z1=if(is.null(N_Z1))NA else N_Z1,method=method,
        beta0=b[1],beta_Z=b[2],beta_A=b[3],SE_beta_Z=se[2],OR=exp(b[2]),
        CI_low=ci[1],CI_high=ci[2],logLik=f0,convergence=best$convergence,
        information_min=min(ev),start_spread=max(abs(fs[[1]]$par-fs[[2]]$par)),error="")
    },error=function(e)data.frame(setting=setting,N1=N1,N_Z1=if(is.null(N_Z1))NA else N_Z1,
      method=method,beta0=NA,beta_Z=NA,beta_A=NA,SE_beta_Z=NA,OR=NA,
      CI_low=NA,CI_high=NA,logLik=NA,convergence=NA,information_min=NA,start_spread=NA,error=conditionMessage(e)))
    ans$elapsed_seconds<-unname(proc.time()["elapsed"]-tm)
    results[[key]]<<-ans; save_checkpoint(); print(ans)
  }
  cat("Checking existing N1=31 true-likelihood results without refitting.\n")
  for(N_Z1 in c(111L,223L,446L,891L)) {
    ref<-old$objects$direct_joint_results; z<-ref[ref$N_Z1==N_Z1,]
    b<-unlist(z[c("beta0","beta_Z","beta_A")],use.names=FALSE)
    got<-joint_ll(b,old$objects$joint_margins[[as.character(N_Z1)]],c(N-31,31),n,x)
    stopifnot(abs(got-z$logLik)<1e-7)
    z<-old$objects$separate_N1_31_results; z<-z[z$N_Z1==N_Z1,]
    ca<-cache_age(NAge,n,0,N_Z1); b<-unlist(z[c("beta0","beta_Z","beta_A")],use.names=FALSE)
    stopifnot(abs(age_ll(b,ca,c(N-31,31),n,x,N_Z1)-z$logLik)<1e-7)
  }
  z<-old$objects$age_likelihood_results; b<-unlist(z[c("beta0","beta_Z","beta_A")],use.names=FALSE)
  stopifnot(abs(age_ll(b,cache_age(NAge,n,0),c(N-31,31),n,x)-z$logLik)<1e-7)
  validation$existing_N1_31_passed<-TRUE;save_checkpoint()
  for(N_Z1 in c(111L,223L,446L,891L)) {
    Nx<-old$objects$joint_margins[[as.character(N_Z1)]]
    z<-old$objects$direct_joint_results; z<-z[z$N_Z1==N_Z1,]
    b<-unlist(z[c("beta0","beta_Z","beta_A")],use.names=FALSE); b[1]<-b[1]+log(89/31)
    fit_one("joint",89,N_Z1,function(b)joint_ll(b,Nx,c(N-89,89),n,x),b)
  }
  for(N_Z1 in c(111L,223L,446L,891L)) {
    ca<-cache_age(NAge,n,58,N_Z1)
    key<-paste("joint",89,N_Z1,"True_likelihood",sep="_")
    b<-unlist(results[[key]][c("beta0","beta_Z","beta_A")],use.names=FALSE)
    fit_one("separate",89,N_Z1,function(b)age_ll(b,ca,c(N-89,89),n,x,N_Z1),b)
  }
  ca<-cache_age(NAge,n,58)
  fit_one("age_only",89,NULL,function(b)age_ll(b,ca,c(N-89,89),n,x),c(-5,3,0))
  # Boundary adapter: the original lt derivatives and l_hat corrected covariance,
  # evaluated after removing zero profiles separately for each table-mask group.
  fit_boundary <- function(param,x,Ny,Nx,nyx,Nt1x,wt,validate_only=FALSE) {
    s<-nrow(Nt1x); p<-length(param); masks<-apply(Nx>0,1,paste0,collapse="")
    evaluate <- function(b,corrected=FALSE) {
      f<-numeric(s); d<-matrix(0,s,p); h<-matrix(0,s,p*p)
      for(mask in unique(masks)) {
        ix<-which(masks==mask); keep<-Nx[ix[1],]>0
        z<-popind::lt(b,x[keep,,drop=FALSE],Ny,Nx[ix,keep,drop=FALSE],
          nyx[keep,,drop=FALSE],Nt1x[ix,keep,drop=FALSE],log.scale=FALSE,deriv=TRUE)
        f[ix]<-z$fn;d[ix,]<-z$dfn;h[ix,]<-z$d2fn
      }
      L<-mean(f*wt); U<-colMeans(d*wt)/L
      I<-tcrossprod(U)-matrix(colMeans((h/L)*wt),p,p)
      ans<-list(fn=log(L),score=U,info=I)
      if(corrected) { inv<-solve(I); ans$cvar<-inv+inv%*%(cov(d*wt)/(s*L^2))%*%inv }
      ans
    }
    objective<-function(b) {z<-evaluate(b); v<- -z$fn;attr(v,"gradient")<- -z$score;attr(v,"hessian")<-z$info;v}
    if(validate_only) return(evaluate(param,TRUE))
    opt<-nlm(objective,p=param); z<-evaluate(opt$estimate,TRUE)
    ev<-eigen(z$info,symmetric=TRUE)$values
    if(any(ev<=0))stop("Observed information is not positive definite")
    se<-sqrt(diag(z$cvar)); converged<-opt$code%in%c(1,2)
    ci<-cbind(lower=opt$estimate-1.96*se,upper=opt$estimate+1.96*se)
    if(!converged){se[]<-NA;ci[,]<-NA}
    list(estimate=opt$estimate,SE=se,covariance=z$cvar,confint=ci,logLik=z$fn,
      diagnostics=list(code=opt$code,converged=converged,inference_valid=converged,
        iterations=opt$iterations,gradient=opt$gradient,information_eigenvalues=ev),optimisation=opt)
  }
  # Check the adapter against the unchanged l_hat calculation on nonempty tables.
  mm<-ms[rowSums(ms==0)==0,,drop=FALSE]; chosen<-list()
  ee<-compositions(2,6)
  for(ii in seq_len(nrow(mm))) for(jj in seq_len(nrow(ee))) {
    case<-ns[,2]+ee[jj,]
    if(all(mm[ii,]-case>=ns[,1]) && length(chosen)<2)
      chosen[[length(chosen)+1]]<-list(Nx=mm[ii,],N1=case)
  }
  tx<-do.call(rbind,lapply(chosen,`[[`,"Nx")); tc<-do.call(rbind,lapply(chosen,`[[`,"N1"))
  w<-c(.3,.7)
  aa<-fit_boundary(bs,x,Ny,tx,ns,tc,w,validate_only=TRUE)
  bb<-popind::l_hat(bs,x,Ny,tx,ns,tc,w,deriv=TRUE,corrected_var=TRUE)
  stopifnot(abs(aa$fn-bb$fn)<1e-10,max(abs(aa$score-bb$score))<1e-8,
    max(abs(aa$info-bb$info))<1e-8,max(abs(aa$cvar-bb$cvar))<1e-8)
  validation$emle_boundary_adapter_passed<-TRUE;save_checkpoint()
  # Retrieve the existing proposal functions as definitions only: no top-level execution.
  ev<-new.env(parent=environment()); ev$N_age<-N; ev$nyx_live<-n; ev$x_joint<-x
  ev$paper2_record_time<-function(...)invisible(NULL)
  names_needed<-c("make_n1_89_proposal","run_n1_89_incomplete_is")
  visit<-function(e) {
    if(is.call(e)&&identical(e[[1]],as.name("<-"))&&is.symbol(e[[2]])&&
       as.character(e[[2]])%in%names_needed) eval(e,envir=ev)
    else if(is.call(e)||is.expression(e))for(j in seq_along(e))if(j>1||is.expression(e))visit(e[[j]])
  }
  for(e in parse(file=file))visit(e)
  ev$draw_age_only_margins<-function(size) {
    lo<-rowSums(n)[c(2,4,6)]; hi<-NAge-rowSums(n)[c(1,3,5)]
    m<-sapply(1:3,function(a)sample.int(hi[a]-lo[a]+1,size,replace=TRUE)+lo[a]-1L)
    nx<-matrix(0,size,6); nx[,c(2,4,6)]<-m
    nx[,c(1,3,5)]<-matrix(NAge,size,3,byrow=TRUE)-m;nx
  }
  n1_31_cases<-matrix(n[,2],old$mc_tables,6,byrow=TRUE)
  for(N1 in c(31L,89L)) for(N_Z1 in c(111L,223L,446L,891L,NA_integer_)) {
    setting<-if(is.na(N_Z1))"age_only" else "separate"
    key<-paste(setting,N1,if(is.na(N_Z1))"NA" else N_Z1,"eMLEb",sep="_")
    if(!is.null(results[[key]]))next
    seed<-if(is.na(N_Z1))1318108699L else 692394915L
    tm<-proc.time()["elapsed"]; set.seed(seed)
    allm<-if(is.na(N_Z1))NULL else margins(NAge,n,N_Z1)
    lo<-rowSums(n)[c(2,4,6)]; hi<-NAge-rowSums(n)[c(1,3,5)]
    count<-if(is.na(N_Z1))prod(hi-lo+1) else nrow(allm)
    draw<-if(is.na(N_Z1))ev$draw_age_only_margins else local({mm<-allm;function(size)mm[sample.int(nrow(mm),size,replace=TRUE),,drop=FALSE]})
    meanNx<-if(is.na(N_Z1))as.vector(t(cbind(NAge-(lo+hi)/2,(lo+hi)/2))) else colMeans(allm)
    kk<-if(is.na(N_Z1))446L else N_Z1
    bv<-old$objects$direct_joint_start_values
    b<-unlist(bv[bv$N_Z1==kk,c("beta0","beta_Z","beta_A")],use.names=FALSE); s<-old$mc_tables
    warns<-character()
    z<-tryCatch(withCallingHandlers({
      if(N1==31L) {
        nx<-draw(s); w<-rep(1/s,s)
        stopifnot(all(rowSums(nx)==N),all(nx>=matrix(rowSums(n),s,6,byrow=TRUE)))
        fit<-fit_boundary(b,x,c(N-31,31),nx,n,n1_31_cases,w)
        list(ok=TRUE,seed=seed,Nx=nx,N1x=n1_31_cases,weights=w,fit=fit,estimate=fit$estimate,
          SE=fit$SE,OR=exp(fit$estimate[2]),OR_CI=exp(fit$confint[2,]),logLik=fit$logLik,
          convergence=fit$diagnostics$code,inference_valid=fit$diagnostics$inference_valid,
          information_eigenvalues=fit$diagnostics$information_eigenvalues,
          accepted=s,attempts=s,sampling_complete=TRUE,rejection_rate=0,ESS=s,weight_max=1/s,
          log_proposal_mass_range=rep(-log(count),2),allocation_checks=TRUE,
          top5_weight_share=5/s,margin_count=count)
      } else ev$run_n1_89_incomplete_is(draw,count,meanNx,
        c(2.72362359115,-.316195505204),b,s,seed,fit_function=fit_boundary)
    },warning=function(w)warns<<-c(warns,conditionMessage(w))),error=function(e)list(ok=FALSE,error=conditionMessage(e)))
    z$warnings<-paste(unique(warns),collapse=" | ")
    fits[[key]]<-z
    num<-function(a,i=1)if(is.null(a)||length(a)<i)NA_real_ else as.numeric(a[i])
    results[[key]]<-data.frame(setting=setting,N1=N1,N_Z1=N_Z1,method="eMLEb",
      beta0=num(z$estimate),beta_Z=num(z$estimate,2),beta_A=num(z$estimate,3),
      SE_beta_Z=num(z$SE,2),OR=num(z$OR),CI_low=num(z$OR_CI),CI_high=num(z$OR_CI,2),
      logLik=num(z$logLik),convergence=num(z$convergence),
      information_min=if(is.null(z$information_eigenvalues))NA else min(z$information_eigenvalues),
      start_spread=NA_real_,error=if(is.null(z$error))"" else z$error,
      elapsed_seconds=unname(proc.time()["elapsed"]-tm),seed=seed,
      accepted=num(z$accepted),attempts=num(z$attempts),rejection_rate=num(z$rejection_rate),ESS=num(z$ESS),
      max_weight=num(z$weight_max),top5_weight_share=num(z$top5_weight_share),
      sampling_complete=isTRUE(z$sampling_complete),warnings=z$warnings)
    save_checkpoint();print(results[[key]])
  }
  # Counts are coefficients of the same finite table-space generating functions.
  count_rows<-list()
  for(setting in c("joint","separate","age_only"))for(N1 in c(31L,89L)) {
    Ks<-if(setting=="age_only")NA_integer_ else c(111L,223L,446L,891L)
    for(N_Z1 in Ks) {
      R<-N1-31L
      if(setting=="joint") {
        cap<-old$objects$joint_margins[[as.character(N_Z1)]]-rowSums(n)
        v<-c(0,rep(-Inf,R))
        for(cc in cap){a<-rep(-Inf,R+1);a[seq_len(min(cc,R)+1)]<-0;v<-convlog(v,a,R)}
        logcount<-v[R+1]
      } else {
        ca<-cache_age(NAge,n,R,if(is.na(N_Z1))NULL else N_Z1)
        arr<-lapply(ca,function(a) {
          L<-sapply(0:R,function(r) {
            low<-pmax(0,r-a$M[,1]); high<-pmin(r,a$M[,2]);log(pmax(0,high-low+1)) })
          if(is.null(dim(L)))L<-matrix(L,nrow=length(a$m))
          list(log=L,m=a$m)
        })
        logcount<-coeff(arr,R,if(is.na(N_Z1))NULL else N_Z1)
      }
      exact_count<-NA_real_
      if(setting=="joint") exact_count<-round(exp(logcount))
      if(setting=="separate") {
        extra_positive<-N_Z1-sum(n[c(2,4,6),])
        free_age<-NAge-rowSums(matrix(rowSums(n),3,2,byrow=TRUE))
        if(R+extra_positive<=min(free_age)) {
          # Negative controls are determined by each age total; their lower
          # bounds are inactive under this inequality. Three stars-and-bars
          # factors distribute positive cases, negative cases and positive controls.
          k<-0:min(R,extra_positive)
          exact_count<-sum(choose(k+2,2)*choose(R-k+2,2)*choose(extra_positive-k+2,2))
          logcount<-log(exact_count)
        }
      }
      if(setting=="age_only" && R==0) {
        exact_count<-prod(NAge-rowSums(matrix(rowSums(n),3,2,byrow=TRUE))+1)
        logcount<-log(exact_count)
      }
      count_rows[[length(count_rows)+1]]<-data.frame(setting=setting,N1=N1,N_Z1=N_Z1,
        table_count=exact_count,log10_table_count=logcount/log(10))
    }
  }
  counts<-do.call(rbind,count_rows);write.csv(counts,file.path(out,"table_counts.csv"),row.names=FALSE)
  # Retained-input checks do not generate tables or refit models.
  for(key in names(results)) if(identical(results[[key]]$method,"eMLEb") && identical(results[[key]]$error,"")) {
    f<-fits[[key]]; nn<-nrow(f$Nx); total<-results[[key]]$N1
    stopifnot(all(f$Nx==floor(f$Nx)),all(f$N1x==floor(f$N1x)),
      all(rowSums(f$Nx)==N),all(rowSums(f$N1x)==total),
      all(f$N1x>=matrix(n[,2],nn,6,byrow=TRUE)),
      all(f$Nx-f$N1x>=matrix(n[,1],nn,6,byrow=TRUE)),
      all(is.finite(f$weights)),all(f$weights>0),abs(sum(f$weights)-1)<1e-12)
    if(total==31L) expected<-rep(1/nn,nn) else {
      perm<-c(2L,3L,4L,5L,6L,1L); logq<-numeric(nn)
      for(j in perm[1:5])logq<-logq+dbinom(f$N1x[,j],f$Nx[,j],f$proposal_probabilities[j],log=TRUE)
      expected<-exp(-logq-max(-logq));expected<-expected/sum(expected)
    }
    stopifnot(max(abs(expected-f$weights))<1e-12)
  }
  validation$retained_allocations_and_actual_proposal_weights_passed<-TRUE
  # Output tables: preserve original joint methods and their recorded diagnostics.
  fillbind<-function(items) {
    cols<-unique(unlist(lapply(items,names)))
    do.call(rbind,lapply(items,function(a){for(k in setdiff(cols,names(a)))a[[k]]<-NA;a[,cols,drop=FALSE]}))
  }
  for(key in names(results)) {
    z<-results[[key]]; f<-fits[[key]]
    z$N<-N;z$N0<-N-z$N1;z$N_Z0<-if(is.na(z$N_Z1))NA_real_ else N-z$N_Z1
    z$OR_CI_low<-z$CI_low;z$OR_CI_high<-z$CI_high
    z$logLik_scale<-if(identical(z$method,"True_likelihood")) "Log of full true-likelihood sum including lt constants" else "Log of normalised inverse-proposal weighted mean; beta-independent scale"
    z$inference_valid<-if(identical(z$method,"True_likelihood")) isTRUE(z$convergence==0 && z$information_min>0 && z$start_spread<1e-4) else isTRUE(f$inference_valid)
    results[[key]]<-z
    se<-if(identical(z$method,"True_likelihood") && !is.null(f$information) && all(f$eigenvalues>0)) sqrt(diag(solve(f$information))) else f$SE
    if(length(se)==3L){z$SE_beta0<-se[1];z$SE_beta_A<-se[3];results[[key]]<-z}
  }
  allnew<-fillbind(results)
  write.csv(old$timing,file.path(out,"reference_computation_times_unchanged.csv"),row.names=FALSE)
  write.csv(allnew[,intersect(c("setting","N1","N_Z1","method","seed","elapsed_seconds"),names(allnew))],file.path(out,"extension_computation_times.csv"),row.names=FALSE)
  current_times<-allnew[,intersect(c("setting","N1","N_Z1","method","seed","elapsed_seconds"),names(allnew))]
  prior_times<-old$timing;prior_times$source<-"Completed reference";current_times$source<-"Computational extension"
  write.csv(fillbind(list(prior_times,current_times)),file.path(out,"computation_times.csv"),row.names=FALSE)
  write.csv(data.frame(stage=c("Completed reference","Computational extension"),
    elapsed_seconds=c(old$total_elapsed_seconds,unname(proc.time()["elapsed"]-total_start))),
    file.path(out,"total_execution_times.csv"),row.names=FALSE)
  originaljoint<-fillbind(list(old$objects$n1_89_joint_method_results,old$objects$n1_31_joint_method_results))
  originaljoint$CI_low<-originaljoint$OR_CI_low;originaljoint$CI_high<-originaljoint$OR_CI_high
  originaljoint$setting<-"joint"
  originaljoint$source<-"Completed reference: original values and elapsed_seconds retained"
  jj<-allnew[allnew$setting=="joint",,drop=FALSE]
  jj$source<-"True likelihood computational extension"
  combinedjoint<-fillbind(list(originaljoint,jj))
  write.csv(combinedjoint,file.path(out,"joint_comparison_preserved.csv"),row.names=FALSE)
  if(!is.null(old$objects$n1_89_incomplete_summary)) write.csv(old$objects$n1_89_incomplete_summary,file.path(out,"historical_incomplete_IS_positive_profiles_only.csv"),row.names=FALSE)
  comparisons<-list()
  for(setting in c("joint","separate","age_only")) {
    tab<-if(setting=="joint")combinedjoint else allnew[allnew$setting==setting,,drop=FALSE]
    if(setting!="joint") {
      ref<-if(setting=="separate")old$objects$separate_N1_31_results else old$objects$age_likelihood_results
      ref$N1<-31L;if(!"N_Z1"%in%names(ref))ref$N_Z1<-NA_integer_
      ref$method<-"True_likelihood";ref$CI_low<-ref$OR_CI_low;ref$CI_high<-ref$OR_CI_high
      ref$setting<-setting
      tab<-fillbind(list(tab,ref))
    }
    tab<-tab[order(-tab$N1,tab$N_Z1,tab$method,na.last=TRUE),,drop=FALSE]
    comparisons[[setting]]<-tab
    write.csv(tab,file.path(out,paste0("comparison_",setting,".csv")),row.names=FALSE)
    num<-function(v)ifelse(is.na(v),"Unavailable",trimws(formatC(v,format="g",digits=7)))
    ci<-ifelse(is.na(tab$CI_low)|is.na(tab$CI_high),"Unavailable",paste0(num(tab$CI_low),"--",num(tab$CI_high)))
    lines<-paste(tab$N1,ifelse(is.na(tab$N_Z1),"--",tab$N_Z1),gsub("_","\\_",tab$method,fixed=TRUE),num(tab$OR),ci,sep=" & ")
    tex<-c("\\begin{table*}[htbp]","\\centering","\\small",
      paste0("\\caption{",setting," population information. Original joint-method results are preserved. Direct\\_MLE and True\\_likelihood both maximise the true likelihood. Finite svy values are solver outputs under separation, not valid finite inferential estimates. eMLEb values are retained numerical approximations; convergence does not establish Monte Carlo accuracy. Failure messages, separation flags and importance-sampling diagnostics are retained in the CSV outputs.}"),
      paste0("\\label{tab:paper2_",setting,"_completed}"),"\\resizebox{\\textwidth}{!}{%",
      "\\begin{tabular}{rrlrr}","\\hline","$N_{1++}$ & $N_{+1+}$ & Method & OR & 95\\% CI \\\\","\\hline",
      paste0(lines," \\\\"),"\\hline","\\end{tabular}}","\\end{table*}")
    writeLines(tex,file.path(out,paste0("comparison_",setting,".tex")))
  }
  save_checkpoint()
  # Fresh-run numerical verification; measured elapsed times are not equality targets.
  verified_base<-file.path(root,"results","paper2_complete_20261104_071121","paper2_results.rds")
  verified_scenarios<-file.path(root,"results","paper2_true_extension_20261104_134412","extension_results.rds")
  verification_rows<-list()
  compare_values<-function(a,b,id,label,fields) {
    ka<-do.call(paste,c(lapply(a[id],function(v)ifelse(is.na(v),"NA",as.character(v))),sep="|"))
    kb<-do.call(paste,c(lapply(b[id],function(v)ifelse(is.na(v),"NA",as.character(v))),sep="|"))
    pos<-match(ka,kb)
    if(anyNA(pos))stop("Reproducibility verification: missing scenarios in ",label)
    b<-b[pos,,drop=FALSE]
    for(field in intersect(fields,intersect(names(a),names(b)))) {
      aa<-as.numeric(a[[field]]);bb<-as.numeric(b[[field]])
      equal_missing<-identical(is.na(aa),is.na(bb))
      ok<-is.finite(aa)&is.finite(bb)
      pass<-equal_missing && all(abs(aa[ok]-bb[ok])<=1e-7+1e-6*abs(bb[ok])) &&
        identical(aa[!is.na(aa)&!is.finite(aa)],bb[!is.na(bb)&!is.finite(bb)])
      verification_rows[[length(verification_rows)+1L]]<<-data.frame(
        analysis=label,field=field,max_absolute_difference=if(any(ok))max(abs(aa[ok]-bb[ok])) else NA_real_,passed=pass)
    }
  }
  fields<-c("beta0","beta_Z","beta_A","SE_beta0","SE_beta_Z","SE_beta_A",
    "OR","OR_CI_low","OR_CI_high","CI_low","CI_high","logLik","convergence")
  if(file.exists(verified_base)&&file.exists(verified_scenarios)) {
    rb<-readRDS(verified_base);rs<-readRDS(verified_scenarios)
    for(nm in c("n1_89_joint_method_results","n1_31_joint_method_results"))
      compare_values(old$objects[[nm]],rb$objects[[nm]],c("method","N1","N_Z1","seed"),nm,fields)
    compare_values(old$objects$separate_N1_31_results,rb$objects$separate_N1_31_results,"N_Z1","N1=31 separate true likelihood",fields)
    compare_values(old$objects$age_likelihood_results,rb$objects$age_likelihood_results,"N1","N1=31 age true likelihood",fields)
    compare_values(allnew,rs$results,c("setting","N1","N_Z1","method"),"All final scenario calculations",fields)
    compare_values(old$objects$survey_results,rb$objects$survey_results,c("N1","method","model"),"Existing survey outputs",
      c(fields,"solver_beta_0","solver_beta_Z","solver_beta_A","solver_SE_beta_Z","solver_OR","solver_OR_CI_low","solver_OR_CI_high"))
    verification<-do.call(rbind,verification_rows)
    write.csv(verification,file.path(out,"reproducibility_checks.csv"),row.names=FALSE)
    validation$full_numerical_reference_agreement<-all(verification$passed)
    if(!validation$full_numerical_reference_agreement)warning("Numerical reproducibility check failed; see reproducibility_checks.csv")
    cat("Numerical agreement with completed calculations: ",validation$full_numerical_reference_agreement,"\n",sep="")
  } else {
    verification<-data.frame()
    validation$full_numerical_reference_agreement<-NA
    cat("Completed reference bundles are unavailable; numerical reference comparison was not run.\n")
  }
  # Save the individual-level outputs and survey diagnostics from the same run.
  for(nm in intersect(c("results","age_specification_results","survey_results","calibration_checks","survey_weight_checks"),names(old$objects)))
    write.csv(old$objects[[nm]],file.path(out,paste0(nm,".csv")),row.names=FALSE)
  saveRDS(list(base=old,scenario_results=allnew,scenario_fits=fits,
    comparisons=comparisons,table_counts=counts,validation=validation,
    reproducibility_checks=verification,reference_inputs=c(base=verified_base,scenarios=verified_scenarios),
    settings=list(master_seed=old$master_seed,mc_tables=old$mc_tables,
      separate_seed=692394915L,age_only_seed=1318108699L,batch_size=20000L,max_attempts=5000000L,
      empty_profile_convention="0 log(0)=0; empty profiles contribute one"),
    sessionInfo=sessionInfo()),file.path(out,"paper2_final_results.rds"))
  cat("All-admissible empty-profile convention: 0 log(0)=0; empty profile contributes one.\n")
  cat("Completed original joint-margin outputs and times remain in the reference bundle unchanged.\n")
  cat("Extension checkpoint: ",out,"\n",sep="")
}
if(exists("paper2_complete",inherits=FALSE) && paper2_complete) paper2_true_extension(paper2_script_path,file.path(paper2_output_dir,"paper2_results.rds"),paper2_output_dir)


# Optional bounded investigation: frozen tables, starts, seeds and candidate caps.
# These diagnostics never replace the completed scenario estimates.
paper2_age_is_diagnostics <- function(file) {
  root<-dirname(normalizePath(file,winslash="/",mustWork=TRUE))
  pkgload::load_all(file.path(root,"..","popind"),quiet=TRUE)
  path<-file.path(root,"results","paper2_true_extension_20261104_134412","extension_results.rds")
  completed<-readRDS(path); base<-readRDS(completed$reference)
  n<-completed$settings$nyx;x<-completed$settings$x; ages<-completed$settings$NAge;N<-sum(ages)
  out<-file.path(root,"results",paste0("paper2_age_IS_checks_",format(Sys.time(),"%Y%m%d_%H%M%S")))
  dir.create(out,recursive=TRUE);sink(file.path(out,"console.txt"),split=TRUE);on.exit(sink(),add=TRUE)
  started<-proc.time()["elapsed"]
  env<-new.env(parent=environment());env$N_age<-N;env$x_joint<-x;env$nyx_live<-n
  env$paper2_record_time<-function(...)invisible(NULL)
  wanted<-c("fit_boundary","make_n1_89_proposal","run_n1_89_incomplete_is",
    "lse","logadd","convlog","xlog","const","cache_age","local_logs","coeff","age_ll")
  visit<-function(e) {
    if(is.call(e)&&identical(e[[1]],as.name("<-"))&&is.symbol(e[[2]])&&
       as.character(e[[2]])%in%wanted)eval(e,envir=env)
    else if(is.call(e)||is.expression(e))for(i in seq_along(e))if(i>1||is.expression(e))visit(e[[i]])
  }
  for(e in parse(file=file))visit(e)
  lo<-rowSums(n)[c(2,4,6)];hi<-ages-rowSums(n)[c(1,3,5)]
  margin_count<-prod(hi-lo+1); meanNx<-as.vector(t(cbind(ages-(lo+hi)/2,(lo+hi)/2)))
  env$draw_age_only_margins<-function(size) {
    m<-sapply(1:3,function(a)sample.int(hi[a]-lo[a]+1,size,replace=TRUE)+lo[a]-1L)
    a<-matrix(0,size,6);a[,c(2,4,6)]<-m;a[,c(1,3,5)]<-matrix(ages,size,3,byrow=TRUE)-m;a
  }
  sets<-list(completed_31=completed$fits$age_only_31_NA_eMLEb,
    completed_89=completed$fits$age_only_89_NA_eMLEb)
  metadata<-list(completed_31=list(N1=31L,seed=1318108699L,cap=5000000L),
    completed_89=list(N1=89L,seed=1318108699L,cap=5000000L))
  rows<-list();summaries<-list();comparisons<-list();raw_fits<-list()
  trueb<-list(`31`=unlist(base$objects$age_likelihood_results[c("beta0","beta_Z","beta_A")],use.names=FALSE),
    `89`=unlist(completed$results[completed$results$setting=="age_only"&completed$results$N1==89&completed$results$method=="True_likelihood",c("beta0","beta_Z","beta_A")],use.names=FALSE))
  truecache<-list(`31`=env$cache_age(ages,n,0),`89`=env$cache_age(ages,n,58))
  logcounts<-read.csv(file.path(dirname(path),"table_counts.csv"))
  checkpoint<-function() {
    saveRDS(list(metadata=metadata,samples=sets,starts=rows,summaries=summaries,
      comparisons=comparisons,raw_fits=raw_fits,source_results=path,sessionInfo=sessionInfo(),
      elapsed=unname(proc.time()["elapsed"]-started)),file.path(out,"age_IS_diagnostics.rds"))
    if(length(rows))write.csv(do.call(rbind,rows),file.path(out,"starting_values.csv"),row.names=FALSE)
    if(length(summaries))write.csv(do.call(rbind,summaries),file.path(out,"sampling_diagnostics.csv"),row.names=FALSE)
    if(length(comparisons))write.csv(do.call(rbind,comparisons),file.path(out,"likelihood_comparisons.csv"),row.names=FALSE)
  }
  tablelogs<-function(b,f,N1) {
    v<-numeric(nrow(f$Nx));mask<-apply(f$Nx>0,1,paste0,collapse="")
    for(k in unique(mask)) {
      i<-which(mask==k);keep<-f$Nx[i[1],]>0
      v[i]<-popind::lt(b,x[keep,,drop=FALSE],c(N-N1,N1),f$Nx[i,keep,drop=FALSE],
        n[keep,,drop=FALSE],f$N1x[i,keep,drop=FALSE])$fn
    };v
  }
  assess<-function(label) {
    f<-sets[[label]];m<-metadata[[label]];N1<-m$N1;s<-nrow(f$Nx)
    starts<-rbind(retained=f$estimate,true_likelihood=trueb[[as.character(N1)]],
      alternative_1=c(-6,3,0),alternative_2=c(-4,2,-.3))
    fits<-list()
    for(i in 1:nrow(starts)) {
      tm<-proc.time()["elapsed"];warnings<-character()
      a<-tryCatch(withCallingHandlers(env$fit_boundary(as.numeric(starts[i,]),x,c(N-N1,N1),
        f$Nx,n,f$N1x,f$weights),warning=function(w)warnings<<-c(warnings,conditionMessage(w))),error=function(e)e)
      fits[[rownames(starts)[i]]]<-a
      error<-if(inherits(a,"error"))conditionMessage(a) else ""
      row<-data.frame(sample=label,N1=N1,seed=m$seed,start=rownames(starts)[i],
        initial_beta0=starts[i,1],initial_beta_Z=starts[i,2],initial_beta_A=starts[i,3],
        beta0=if(nzchar(error))NA else a$estimate[1],beta_Z=if(nzchar(error))NA else a$estimate[2],
        beta_A=if(nzchar(error))NA else a$estimate[3],SE_beta_Z=if(nzchar(error))NA else a$SE[2],
        OR=if(nzchar(error))NA else exp(a$estimate[2]),
        CI_low=if(nzchar(error))NA else exp(a$confint[2,1]),CI_high=if(nzchar(error))NA else exp(a$confint[2,2]),
        logLik=if(nzchar(error))NA else a$logLik,convergence=if(nzchar(error))NA else a$diagnostics$code,
        information_min=if(nzchar(error))NA else min(a$diagnostics$information_eigenvalues),
        elapsed_seconds=unname(proc.time()["elapsed"]-tm),error=error,warnings=paste(unique(warnings),collapse=" | "))
      rows[[paste(label,i)]]<<-row;print(row);checkpoint()
    }
    raw_fits[[label]]<<-fits
    good<-which(!vapply(fits,inherits,logical(1),"error"))
    best<-fits[[good[which.max(vapply(fits[good],`[[`,numeric(1),"logLik"))]]]
    logcount<-logcounts$log10_table_count[logcounts$setting=="age_only"&logcounts$N1==N1]*log(10)
    for(which_b in c("retained","best_fixed_tables","true_likelihood")) {
      b<-switch(which_b,retained=f$estimate,best_fixed_tables=best$estimate,true_likelihood=trueb[[as.character(N1)]])
      ll<-tablelogs(b,f,N1); log_terms<-ll+log(f$weights); logmean<-env$lse(log_terms)-log(s)
      share<-exp(log_terms-env$lse(log_terms))
      true_ll<-env$age_ll(b,truecache[[as.character(N1)]],c(N-N1,N1),n,x)
      comparisons[[paste(label,which_b)]]<<-data.frame(sample=label,N1=N1,seed=m$seed,at=which_b,
        beta_Z=b[2],OR=exp(b[2]),weighted_logLik=logmean,
        scaled_IS_logLik=logmean+log(s)+logcount,true_logLik=true_ll,
        contribution_ESS=1/sum(share^2),maximum_contribution=max(share),
        top5_contribution=sum(sort(share,decreasing=TRUE)[1:min(5,s)]))
      if(which_b=="retained")stopifnot(abs(logmean-f$logLik)<1e-8)
    }
    qrange<-if(N1==31)rep(-log(margin_count),2) else {
      lp<-numeric(s);for(j in c(2,3,4,5,6))lp<-lp+dbinom(f$N1x[,j],f$Nx[,j],f$proposal_probabilities[j],log=TRUE)
      w<-exp(-lp-max(-lp));w<-w/sum(w);stopifnot(max(abs(w-f$weights))<1e-12)
      range(lp-log(margin_count))
    }
    summaries[[label]]<<-data.frame(sample=label,N1=N1,seed=m$seed,candidate_limit=m$cap,
      requested=5000,accepted=s,candidates=if(is.null(f$attempts))s else f$attempts,
      sampling_complete=isTRUE(f$sampling_complete),
      sampling_elapsed_seconds=if(is.null(f$elapsed_seconds))NA_real_ else f$elapsed_seconds,ESS=1/sum(f$weights^2),
      min_weight=min(f$weights),max_weight=max(f$weights),
      top5_weight_share=sum(sort(f$weights,decreasing=TRUE)[1:min(5,s)]),
      logq_min=qrange[1],logq_max=qrange[2],starting_value_OR_min=min(exp(vapply(fits[good],function(a)a$estimate[2],numeric(1)))),
      starting_value_OR_max=max(exp(vapply(fits[good],function(a)a$estimate[2],numeric(1)))))
    checkpoint();print(summaries[[label]])
  }
  cat("Frozen accepted-table starting-value checks; no new sampling.\n")
  assess("completed_31");assess("completed_89")
  # Three bounded sampling checks, retaining the existing proposals and s=5000.
  configurations<-data.frame(label=c("seed_check_31","cap_check_89","seed_check_89"),
    N1=c(31L,89L,89L),seed=c(1318108700L,1318108699L,1318108700L),
    cap=c(5000000L,10000000L,5000000L))
  for(i in 1:nrow(configurations)) {
    cc<-configurations[i,];label<-cc$label;set.seed(cc$seed);tm<-proc.time()["elapsed"]
    init<-unlist(base$objects$direct_joint_start_values[base$objects$direct_joint_start_values$N_Z1==446,
      c("beta0","beta_Z","beta_A")],use.names=FALSE)
    if(cc$N1==31L) {
      nx<-env$draw_age_only_margins(5000);case<-matrix(n[,2],5000,6,byrow=TRUE);w<-rep(1/5000,5000)
      a<-env$fit_boundary(init,x,c(N-31,31),nx,n,case,w)
      f<-list(Nx=nx,N1x=case,weights=w,estimate=a$estimate,SE=a$SE,logLik=a$logLik,
        attempts=5000,sampling_complete=TRUE,seed=cc$seed)
    } else f<-env$run_n1_89_incomplete_is(env$draw_age_only_margins,margin_count,meanNx,
      c(2.72362359115,-.316195505204),init,5000,cc$seed,max_attempts=cc$cap,fit_function=env$fit_boundary)
    f$elapsed_seconds<-unname(proc.time()["elapsed"]-tm)
    sets[[label]]<-f;metadata[[label]]<-list(N1=cc$N1,seed=cc$seed,cap=cc$cap)
    checkpoint();assess(label)
  }
  proposal_rows<-lapply(names(sets),function(label) {
    a<-sets[[label]];m<-metadata[[label]]
    data.frame(sample=label,N1=m$N1,seed=m$seed,profile=seq_len(6),
      probability=if(m$N1==31L)rep(NA_real_,6) else a$proposal_probabilities,
      outer_margin_probability=1/margin_count,
      interpretation=if(m$N1==31L)"Unique case allocation; internal proposal mass 1" else "First five binomials in order 2,3,4,5,6; profile 1 forced remainder")
  })
  write.csv(do.call(rbind,proposal_rows),file.path(out,"proposal_inputs.csv"),row.names=FALSE)
  cat("Diagnostics saved: ",out,"\n",sep="")
}


# Integrate the existing corrected November 20 methods and final table builder.
# The earlier base results remain saved separately; only current table selection changes.
if(.stage1_opts$mode=="full" && !.stage1_child_resume)
  stage1_paper2_finalize(.stage1_root,paper2_output_dir)
