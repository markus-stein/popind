paper1.stage1.main <- function() {
  file <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
  root <- dirname(dirname(normalizePath(file,winslash="/",mustWork=TRUE)))
  source(file.path(root,"R","reproducibility_io.R"),local=.GlobalEnv)
  opts <- stage1_options(commandArgs(TRUE))
  if(isTRUE(opts$help)) {
    cat("Paper 1: Rscript --vanilla simulation-LBW/methods_paper.R [--mode=full|fast|check] [--output=NEW_DIR] [--resume] [--sinasc2024=ZIP] [--nsim=1000]\n",
      "Default full: download/reuse verified SINASC, run 32 simulations and the LBW application. This is computationally expensive.\n",
      "fast: tables/figures from public saved summaries; check: dependencies only, no data download or analysis.\n")
    return(invisible(NULL))
  }
  if(is.null(opts$mode)) opts$mode <- "full"
  if(!opts$mode %in% c("fast","full","check")) stop("Unknown mode")
  paper1.setup(root)
  stage1_files(file.path(root,"R","functions_01.R"))
  stage1_packages(c("MASS","matrixStats","survey","gmp","curl"))
  invisible(paper1.original.application.sampler())
  if(opts$mode=="check") {
    cat("Paper 1 dependency/path preflight passed. No download or analysis executed.\n",
        "Full mode requires the original SINASC 2024 archive (automatic acquisition or --sinasc2024=ZIP).\n")
    return(invisible(NULL))
  }
  raw <- if(opts$mode=="full") paper1.acquire.sinasc(root,opts$sinasc2024) else NULL
  out <- stage1_output(root,opts,"paper1")
  if(!dir.exists(out)) dir.create(out,recursive=TRUE)
  if(opts$mode=="fast") {
    summary <- file.path(root,"reference","paper1_current_20261119","application","LBW_public_summary.rds")
    stage1_files(summary)
    paper1.verify.application(output.dir=file.path(out,"application"),
      results.file=summary,refit.sample=FALSE)
    paper1.reference.outputs(file.path(root,"inputs","reference_4x2_10x2"),
      file.path(out,"simulation"))
    stage2_align_paper1_tables(root,file.path(out,"simulation","tables"))
    # These particular final numeric 2x2x2 sources have not been recovered.
    # Preserve their validated assets, but do not label this regeneration.
    src <- file.path(root,"reference","paper1_current_20261119","simulation")
    stage1_copy_assets(src,file.path(out,"preserved_simulation_reference"))
    ref <- readRDS(summary)
    actual <- read.csv(file.path(out,"application","LBW_diagnostics.csv"),stringsAsFactors=FALSE)
    checks <- list()
    for(method in names(ref$results$LBW)) {
      value <- ref$results$LBW[[method]]$value
      if(is.null(value)) next
      mapped <- switch(method,svyx="svy_X",svyyx="svy_YX",method)
      rows <- actual[actual$method==mapped,]
      se <- intersect(c("SE","SEu"),colnames(value))[1]
      same <- nrow(rows)==nrow(value) &&
        isTRUE(all.equal(rows$estimate,unname(value[,"Coef"]),tolerance=1e-12)) &&
        isTRUE(all.equal(rows$SE,unname(value[,se]),tolerance=1e-12))
      checks[[method]] <- data.frame(outcome="LBW",method=method,saved_fit_identical=same)
    }
    check <- do.call(rbind,checks)
    write.csv(check,file.path(out,"saved_fit_preservation.csv"),row.names=FALSE)
    stopifnot(all(check$saved_fit_identical))
    writeLines(c("Fast verification; no estimators or simulations executed.",
      "4x2/10x2 tables/figures rebuilt from numerical sources.",
      "Final 2x2x2 TeX/PDF assets preserved only; numerical regeneration remains unverified."),
      file.path(out,"verification_scope.txt"))
    cat("Fast Paper 1 completed; final 2x2x2 numerical regeneration is NOT verified.\n")
  } else {
    sim <- file.path(out,"simulation_run")
    paper1.run.full(root,sim,authorize=TRUE,resume=isTRUE(opts$resume),
      nsim=if(is.null(opts$nsim)) getOption("paper1.nsim",1000) else as.numeric(opts$nsim))
    if(!dir.exists(file.path(out,"simulation_outputs")))
      paper1.simulation.outputs(sim,file.path(out,"simulation_outputs"))
    stage2_align_paper1_tables(root,file.path(out,"simulation_outputs","tables"))
    app <- file.path(out,"application_run")
    paper1.applications(raw,app,resume=isTRUE(opts$resume) && dir.exists(app))
    if(!dir.exists(file.path(out,"application_tables")))
      paper1.verify.application(output.dir=file.path(out,"application_tables"),
        results.file=file.path(app,"application_results.rds"),refit.sample=FALSE)
    cat("Full computations completed. Compare the outputs with the submitted reference tables.\n")
  }
  saveRDS(sessionInfo(),file.path(out,"sessionInfo.rds"))
  cat("Output:",out,"\n")
  invisible(out)
}
