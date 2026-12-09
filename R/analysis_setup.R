paper1.setup <- function(code.path) {
  code.path <- normalizePath(code.path,winslash="/",mustWork=TRUE)
  if(!file.exists(file.path(code.path,"simulation-LBW","methods_paper.R"))) stop("simulation-LBW/methods_paper.R is missing")
  for(package in c("matrixStats","survey","MASS"))
    if(!requireNamespace(package,quietly=TRUE)) stop("Required package missing: ",package)
  assign("code.path",code.path,envir=.GlobalEnv)
  library(matrixStats)
  library(survey)
  library(MASS)
  invisible(code.path)
}

paper1.production.root <- function() {
  root <- getOption("paper1.authorized.output")
  if(is.null(root)) stop("Call paper1.run.full() with explicit root and output.dir")
  root
}

paper1.run.full <- function(root,output.dir,authorize=FALSE,resume=FALSE,
                            nsim=getOption("paper1.nsim",1000)) {
  if(!isTRUE(authorize)) stop("Full simulations require authorize=TRUE")
  if(length(nsim)!=1L || !is.numeric(nsim) || !is.finite(nsim) ||
     nsim<1 || nsim>.Machine$integer.max || nsim!=floor(nsim))
    stop("nsim must be a positive integer")
  paper1.setup(root)
  if(!requireNamespace("gmp",quietly=TRUE)) stop("Package 'gmp' is required for final exact table counts; install it before starting production")
  if(dir.exists(output.dir) && !resume) stop("Use a new output directory or resume=TRUE")
  if(!dir.exists(output.dir) && !dir.create(output.dir,recursive=TRUE)) stop("Cannot create output directory")
  old <- options(paper1.authorized.output=normalizePath(output.dir,winslash="/"),
                 paper1.nsim=as.numeric(nsim))
  on.exit(options(old),add=TRUE)
  run.paper1.2x4.uniform()
  run.paper1.2x4.nonuniform()
  run.paper1.2x10.uniform()
  run.paper1.2x10.nonuniform()
  run.paper1.2x2x2()
  saveRDS(sessionInfo(),file.path(output.dir,"sessionInfo.rds"))
  invisible(output.dir)
}

