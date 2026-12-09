# Estimated Likelihood and Survey Calibration for Combining Case-Control and Ecological Data
# Markus Stein and Vanessa Bielefeldt Leotti
# Open popind.Rproj in RStudio before running the analyses.

# Source to load shared functions only; execute with Rscript for the complete Paper 1 workflow.
.popind_load_methods <- function(envir) {
  paths <- lapply(sys.frames(), function(frame) frame$ofile)
  paths <- Filter(function(path) is.character(path) && length(path)==1L, paths)
  file <- if(length(paths)) tail(paths, 1L)[[1L]] else
    sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1L])
  root <- if(length(file) && !is.na(file)) dirname(dirname(normalizePath(file, winslash="/"))) else getwd()
  for(file in c("methods.R",
                "simulation_functions.R",
                "importance_sampling.R",
                "simulation_settings.R",
                "simulation_tables.R",
                "lbw_data.R",
                "analysis_setup.R",
                "simulation_results.R",
                "lbw_analysis.R",
                "methods_execution.R",
                "reproducibility_io.R"))
    sys.source(file.path(root, "R", file), envir=envir)
}
.popind_load_methods(environment())
rm(.popind_load_methods)

# Run either analysis independently from the project root:
# source("simulation-LBW/simulations.R")
# source("simulation-LBW/low-birth-weight.R")

# Command-line execution of the complete paper.
if(sys.nframe()==0L) paper1.stage1.main()
