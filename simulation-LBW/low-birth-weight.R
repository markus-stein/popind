# Low birth weight application: SINASC 2024, Rio Grande do Sul
# Open popind.Rproj and run from the project root.
source("methods_paper.R")
root <- getwd()
paper1.setup(root)

# Obtain the original SINASC archive (see DATA_SOURCES.md for manual download).
raw_zip <- paper1.acquire.sinasc(root)

# Population margins and case-control sample (250 cases and 250 controls).
applications <- paper1.application.samples(raw_zip)

# Fit the models using the settings and seeds reported in the paper.
output.dir <- file.path(root, "generated", "LBW")
paper1.fit.applications(applications, output.dir)

# Estimates and confidence intervals.
paper1.verify.application(output.dir=file.path(root, "generated", "LBW_tables"),
  results.file=file.path(output.dir, "application_results.rds"), refit.sample=FALSE)
