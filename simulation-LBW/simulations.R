# Simulation studies
# Open popind.Rproj and run from the project root.
source("methods_paper.R")
root <- getwd()

# The paper uses 1,000 replications and 10,000 importance-sampled tables.
# The population and sample settings for each design are in R/simulation_settings.R.
# Full simulations can take considerable time.
# For a smaller run: options(paper1.nsim=2) before sourcing this file.
# The default remains 1,000; seeds and 10,000-table proposals are unchanged.
output.dir <- file.path(root, "generated", "simulations")

# Run the simulation designs and summarise the results.
paper1.run.full(root, output.dir, authorize=TRUE)
paper1.simulation.outputs(output.dir, file.path(root, "generated", "simulation_results"))
source("R/reproducibility_io.R")
stage2_align_paper1_tables(root, file.path(root, "generated", "simulation_results", "tables"))
