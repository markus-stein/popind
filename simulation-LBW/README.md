# Simulations & LBW

Supporting material for *Estimated Likelihood and Survey Calibration for Combining Case-Control and Ecological Data*.

- [Simulation studies (.R)](simulations.R) · [Simulation results](https://markus-stein.github.io/popind/simulation-LBW/simulations.html) · [R Markdown source](simulations.Rmd).
- [Low birth weight application (.R)](low-birth-weight.R) · [LBW results](https://markus-stein.github.io/popind/simulation-LBW/low-birth-weight.html) · [R Markdown source](low-birth-weight.Rmd).
- [methods_paper.R](../methods_paper.R): methods, simulation studies and the LBW application. It reuses the [original research functions](../R/functions_01.R) without requiring package installation.
- [Data acquisition](../DATA_SOURCES.md).
- [Reference results](../reference/paper1_current_20261119/submitted_F1_F7.tex).
- [Execution instructions and computational limits](../README.md).

Download the complete repository and open its RStudio project. From the root, use `Rscript --vanilla methods_paper.R --mode=check` for dependency checks or `--mode=fast` for saved-result regeneration. `Rscript --vanilla methods_paper.R` executes the full study, including expensive simulations. For independent execution in RStudio, run `source("simulation-LBW/simulations.R")` or `source("simulation-LBW/low-birth-weight.R")` from the project root. These scripts use new output directories; do not overwrite completed runs.

The default remains 1,000 simulation replications. Set `options(paper1.nsim=2)` before sourcing `simulations.R` for a reduced run, or use `methods_paper.R --nsim=2` for the complete workflow with fewer simulation replications. Use a new output directory for different settings. The original seeds, proposal sizes and acceptance rules are unchanged.

Rendering reads the distributed numerical references and runs only the small teaching examples. The LBW production fits were reproduced on 28 November 2026; the full simulation rerun remains pending. The HTML files can also be opened locally after downloading the repository, starting at [index.html](../index.html).
