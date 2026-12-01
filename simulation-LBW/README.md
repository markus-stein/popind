# Simulations & LBW

Supporting material for *Estimated Likelihood and Survey Calibration for Combining Case-Control and Ecological Data*.

- [Simulation tutorial](https://markus-stein.github.io/popind/simulation-LBW/simulations.html) · [R Markdown source](simulations.Rmd).
- [Low birth weight tutorial](https://markus-stein.github.io/popind/simulation-LBW/low-birth-weight.html) · [R Markdown source](low-birth-weight.Rmd).
- [paper1.R](../paper1.R): methods, simulation studies and the LBW application. It reuses the [original research functions](../R/functions_01.R) without requiring package installation.
- [Data acquisition](../DATA_SOURCES.md).
- [Reference results](../reference/paper1_current_20261119/submitted_F1_F7.tex).
- [Execution instructions and computational limits](../README.md).

Download the complete repository and open its RStudio project. From the root, use `Rscript --vanilla paper1.R --mode=check` for dependency checks or `--mode=fast` for saved-result regeneration. `Rscript --vanilla paper1.R` executes the full study, including expensive simulations. For LBW alone, follow the existing function calls in the [LBW tutorial](low-birth-weight.Rmd); these do not start simulations.

Rendering reads the distributed numerical references and runs only the small teaching examples. The LBW production fits were reproduced on 28 November 2026; the full simulation rerun remains pending. The HTML files can also be opened locally after downloading the repository, starting at [index.html](../index.html).
