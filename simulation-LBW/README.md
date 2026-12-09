# Simulations & LBW

*Estimated Likelihood and Survey Calibration for Combining Case-Control and Ecological Data*

## R code

- [simulations.R](simulations.R) — Simulation studies.
- [low-birth-weight.R](low-birth-weight.R) — Low birth weight application.
- [methods_paper.R](methods_paper.R) — Complete Paper 1 driver; loads shared functions when sourced.
- [R/](../R/) — Statistical functions.

Follow the [installation instructions](../README.md) and run the scripts from the project root.

`simulations.R` and `low-birth-weight.R` present the two analyses separately. Sourcing `methods_paper.R` loads the reusable functions from `R/` without running analyses. Executing it with `Rscript` runs the complete simulation, LBW and output-generation workflow; it does not contain a second implementation of the estimators.

## Simulation studies

```r
source("simulation-LBW/simulations.R")
```

The simulation settings are defined in the script. The default is 1,000 accepted replications per scenario.

For a shorter run:

```r
options(paper1.nsim = 2)
source("simulation-LBW/simulations.R")
```

The full simulation study is computationally intensive.

## Low birth weight application

The application uses SINASC 2024 data from the Brazilian Ministry of Health.

- [Official database](https://dadosabertos.saude.gov.br/dataset/sistema-de-informacao-sobre-nascidos-vivos-sinasc)
- [Download SINASC 2024](https://s3.sa-east-1.amazonaws.com/ckan.saude.gov.br/SINASC/csv/SINASC_2024_csv.zip)

The original data are downloaded automatically. Alternatively, download the ZIP file manually and save it as:

`inputs/raw/SINASC_2024_csv.zip`

Run the application independently:

```r
source("simulation-LBW/low-birth-weight.R")
```

The estimates, standard errors and confidence intervals are available in the R object `comparison`.

## Complete analysis

```sh
Rscript --vanilla simulation-LBW/methods_paper.R
```

To check dependencies without downloading data or running estimators:

```sh
Rscript --vanilla simulation-LBW/methods_paper.R --mode=check
```

To generate outputs from saved results without repeating the full analysis:

```sh
Rscript --vanilla simulation-LBW/methods_paper.R --mode=fast
```

Saved results are available in [reference/](../reference/paper1_current_20261119/). The final replication-level objects for the 2×2×2 simulations are unavailable; fast mode retains their submitted tables and figures.

## R Markdown

- Simulation studies: [HTML](simulations.html) | [R Markdown](simulations.Rmd)
- Low birth weight: [HTML](low-birth-weight.html) | [R Markdown](low-birth-weight.Rmd)

Further information on data sources is available in [DATA_SOURCES.md](../DATA_SOURCES.md).