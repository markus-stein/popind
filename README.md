# Population and Individual Data: Better Together

**PopInd** provides R code for statistical methods combining case-control samples with population margins, including simulation studies and two epidemiological applications in Brazil.

**Authors:** Markus Stein and Vanessa Bielefeldt Leotti.

Department of Statistics, Institute of Mathematics and Statistics; Graduate Program in Epidemiology, Federal University of Rio Grande do Sul (UFRGS), Brazil.

**Contact:** [markus.stein@ufrgs.br](mailto:markus.stein@ufrgs.br)

## Research papers

- [Simulations & LBW](simulation-LBW/README.md) — *Estimated Likelihood and Survey Calibration for Combining Case-Control and Ecological Data*.
- [Microcephaly & ZIKV](microcephaly-ZIKV/README.md) — *Combining Case-Control and Population Data: An Application to Zika-Associated Microcephaly in Brazil*.

## Getting started

Download or clone the repository:

```sh
git clone https://github.com/markus-stein/popind.git
```

Open `popind.Rproj` in RStudio and run the scripts from the project root.

Install the required R packages:

```r
install.packages(c("MASS", "matrixStats", "survey", "gmp",
                   "pkgload", "pdftools", "curl",
                   "rmarkdown", "knitr"))
```

The analyses were developed using R 4.3.1. Package versions are available in [reference/software_versions.csv](reference/software_versions.csv).

Shared statistical functions are available in [R/](R/).

## Reading and rendering

Visit the [project website](https://markus-stein.github.io/popind/) or open `index.html` locally.

To render the R Markdown documents:

```sh
Rscript --vanilla render_site.R
```

Rendering requires Pandoc and uses saved results rather than repeating the full analyses.

## Reproducibility

Instructions for obtaining the original data and running the analyses are provided in each paper's directory. See also [DATA_SOURCES.md](DATA_SOURCES.md).

Each article folder contains its analysis scripts and tutorials. [simulations.R](simulation-LBW/simulations.R) and [low-birth-weight.R](simulation-LBW/low-birth-weight.R) run the two parts of Paper 1 independently; [methods_paper.R](simulation-LBW/methods_paper.R) provides its complete workflow. [zika.R](microcephaly-ZIKV/zika.R) runs the Paper 2 application. Run commands from the repository root.

`--mode=check` checks dependencies; `--mode=fast` rebuilds outputs from saved numerical results and is not fresh reproduction. The default full mode executes the analyses and can be expensive. Previously verified application results predate the latest script cleanup; the current cleaned workflows have not been rerun in full. The full simulation study and final 2×2×2 replication-level provenance remain unverified. The original restricted-support counting procedure for Zika Table B1 is unresolved. The submitted LBW interval endpoint −0.6728 is preserved separately from its computational value; neither has been adjusted to force agreement.

## Citation and licensing

See [CITATION.cff](CITATION.cff) for citation information.

Original code is licensed under GPL-3.0-or-later and original documentation under CC BY 4.0. See [licensing and attribution](LICENSING_AND_ATTRIBUTION.md) for details.