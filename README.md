# Population and Individual Data: Better Together

## About the research

**popind** accompanies two research articles on combining case-control samples with population margins. It provides reproducible R workflows, tutorials and numerical reference results for simulation studies, low birth weight, and microcephaly associated with congenital Zika infection in Brazil.

**Authors:** Markus Stein and Vanessa Bielefeldt Leotti.  
**Affiliations:** Department of Statistics, Institute of Mathematics and Statistics; Graduate Program in Epidemiology, Federal University of Rio Grande do Sul (UFRGS), Porto Alegre, Brazil.  
**Contact:** [markus.stein@ufrgs.br](mailto:markus.stein@ufrgs.br).

## Articles and research materials

The articles are unpublished manuscripts; no journal, DOI or publication date is asserted here. The definitive methodological and numerical reference is the thesis submitted on 24 November 2026.

### Simulations & LBW

*Estimated Likelihood and Survey Calibration for Combining Case-Control and Ecological Data*

This paper provides the reproducible statistical code, simulation studies and LBW application.

- [Browse the research materials](https://github.com/markus-stein/popind/tree/main/simulation-LBW): simulations, low birth weight and reproduction instructions.
- [Simulation studies (.R)](simulation-LBW/simulations.R) · [Simulation results](https://markus-stein.github.io/popind/simulation-LBW/simulations.html) · [R Markdown source](simulation-LBW/simulations.Rmd).
- [Low birth weight application (.R)](simulation-LBW/low-birth-weight.R) · [LBW results](https://markus-stein.github.io/popind/simulation-LBW/low-birth-weight.html) · [R Markdown source](simulation-LBW/low-birth-weight.Rmd).
- [methods_paper.R](methods_paper.R) loads the shared methods and runs the complete study, using the preserved [original research functions](R/functions_01.R). See the [section guide and submitted reference tables](simulation-LBW/README.md).

### Microcephaly & ZIKV

*Combining Case-Control and Population Data: An Application to Zika-Associated Microcephaly in Brazil*

This paper is presented as a guided epidemiological application, from original-data acquisition to analysis and interpretation.

- Start with the [Zika and microcephaly tutorial](https://markus-stein.github.io/popind/microcephaly-ZIKV/zika.html) · [R Markdown source](microcephaly-ZIKV/zika.Rmd).
- The tutorial follows original-data acquisition, preparation, statistical analysis and interpretation under all six population-information configurations. It reuses the existing functions and presents the reproduced results without rerunning expensive fits during rendering.
- [Browse the supporting materials](https://github.com/markus-stein/popind/tree/main/microcephaly-ZIKV). [application_paper.R](application_paper.R) remains the authoritative full-analysis entry point; see the [section guide and reference results](microcephaly-ZIKV/README.md).

The tutorial links above use the repository's GitHub Pages paths; public deployment has not been checked here. The same rendered HTML and Rmd sources are included in the repository. After downloading, open [index.html](index.html) in a browser to read the tutorials locally.

<a id="start-here"></a>

## Getting started

Download the complete repository using GitHub's **Code → Download ZIP**, or clone it:

```sh
git clone https://github.com/markus-stein/popind.git
cd popind
```

Access requires permission while the repository is private. Open `popind.Rproj` in RStudio; it uses UTF-8 and does not restore or save the workspace automatically. Keep the directory structure intact: the scripts alone are insufficient.

In R, install compatible versions of the required packages before running:

```r
install.packages(c("MASS", "matrixStats", "survey", "gmp", "pkgload", "pdftools", "curl"))
# For rendering the tutorials:
install.packages(c("rmarkdown", "knitr"))
```

Tutorial rendering also requires Pandoc; the renderer detects RStudio's bundled copy. The bundled development-package sources are loaded locally where needed: **installing popind is not required**, and this companion is not a formal package release. Recorded [software versions](reference/software_versions.csv) are provided; they are not a locked environment. The analysis scripts do not install packages.

## Data acquisition and computational reproducibility

Full mode reconstructs analytical data and population margins from the original SINASC 2024 and 2016 archives and the original Zika study's supplementary PDF. Existing local downloads are reused and their identities checked. Automatic acquisition is attempted where supported; manual acquisition remains available when HTTPS or publisher access prevents downloading.

[Data-source instructions](DATA_SOURCES.md) give the original providers, publications, official catalogues, direct URLs, expected filenames, checksums and manual steps. Raw archives, the original supplementary PDF, individual-level transcriptions and private fitted bundles are not redistributed. Source-specific attribution and unresolved redistribution terms are retained; published observations are not presumed confidential.

Run commands from the repository root in a terminal:

| Mode | Purpose |
|---|---|
| `check` | Check installed dependencies and required source paths; no analysis or data download. |
| `fast` | Rebuild and compare outputs using saved numerical results; **not fresh computational reproduction**. |
| `full` | Acquire/reuse original data and execute the existing statistical workflows. Computationally expensive; the default for both scripts. |

```sh
Rscript --vanilla methods_paper.R --mode=check
Rscript --vanilla application_paper.R --mode=check
Rscript --vanilla methods_paper.R --mode=fast --output=generated/paper1_fast_new
Rscript --vanilla application_paper.R --mode=fast --output=generated/paper2_fast_new
```

Start full reproduction only when ready for lengthy computations:

```sh
Rscript --vanilla methods_paper.R
Rscript --vanilla application_paper.R
```

The production simulation count remains **1,000**. For a smaller run, use `--nsim=2` with `methods_paper.R`, or in R set `options(paper1.nsim=2)` before `source("simulation-LBW/simulations.R")`. The first timing checkpoint respects the requested count. Model settings, seeds, sampling and acceptance rules are unchanged; reduced runs are not substitutes for the submitted simulation results. Use a new output directory when changing the count.

SINASC downloads use the R `curl` package with certificate and hostname verification. On Windows, a clean session selects its OpenSSL backend to avoid the observed Schannel failure; Python is not required. If `curl` was already initialised with another backend, restart a clean R session before acquisition. Publisher restrictions may still prevent automatic access to the Zika supplement: follow the existing manual instructions in [DATA_SOURCES.md](DATA_SOURCES.md).

Outputs are generated under `generated/`. Choose new output directories; see `--help` for input-path and resume options. To rebuild the tutorials from saved results without running the full analyses:

```sh
Rscript --vanilla render_site.R
```

<a id="verification-limits-and-data-protection"></a>

**Verified applications:** the 27–28 November 2026 runs reconstructed the original data and executed the production Paper 2 and LBW workflows in R 4.3.1 using the recorded analysis-package versions. All 78 Paper 2 appendix-table ORs and confidence intervals matched the submitted-reference summaries exactly. The nine successful LBW methods reproduced their saved coefficients and SEs exactly; MCrake reproduced the documented infeasibility. This agreement reproduces the reported calculations; it does not establish Monte Carlo accuracy. Rendering still uses the distributed reference objects, not these local generated files.

**Remaining limits:** the full simulation study has not been rerun. The final 2×2×2 replication-level objects have not been recovered, so fast mode preserves their submitted tables and figures. Paper 2 Table B1's restricted-support counting source remains unresolved; its counts must not be regenerated from `table_counts`. The submitted LBW wMCEM interval endpoint is −0.6728; the unchanged computational value is −0.672850117057263. These differences are retained, not forced into agreement. See the [simulation](simulation-LBW/simulations.Rmd), [LBW](simulation-LBW/low-birth-weight.Rmd) and [Zika](microcephaly-ZIKV/zika.Rmd) tutorials for method-specific numerical limitations.

`R/` contains the shared research functions, simulation settings, data preparation and table-building code. Run [simulations.R](simulation-LBW/simulations.R) or [low-birth-weight.R](simulation-LBW/low-birth-weight.R) independently from the RStudio project root. `methods_paper.R` and `application_paper.R` are the analysis entry points. The bundled `R/popind/` development package supplies the functions used by the tutorials and Paper 2; no package installation is required.


## Citation

Use [CITATION.cff](CITATION.cff) for the research companion's citation information. Cite the relevant article when its final bibliographic details are available and the original studies/data providers when using their data. No placeholder DOI or publication information should be cited.

## Licensing

Original R code, executable tutorial examples and website CSS are **GPL-3.0-or-later**. Original tutorial/documentation prose and the favicon are **CC BY 4.0**. See [software licence](LICENSE), [documentation licence](LICENSE-DOCUMENTATION.md), and [licensing and third-party attribution](LICENSING_AND_ATTRIBUTION.md).

These grants exclude the doctoral thesis and accompanying manuscripts as separate works. Third-party materials retain their own terms; academic author credits do not imply joint copyright ownership.
