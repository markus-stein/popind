# Microcephaly & ZIKV

*Combining Case-Control and Population Data: An Application to Zika-Associated Microcephaly in Brazil*

## R code and tutorial

- [application_paper.R](../application_paper.R) — Latest cleaned complete analysis (one authoritative copy at the repository root, not duplicated in this folder).
- [R/](../R/) — Statistical functions.
- [Tutorial (HTML)](zika.html) | [R Markdown](zika.Rmd)

Follow the [installation instructions](../README.md) and run the commands from the project root.

## Data sources

### SINASC 2016

Population data are obtained from the Brazilian Ministry of Health.

- [Official database](https://dadosabertos.saude.gov.br/dataset/sistema-de-informacao-sobre-nascidos-vivos-sinasc)
- [Download SINASC 2016](https://s3.sa-east-1.amazonaws.com/ckan.saude.gov.br/SINASC/csv/SINASC_2016_csv.zip)

The original data are downloaded automatically. Alternatively, download the ZIP file manually and save it as:

`inputs/raw/SINASC_2016_csv.zip`

### Case-control study

Individual-level data are obtained from Annex Table 1 of the supplementary material published by de Araújo et al. (2016).

- [Original article](https://doi.org/10.1016/S1473-3099(16)30318-8)
- [Supplementary material](https://ars.els-cdn.com/content/image/1-s2.0-S1473309916303188-mmc1.pdf)

If automatic downloading is restricted, obtain the seven-page supplementary PDF through the publisher's website and save it as:

`inputs/raw/de_araujo_2016_mmc1.pdf`

The R code extracts the individual observations from PDF pages 3–6.

## Statistical analysis

```sh
Rscript --vanilla application_paper.R
```

The script prepares the original data and performs the analyses under three settings:

- Complete joint population margins.
- Separate population margins.
- Maternal-age margin only.

Both population case totals, 89 and 31, are retained in each setting. The four assumed ZIKV-positive totals are 111, 223, 446 and 891 wherever a ZIKV margin is supplied; these are sensitivity assumptions, not observed SINASC totals. The reconstructed population has 9,592 live births and the analysis sample has 31 cases and 62 controls.

The full analysis can be computationally intensive. To check dependencies without downloading data or fitting models:

```sh
Rscript --vanilla application_paper.R --mode=check
```

To generate results from saved numerical objects without repeating the full analysis:

```sh
Rscript --vanilla application_paper.R --mode=fast
```

Results are written under `generated/`. Saved numerical results are available in [reference/](../reference/paper2_appendix_20261120/).

## Reproducibility

The bundled development package is loaded from `R/popind`; an older installed package is not required. Shared research functions and the existing extension/table drivers are under `R/`. Fast mode and tutorial rendering use the distributed November 20 numerical summary. They do not execute the full analysis. Earlier application reproduction does not verify the latest cleaned script end to end.

The tutorial discusses the importance-sampling and inference limitations of the analyses. The submitted restricted-support counts in Table B1 are retained separately because their original counting procedure has not been recovered.

Further information on data acquisition and attribution is available in [DATA_SOURCES.md](../DATA_SOURCES.md).