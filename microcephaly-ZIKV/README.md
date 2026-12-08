# Microcephaly & ZIKV

*Combining Case-Control and Population Data: An Application to Zika-Associated Microcephaly in Brazil*

## R code and tutorial

- [application_paper.R](../application_paper.R) — Complete statistical analysis.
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

The full analysis can be computationally intensive.

To generate results from saved numerical objects without repeating the full analysis:

```sh
Rscript --vanilla application_paper.R --mode=fast
```

Results are written under `generated/`. Saved numerical results are available in [reference/](../reference/paper2_appendix_20261120/).

## Reproducibility

The tutorial discusses the importance-sampling and inference limitations of the analyses. The submitted restricted-support counts in Table B1 are retained separately because their original counting procedure has not been recovered.

Further information on data acquisition and attribution is available in [DATA_SOURCES.md](../DATA_SOURCES.md).