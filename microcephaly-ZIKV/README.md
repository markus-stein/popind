# Microcephaly & ZIKV

Supporting material for *Combining Case-Control and Population Data: An Application to Zika-Associated Microcephaly in Brazil*.

Start with the **[Zika and microcephaly tutorial](https://markus-stein.github.io/popind/microcephaly-ZIKV/zika.html)** ([R Markdown source](zika.Rmd)). It follows acquisition of the original SINASC archive and published supplementary PDF, extraction and preparation of the sample, construction of population margins, statistical analysis and interpretation.

The tutorial covers joint margins, separate margins and maternal-age margin only, each with population case totals 89 and 31. It distinguishes observed age margins from hypothetical ZIKV sensitivity margins and reuses existing research functions rather than implementing alternative estimators.

- [application_paper.R](../application_paper.R): authoritative full-analysis script called from the repository root.
- [Data acquisition](../DATA_SOURCES.md).
- [Reference results](../reference/paper2_appendix_20261120/tables/paper2_public_summary.rds).
- [Execution instructions and computational limits](../README.md).

Use `Rscript --vanilla application_paper.R --mode=check` for dependency checks; `--mode=fast` regenerates tables from saved results. `Rscript --vanilla application_paper.R` acquires/reuses the original data and executes all six configurations, including expensive fits. The tutorial explains both automatic and manual acquisition and the existing functions' inputs and outputs.

Rendering uses the distributed numerical summary and one short deterministic fit. It does not run the production analysis. The full application was reproduced on 27 November 2026: all 78 table ORs and confidence intervals matched the submitted-reference summaries exactly. The documented importance-sampling limitations remain. Open [index.html](../index.html) to read the HTML tutorial locally; GitHub Pages deployment is independent of analytical reproduction.
