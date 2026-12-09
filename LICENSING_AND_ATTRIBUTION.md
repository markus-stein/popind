# Licensing and attribution

These grants cover the original materials identified below, subject to retained
third-party notices and the scope exclusions.

## Scope

These licences apply only to the original software and documentation expressly identified in this repository. The doctoral thesis and accompanying manuscripts, as separate works, are not covered by these licences. Third-party materials remain subject to their original licensing terms.

## Author-owned R code: GPL-3.0-or-later

Copyright Markus Stein, for the original code contributions owned by him.
Author-owned R code in simulation-LBW/methods_paper.R, microcephaly-ZIKV/zika.R, R/,
R/popind/R/, render_site.R and executable tutorial examples is free
software: you may redistribute it and/or modify it under the GNU General Public
License as published by the Free Software Foundation, either version 3 of the
License, or (at your option) any later version. It is distributed without any
warranty, including the implied warranties of merchantability or fitness for a
particular purpose. See [LICENSE](LICENSE) for the complete GPL version 3 text.
The publication copy of R/popind/DESCRIPTION states License: GPL (>= 3).
Original source notices and credits are retained; this grant covers only
contributions for which the author can grant rights.

## Author-owned documentation: CC BY 4.0

Original tutorial/documentation prose is licensed under CC BY 4.0; see
[LICENSE-DOCUMENTATION.md](LICENSE-DOCUMENTATION.md). R code inside Rmd/HTML
follows the code licence above. Do not apply the documentation licence to
third-party data, quotations, library code or retained notices.

## Original website assets and academic credits

The original `site.css` is licensed under GPL-3.0-or-later. The original
`favicon.svg` is licensed under CC BY 4.0. Inspection found only authored CSS
rules and a simple original vector mark, with no embedded third-party images,
font files, imports or incompatible notices. This classification does not
relicense the libraries embedded by R Markdown, or third-party contributions
identified subsequently.

The unmodified official CC BY 4.0 badge is stored as `cc-by-4.0.png` for offline
use as a licence indicator. Source:
https://licensebuttons.net/l/by/4.0/88x31.png
It remains a Creative Commons licence mark, not an author-owned illustration
covered by the favicon grant. It is used to identify the documentation licence;
no Creative Commons endorsement is implied. See https://creativecommons.org/policies/.

Markus Stein and Vanessa Bielefeldt Leotti are academic author credits for the
research companion. These credits do not imply joint copyright ownership.
Existing ownership qualifications and third-party exceptions remain applicable.

## Published Zika data and our derivations

See [Paper 2 attribution](inputs/paper2/ATTRIBUTION.md). The article states
CC BY 3.0 IGO. The inspected seven-page annex identifies the same DOI and has no
separate rights restriction; it does not print an independent licence grant.
Preserve source credit, original URL, licence/WHO non-endorsement/no-logo notice,
and identify the transcription, stillbirth exclusion and derived analytical
coding. Published observations are distinct from our hypothetical infection
margins, SINASC aggregate counts and author-owned reconstruction code.
Original article: https://doi.org/10.1016/S1473-3099(16)30318-8
Annex: https://ars.els-cdn.com/content/image/1-s2.0-S1473309916303188-mmc1.pdf
Licence: https://creativecommons.org/licenses/by/3.0/igo/

## SINASC and prepared analytical summaries

DATASUS/Ministry of Health is credited for 2016 and 2024 SINASC source data.
Official catalogue: https://dadosabertos.saude.gov.br/dataset/sistema-de-informacao-sobre-nascidos-vivos-sinasc
The catalogue's site-wide CC BY-ND 3.0 notice does not establish the national
resource-specific terms for redistributing recoded record extracts. The
record-containing bundles and national ZIPs remain excluded. This is not a
finding that the source is confidential. Readers obtain the original release
from the official source and reconstruct the fixed samples locally.

LBW_public_summary.rds packages only existing grouped input counts/designs,
finite-population reference coefficients, saved fit matrices and diagnostics.
It contains no individual-record table, fitted model data or TLBW sample. The
grouped counts were already displayed in the existing public tutorial; no new
estimation was performed. Source provenance is retained; the code/documentation
grants do not purport to relicense national microdata. See DATA_SOURCES.md.

## Third-party software and documentation

Installed packages retain their own licences; versions/terms are recorded in
reference/software_versions.csv (software versions); licence declarations are available from each installed package. MASS and survey declare
GPL-2 or GPL-3, gmp GPL >=2, pkgload/rmarkdown GPL-3, knitr GPL and matrixStats
Artistic-2.0. These dependency declarations show no identified incompatibility
with GPL-3 distribution of our R code; they are not relicensed or vendored here.
Existing comments, citations and any third-party source notices remain intact.
No incompatible explicit source licence was identified by the focused scan;
this is not a claim of exhaustive historical authorship clearance.

Generated HTML retains the embedded R Markdown/Bootstrap/jQuery library notices
and their original terms (including MIT notices); these are not covered by the
author's CC BY grant. Official SINASC/SIM dictionary PDFs are not mirrored:
- https://prefeitura.sp.gov.br/documents/d/saude/dicionario_de_dados_sinasc
- https://svs.aids.gov.br/daent/cgiae/coesv/sistemas-informacao/sim/documentacao/dicionario-de-dados-SIM-tabela-DO.pdf
The source/licence of any third-party
fragment discovered later must be preserved and resolved before distributing it.

## Paper 2 data distribution
Pending final annex-specific redistribution review, the original supplementary
PDF, individual-level transcriptions, mixed model/data bundles and national raw
archives are excluded from the proposed public file list. Original files remain
unchanged privately. The new source-based importer and record-free numerical
summary do not change the article's licence or imply that published observations
are confidential. Acquisition/extraction instructions are in DATA_SOURCES.md.

## Original submitted simulation figure panels

The 32 original synthetic-simulation source PDFs indexed in
[the figure inventory](reference/paper1_current_20261119/simulation/figures/README.md)
are included as original research illustrations under CC BY 4.0. Their original
R-generating code retains GPL-3.0-or-later. They are simulation plots, not raw
SINASC records, published Zika observations, thesis pages or manuscript PDFs.
PDF/font metadata are retained; third-party notices remain applicable. This
classification does not infer joint copyright ownership from academic credits.
