# Attribution and source notices — Paper 2 data

## Original published observations

The private validation file inputs/paper2/published_case_control_94.csv is a manual transcription of Annex
Table 1 accompanying de Araujo et al. (2016), "Association between Zika virus
infection and microcephaly in Brazil, January to May, 2016: preliminary report
of a case-control study", Lancet Infectious Diseases 16(12), 1356–1363.
Original article: https://doi.org/10.1016/S1473-3099(16)30318-8
Original supplementary webappendix:
https://ars.els-cdn.com/content/image/1-s2.0-S1473309916303188-mmc1.pdf
Article rights notice:
https://portalcievs.saude.pe.gov.br/docs/Associa%C3%A7%C3%A3o_entre_a_infec%C3%A7%C3%A3o_pelo_v%C3%ADrus_Zika_e_microcefalia.pdf

The article states Creative Commons Attribution 3.0 IGO:
https://creativecommons.org/licenses/by/3.0/igo/
Retain the original credit, source URL and licence notice. Do not imply WHO
endorsement of any organisation, product or service; the WHO logo must not be
used. This notice records the source terms; it does not relicense that material
under the licence for our R code or tutorial prose.

The local seven-page supplementary webappendix was inspected on 22 November
2026. Its cover identifies the same DOI and says it was supplied by the authors;
no separate copyright/licence restriction was found. The article's open licence
is the available rights evidence; the annex does not print an independent grant.
The observations were already published; no confidentiality restriction was
established. The id column is the published record label, not a newly supplied
patient identifier. The original article/annex PDFs are linked, not mirrored.

## Our transcription and analytical derivations

The CSV is a transcription, not a new clinical dataset. It retains the published
32 cases and 62 controls. liveborn_case_control_93.csv excludes stillborn Case 9
and adds the analytical congenital-ZIKV indicator and maternal-age coding used
in application_paper.R, leaving 31 cases and 62 controls. Identify these transformations
when reusing the analytical file; do not attribute the derived coding to the
original authors. The embedded copy has been removed from the public application_paper.R. Retained private
fitted bundles have the same provenance; neither they nor individual CSVs are
selected for the public release pending final annex-specific rights review. Original source terms are retained.

## Reconstructed population information

population_age_margin.csv contains aggregate SINASC-derived maternal-age counts
(4771, 3691, 1130), totalling 9592 live births. Source: Brazilian Ministry of
Health, DATASUS/SINASC, 2016 release; filtering and provenance in DATA_SOURCES.md.
https://dadosabertos.saude.gov.br/dataset/sistema-de-informacao-sobre-nascidos-vivos-sinasc

hypothetical_joint_margins.csv contains our proportional age-by-ZIKV sensitivity
allocations for assumed positive totals 111, 223, 446 and 891. These are
reconstructed/hypothetical quantities, not infection totals observed in SINASC
or supplied by de Araujo et al. The N1=31 and N1=89 values are analysis assumptions.
Our additional author-owned documentation is CC BY 4.0 and our reconstruction
code GPL-3.0-or-later. These grants do not replace third-party source rights.

The repository contains no national SINASC microdata or frozen LBW/TLBW
record-level extracts. Unresolved SINASC resource-specific redistribution terms
remain distinct from the cost or completeness of computational verification.

## Current public selection — 25 November 2026
The original PDF and individual-level CSV transcriptions are not distributed.
The public script reconstructs from a locally acquired original annex and never
falls back to private records. The record-free public summary contains grouped
counts and unchanged November 20 numerical/status rows only. This policy does
not classify the published observations as confidential or change source licences.
