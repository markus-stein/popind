# Original data acquisition and identity verification

Raw downloads, the original supplementary PDF and extracted individual-level data are not distributed. All full-workflow input files must be acquired from their sources. See [README.md](README.md) for commands, dependencies and verification limits. These acquisition procedures preserve the original selections, record order, RNG and sample.

## Paper 1 acquisition — 25 November 2026

The default `Rscript paper1.R` first reuses `--sinasc2024=ZIP` or
`SINASC_2024_ZIP`, then `inputs/raw/SINASC_2024_csv.zip` or the same filename
in the project root. An explicitly supplied missing/mismatching file stops the
run rather than selecting another population. If no file is supplied or cached,
it downloads directly from the official Ministry of Health URL:
https://s3.sa-east-1.amazonaws.com/ckan.saude.gov.br/SINASC/csv/SINASC_2024_csv.zip

Manual acquisition:
1. Open https://dadosabertos.saude.gov.br/dataset/sistema-de-informacao-sobre-nascidos-vivos-sinasc
2. In Dados e Recursos, select **Nascidos Vivos — 2024**, updated 8 May 2026,
   and download the CSV ZIP (not a preliminary year or a reformatted extract).
3. Keep the original ZIP intact, including `SINASC_2024.csv`; do not sort,
   resave or change its record order. Put it in `inputs/raw/`, or supply its
   local path with `--sinasc2024=ZIP` / `SINASC_2024_ZIP`.
4. Run `Rscript paper1.R --mode=check` for software/source dependency checks.
   Run `Rscript paper1.R` only when ready for the expensive full study.

Expected MD5: `45d668372271af50fdb7bdd556be241b`. The official download checked
on 25 November contained 92,289,354 bytes and matched this MD5. The local R 4.3.1
Windows HTTPS transport failed (SSL/Schannel credentials); the same HTTPS source
was downloaded using the validation environment's Python standard library,
without disabling certificate checks. Python is not a public-script dependency.
If R reports an HTTPS failure, use the manual route. Nonempty incomplete `.part`
files are retained for inspection and never silently overwritten. Raw archives
and generated outputs are ignored by Git and must be excluded from release ZIPs.

The raw reader reconstructed 108,733 LBW population births, including 9,187
cases. All 500 sampled individual records, Ny/Nx/nyx, profile order/design, seed
and RNG matched the original frozen object. Population and case-control fit
outputs agreed within 1e-12. Reconstruction took 147.45 seconds on this computer;
this is not a full-study runtime. No IS fits or simulations ran in this check.
No source-data redistribution permission is inferred from successful download.

## Paper 2 acquisition — 25 November 2026

### SINASC 2016
Official catalogue: https://dadosabertos.saude.gov.br/dataset/sistema-de-informacao-sobre-nascidos-vivos-sinasc
Direct original archive: https://s3.sa-east-1.amazonaws.com/ckan.saude.gov.br/SINASC/csv/SINASC_2016_csv.zip

Automatic reuse order: `--sinasc2016=ZIP`, `SINASC_2016_ZIP`, then
`inputs/raw/SINASC_2016_csv.zip` or the same filename in the project root.
Otherwise the official archive is downloaded. Its required MD5 is
`3bd3a62d4e248f70ee803e08290707c3`; a missing/mismatching explicitly supplied
file stops rather than selecting another population. The local original archive
is 107,375,201 bytes and matches this MD5. The official endpoint reports the same
size and modification date 8 May 2026. No replacement archive was substituted.

Manual route: open the catalogue; under Dados e Recursos select **Nascidos Vivos
— 2016** (8 May 2026), download the CSV ZIP unchanged, retaining its original
`SINASC_2016.csv` member, and save it at the expected path above. Alternatively
supply its location using the documented option/environment variable.

### Published original case-control observations
Publication: https://doi.org/10.1016/S1473-3099(16)30318-8
Author manuscript: https://pmc.ncbi.nlm.nih.gov/articles/PMC7617035/
Original supplementary webappendix: https://ars.els-cdn.com/content/image/1-s2.0-S1473309916303188-mmc1.pdf

The automatic route attempts this original PDF URL; anonymous access returned
HTTP 403. The PMC manuscript did not supply a verified alternative annex copy.
Manual route: open the DOI publication page, select **Supplementary material /
Supplementary webappendix**, and obtain the seven-page PDF through the normal
publisher access route. Annex Table 1 occupies PDF pages 3–6. Save it as
`inputs/raw/de_araujo_2016_mmc1.pdf`, or set `PAPER2_ANNEX_PDF` / `--annex=PDF`.
The locally verified original PDF has MD5 `7c3d5eccb797d25bb79e5c5f6ff661bd`;
its content/layout and complete row identities are checked by the extractor.
No paywall, access restriction or certificate check is bypassed.

The pdftools importer reads reported qualitative results, not optical-density
threshold recodings. It distinguishes not collected from not sampled and applies
the published tissue-PCR/stillbirth footnote. All 94 records and ten fields
matched the private original transcription exactly; the latter is never a
fallback input. Excluding stillborn Case 9 leaves the established 31/62 sample.
Unknown layouts/cells stop with an error. pdftools/qpdf are data-import dependencies,
not new statistical methods. Neither package is automatically installed.

The article reports CC BY 3.0 IGO; preserve attribution/original URL and the WHO
non-endorsement/no-logo notice. No separate annex licence is printed. Pending
final annex-specific rights review, the public file list excludes the PDF and
individual-level transcription, plus mixed bundles carrying individual rows.
The observations are already published; no confidentiality restriction is inferred.
Numerical/grouped reference summaries are distributed separately without records.

Both downloads and derived individual-level outputs remain local and Git-ignored.
Manual acquisition is required on systems where the original endpoint or R HTTPS
transport fails. No Python production dependency is introduced.
