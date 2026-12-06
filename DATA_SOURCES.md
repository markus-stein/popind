# Original data sources

Run commands from the repository root. Both entry points reuse local original
files, otherwise attempt the official download with the R `curl` package. Downloaded data and generated
records stay in Git-ignored directories. Do not change record order or substitute
a different release when an identity check fails. The scripts do not install
packages, disable certificate checks or require Python.

## SINASC 2024: low birth weight

- Provider: Brazilian Ministry of Health / DATASUS.
- [Official SINASC catalogue](https://dadosabertos.saude.gov.br/dataset/sistema-de-informacao-sobre-nascidos-vivos-sinasc).
- [Original CSV archive](https://s3.sa-east-1.amazonaws.com/ckan.saude.gov.br/SINASC/csv/SINASC_2024_csv.zip).
- Local filename: `inputs/raw/SINASC_2024_csv.zip`, containing `SINASC_2024.csv`.
- Required MD5: `45d668372271af50fdb7bdd556be241b`.

For manual acquisition, open the catalogue, select **Nascidos Vivos — 2024**
(the release updated 8 May 2026), and download the original CSV ZIP unchanged.
Place it at the filename above, or supply `--sinasc2024=ZIP` / `SINASC_2024_ZIP`.
An explicitly supplied missing or mismatching archive stops the run.

`methods_paper.R` reconstructs 108,733 eligible singleton births, including 9,187 LBW
cases. The fixed sample has 250 cases and 250 controls, seed 20260916,
Mersenne-Twister / Inversion / Rejection. The script preserves the original
selection criteria, record order, covariate coding and sampling procedure.

## SINASC 2016: microcephaly and ZIKV

- Provider and catalogue: [Ministry of Health / DATASUS](https://dadosabertos.saude.gov.br/dataset/sistema-de-informacao-sobre-nascidos-vivos-sinasc).
- [Original CSV archive](https://s3.sa-east-1.amazonaws.com/ckan.saude.gov.br/SINASC/csv/SINASC_2016_csv.zip).
- Local filename: `inputs/raw/SINASC_2016_csv.zip`, containing `SINASC_2016.csv`.
- Required MD5: `3bd3a62d4e248f70ee803e08290707c3`.

For manual acquisition, select **Nascidos Vivos — 2016** (the release updated
8 May 2026) in the catalogue and retain the original ZIP unchanged. Alternatively
supply `--sinasc2016=ZIP` / `SINASC_2016_ZIP`.

`application_paper.R` retains the eight study maternity units, Pernambuco residents and
births on 15 January–2 May 2016. It checks 9,592 births, maternal-age margins
(4,771; 3,691; 1,130) and 89 Q02 records. Q02 is a sensitivity anchor, not a
verified clinical case count. The assumed population case totals 31/89 and
ZIKV-positive totals 111/223/446/891 are distinct from observed age margins.
No ZIKV population total is assumed for the age-only scenario.

## Original published case-control observations

- [de Araújo et al. (2016)](https://doi.org/10.1016/S1473-3099(16)30318-8).
- [Author manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC7617035/).
- [Original supplementary webappendix](https://ars.els-cdn.com/content/image/1-s2.0-S1473309916303188-mmc1.pdf).
- Local filename: `inputs/raw/de_araujo_2016_mmc1.pdf`.
- Recorded original MD5: `7c3d5eccb797d25bb79e5c5f6ff661bd`.

If automatic access fails, open the publication and select **Supplementary
material / Supplementary webappendix** through the publisher's normal access
route. Obtain the seven-page PDF; Annex Table 1 is on PDF pages 3–6. Supply
`--annex=PDF` / `PAPER2_ANNEX_PDF` if using another local location.

`paper2_read_annex()` extracts the 94 published observations using `pdftools`.
It preserves the reported qualitative laboratory classifications and tissue-PCR
footnote, and excludes stillborn Case 9 to obtain 31 liveborn cases and 62
controls. Unknown layouts or cells stop extraction. There is no local
transcription fallback.

## Access and redistribution

On Windows, a clean R session selects the `curl` package's OpenSSL backend for
HTTPS acquisition. Certificate and hostname verification remain enabled; the
recorded checksums are still required. No Python or system-certificate changes
are needed. The publisher can restrict automatic annex access (HTTP 403); use
the existing publication link and manual Supplementary webappendix instructions
above. The scripts print the same manual acquisition instructions on failure. Use the same original files and check their identities; do not
bypass access restrictions or disable TLS verification. Incomplete `.part` files
are retained for inspection and are not silently overwritten.

Raw archives, the original annex, individual-level transcriptions and derived
records are not redistributed. The observations are published and are not
presumed confidential. Annex-specific redistribution terms remain unresolved;
source-specific rights, attribution and WHO notices are retained in
[LICENSING_AND_ATTRIBUTION.md](LICENSING_AND_ATTRIBUTION.md) and
[the Zika attribution](inputs/paper2/ATTRIBUTION.md).
