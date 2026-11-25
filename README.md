# Population and Individual Data: Better Together

Local publication candidate for `markus-stein/popind`, a research companion, not a formal release of the bundled development package. No deployment is claimed.

## Start here

- [Simulations & LBW](simulation-LBW/simulations.html): [Rmd](simulation-LBW/simulations.Rmd), [LBW tutorial](simulation-LBW/low-birth-weight.html), [LBW Rmd](simulation-LBW/low-birth-weight.Rmd), [paper1.R](paper1.R).
- [Microcephaly & ZIKV](microcephaly-ZIKV/zika.html): [Rmd](microcephaly-ZIKV/zika.Rmd), [paper2.R](paper2.R).
- [Data acquisition](DATA_SOURCES.md): official catalogues, direct URLs, manual steps, filenames, checksums and attribution.
- [Licensing and attribution](LICENSING_AND_ATTRIBUTION.md): GPL-3.0-or-later original R code, CC BY 4.0 original documentation, retained third-party terms.

Download/clone the complete repository to retain relative dependencies; downloading an entry-point script alone is insufficient. Open `popind.Rproj`. The project uses UTF-8 and neither restores nor saves the workspace/history automatically.

## Software and execution

Checks use R 4.3.1. Install required packages before execution: MASS, matrixStats, survey, gmp, pkgload and pdftools (and their dependencies). Rendering also needs rmarkdown, knitr and Pandoc; RStudio's bundled Pandoc is detected. Nothing installs packages or disables certificate checks automatically. The bundled `popind/` sources are loaded through pkgload; installation of popind is unnecessary. Recorded versions: [software_versions.csv](verification/software_versions.csv). [Dependency inventory](DEPENDENCIES.csv).

Run from this root directory:

```r
# In RStudio: inexpensive checks / saved-result verification only
system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", "paper1.R", "--mode=check"))
```

```powershell
Rscript --vanilla paper1.R --mode=check
Rscript --vanilla paper2.R --mode=check
Rscript --vanilla paper1.R --mode=fast --output=generated/paper1_fast_new
Rscript --vanilla paper2.R --mode=fast --output=generated/paper2_fast_new
Rscript --vanilla render_site.R
```

Use new output directories; scripts refuse accidental replacement. `check` checks software/source paths only. `fast` uses saved numerical results, never runs the expensive estimators and is not fresh computational reproduction. Paper 1 fast mode rebuilds 4x2/10x2 figures/tables and the saved LBW comparison, preserving final 2x2x2 assets without claiming their numerical regeneration. Paper 2 fast mode rebuilds the four November 20 appendix tables from the 78-row mapping in its record-free summary.

**Full reproduction is expensive and remains unverified end to end.** Both entry points default to full mode without mandatory arguments:

```powershell
Rscript --vanilla paper1.R
Rscript --vanilla paper2.R
# Optional original files, never distributed here:
Rscript --vanilla paper1.R --sinasc2024=inputs/raw/SINASC_2024_csv.zip
Rscript --vanilla paper2.R --sinasc2016=inputs/raw/SINASC_2016_csv.zip --annex=inputs/raw/de_araujo_2016_mmc1.pdf
```

Full mode reconstructs inputs from original sources, runs the existing methods and generates outputs under `generated/`. Preserve its same-run checkpoints; `--resume --output=EXISTING_FULL_DIRECTORY` is available. See `--help`. Do not estimate total runtime from data reconstruction or saved-result checks: the complete simulations/application fits can require days and have not been timed end to end here.

## Structure and numerical scope

- Root `paper1.R` and `paper2.R`: single authoritative entry points.
- `R/functions_01.R`: preserved original statistical functions; do not source wholesale.
- `R_codex/`: existing corrected drivers, selected historical function sources, table builder and administrative I/O. Historical files are parsed for specified functions, not sourced wholesale; their inactive administrative paths are not runtime dependencies.
- `popind/`: preserved development-package functions/documentation. No formal release or successful R CMD check is claimed.
- `simulation-LBW/`, `microcephaly-ZIKV/`: three tutorials, Rmd and HTML.
- `inputs/reference_4x2_10x2/`: synthetic simulation summaries and one losslessly compressed plot-estimate CSV. Ordinary `read.csv()` reads the `.csv.gz` input directly.
- `reference/`: compact record-free fitted summaries, six reference templates and four retained final simulation figure assets.
- `generated/`, `inputs/raw/`: local-only outputs/downloads, ignored by Git.

Paper 1 retains master seed 1234 and the existing family RNG streams, 1,000 accepted replications/scenario and existing 10,000-table proposal settings. LBW reconstruction retains seed 20260916, Mersenne-Twister/Inversion/Rejection, 108,733 births, 9,187 cases and the fixed 250/250 sample. TLBW is not in the public default workflow.

Paper 2 retains all six configurations in order: joint margins (89,31), separate margins (89,31), age only (89,31). Population 9,592; observed maternal-age margins (4,771;3,691;1,130); 31 liveborn cases/62 controls. ZIKV totals 111,223,446,891 are hypothetical sensitivity assumptions only where applicable. Original seeds, retained-table settings and inference conventions remain in the scripts/reference objects. Corrected wMCEM Louis-information uncertainty differs from eMLEb's Monte Carlo variance correction. Shared tables or optimiser convergence do not establish Monte Carlo accuracy; no estimates are replaced or excluded using a new diagnostic threshold.

## Verification limits and data protection

Source-data reconstruction and lightweight saved-result checks do not verify the expensive full workflow. Corrected final 2x2x2 numerical provenance remains unresolved: historical numerical CSVs must not replace corrected final tables. Keep this limitation explicit in any release.

The public inventory excludes national microdata archives, the original annex PDF, individual-level transcriptions, private analytical objects, historical importance banks/checkpoints and local package libraries. Obtain original data using [DATA_SOURCES.md](DATA_SOURCES.md). Published observations are not labelled confidential; the original annex's separate redistribution permission remains unresolved, so it is acquired from its source rather than redistributed. Grouped summaries and synthetic estimator records are distinct from individual-level data.

Git ignores downloads, derived records, checkpoints and generated outputs; review `git status --short` before staging and never force-add excluded data. No ignore rule can prevent deliberate force-adding a private file.

## Website preview

Open [index.html](index.html) locally after rendering. Intended, not yet verified live, URLs:
`https://markus-stein.github.io/popind/simulation-LBW/simulations.html` and
`https://markus-stein.github.io/popind/microcephaly-ZIKV/zika.html`.
No push, deployment, visibility change or Pages enablement is part of this preparation.

The checked R 4.3.1 installation reports locale-startup warnings and some packages built under R 4.3.3. Paper 2 requires `pdftools`/`qpdf` in the reader's own R library. For local assembly validation only, an existing private validation library was supplied externally; that library and its path are not public runtime dependencies. No R package installation was performed.

## Local assembly verification — 25 November 2026

- Both entry-point dependency checks passed (Paper 2 tested with externally supplied existing pdftools/qpdf validation library).
- Both fast modes completed; all nine available LBW saved fit matrices retained their coefficients/SEs. Paper 2 regenerated four appendix tables (20/20/32/6 rows), all 78 rows, with zero OR/CI differences from November 20.
- All 19 distributed R source files and all 37 R Markdown chunks parsed. All three tutorials rendered with Pandoc 3.1.1. The 20 simulation, 15 LBW and 18 Zika HTML result tables match the previous validated rendered tables exactly.
- The six-reference-template alignment test passed and an additional split-table fixture stayed byte-identical.
- Existing original archives were read in place, not copied. Both SINASC MD5s and the annex MD5 matched. LBW reconstruction returned 108,733 births/9,187 cases and 250/250 sampled outcomes, with Ny/Nx/nyx/design exactly equal to the frozen grouped reference. Paper 2 returned 9,592 births, age margins (4,771;3,691;1,130), Q02 count 89 and the 31/62 liveborn sample; all 94 original annex rows and ten fields matched the private validation transcription. No expensive fits, importance draws or simulations ran.
- The decompressed simulation CSV is byte-identical to the original, SHA256 `c11ebee411fe54331a374fb2bf7dc39f67cb388d0bf9bee755f65bb74282ac50`.
- Original/package statistical sources and numerical references were preserved. Paper 1's only function change is its fast-input filename; the legacy selected-source file's only change is its inactive administrative path fallback. No statistical definition was consolidated or replaced.
- Local link and proposed Git-inventory checks passed; eight negative ignore fixtures were protected. Test outputs remain under ignored `generated/`, not in the public inventory. No original data were added to the project.

These checks do not establish full computational reproduction or resolve corrected 2x2x2 numerical provenance. Automatic downloads were not repeated during assembly; verified existing originals were used. R HTTPS/publisher access limitations and manual acquisition instructions remain documented.
