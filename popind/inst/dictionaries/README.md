# Offline dictionary discovery index

Official source PDF snapshots are retained next to variables.csv and sources.csv.
The registry is a selected-field index, not a complete or year-specific schema.
Official table cells were extracted using pdfplumber; only line wrapping/whitespace
was normalised. Original variable names, text, types, sizes and codes are unchanged.
For SINASC codes are part of the official description, not a separate source column.

sources.csv records source URLs, publisher, snapshot filename, acquisition information,
documentation version where stated, MD5 and SHA256. Blank version/data_years mean
unknown, not universal applicability. The SINASC SHA256 matches the thesis source audit.
The SIM source says updated 07/2025. No microdata were downloaded or packaged.

package_keywords and package_note are additions for discovery and limitations; they
are not official DATASUS labels, definitions, codes or harmonisation decisions.
record_status separates official_dictionary rows from the thesis_field_only ESCMAEAGR2
candidate. paper2_field_inventory.txt preserves only the existing line 177 inventory.
SINASC ESCMAEAGR1 is incomplete in this snapshot (codes 00–02 only); no codes are borrowed
from SIM. Versions of dictionaries and years of microdata must be checked separately.

A later Shiny connection can use the worksheet's covariate concepts as queries, show
all matching candidates and their official text, source/version and package notes in
Population information, and let the researcher explicitly record intended fields.
Local file headers should later be checked against those choices before restrictions
or category construction. No automatic best match, joint margin, education crosswalk,
or worksheet redesign is included here.
