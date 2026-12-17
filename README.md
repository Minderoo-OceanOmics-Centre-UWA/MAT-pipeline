# MAT pipeline: FAIRe eDNA data to an OBIS-ready Darwin Core Archive

The R pipeline behind the **Multi-Assay Toolkit (MAT)** from the Minderoo OceanOmics Centre at UWA.
It converts eDNA metabarcoding data in [FAIRe](https://fair-edna.github.io/) format into Darwin Core
tables for publishing to [OBIS](https://obis.org/) and [GBIF](https://www.gbif.org/), for one assay or
for several assays run on the same samples.

Prefer a guided web app with no installation? Use MAT online. This repository is for running the
same conversion yourself: on your own computer or server, on a schedule, or inside your own workflow.

## What it produces

- **Event core** (one row per sample: date, coordinates, depth, locality, method), written once
  even when several assays were run on the same samples.
- **One Occurrence extension per assay**: every detected ASV, with read counts
  (`organismQuantity`, `sampleSizeValue` in DNA sequence reads), linked to its sample by `eventID`.
  `occurrenceID` = sample + assay + ASV, so it is unique across the whole archive.
- **One DNA Derived Data extension per assay**: the ASV sequence, primers, PCR and bioinformatics
  details, linked by `occurrenceID`.
- **WoRMS matching** of every scientific name, without guessing: ambiguous and unmatched names are
  listed for review instead of being filled in.
- **OBIS quality checks** with [obistools](https://github.com/iobis/obistools), plus checks of the
  links between files.

Also available as functions (used by the MAT app; see `R/`):

| Function | What it does |
|---|---|
| `build_emof()`, `event_measurements_to_emof()` | Extended Measurement Or Facts (vessel, voyage, measured values) |
| `archive_layout(core_type = "occurrence", ...)` | Reshape the tables into an **Occurrence core** instead of an Event core |
| `build_eml_xml()`, `eml_coverage_from_data()` | Dataset metadata (eml.xml), with coverage taken from the data |
| `validate_faire_files()` | Check the FAIRe workbooks before building |
| `check_dwc_mapping()` | Compare every column with the official GBIF term definitions (`reference/`) |

Negative and positive controls (`samp_category` other than `sample`) are always left out of the
published records.

## Requirements

R 4.3 or later, and these packages:

```r
install.packages(c("readxl", "readr", "dplyr", "tidyr", "tibble", "worrms", "openxlsx", "xml2"))
install.packages("remotes"); remotes::install_github("iobis/obistools")
```

Step 04 needs internet access (it asks WoRMS).

## Run it

1. Clone this repository and put your FAIRe workbooks (one `.xlsx` per assay) in `data/`.
2. Edit `config.R`: your files (`INPUT_FILES`), which projectMetadata column(s) belong to each assay
   (`ASSAY_PROJECT_COLUMN`), and the optional `GEOREFERENCE_SOURCES` and `ASSOCIATED_SEQUENCES_URI`.
   The values in it are the settings for OcOm_2408, as an example.
3. From the repository folder:

```r
source("config.R")
source("scripts/01_build_event_core.R")   # Event core (+ controls kept aside in output/controls/)
source("scripts/02_build_occurrence.R")   # one Occurrence file per assay
source("scripts/03_build_dna_extension.R")# one DNA Derived Data file per assay
source("scripts/04_worms_match.R")        # WoRMS matching; review output/worms_match/
source("scripts/05_qc_checks.R")          # OBIS quality checks
```

Or in one line, for a scheduled job:

```sh
Rscript -e 'source("config.R"); for (s in sort(list.files("scripts", "^0[1-5]_", full.names = TRUE))) source(s)'
```

The tables are written to `output/`. Upload them to an [IPT](https://www.gbif.org/ipt): `Event.csv`
as the Event core, and each Occurrence and DNA Derived Data file as an extension linked by `eventID`.

## Input format notes

- Each FAIRe workbook has the sheets `projectMetadata`, `sampleMetadata`, `experimentRunMetadata`,
  `taxaFinal` and `otuFinal`. `sampleMetadata`, `experimentRunMetadata` and `taxaFinal` have a
  three-row header (requirement level, section, column names); `read_faire_sheet()` handles this.
- The assay files of one publication should describe the same set of physical samples, and must all
  use the same reference database (all curated-database or all NCBI nt files).
- Samples missing from an assay (a sample that failed, ran out or was discarded) stop script 01 by
  default, because they are usually a typo or the wrong file. If they are expected, call
  `build_event_core(..., allow_uneven_samples = TRUE)`: the Event core is built from every sample in
  any file, and each affected sample's `eventRemarks` says which assays it was and wasn't analysed
  with. Missing samples are never filled with zero reads, which would claim "not detected".
  Duplicate sample names, or shared samples whose details differ between files, always stop the build.
- Names are matched to WoRMS, the register OBIS uses. For freshwater or terrestrial data the
  taxonomy step (`R/worms_match.R`) would need another reference, such as the GBIF Backbone.

## Licence and citation

The code in this repository is open source under the MIT licence (see `LICENSE`). The MAT website that runs
this pipeline online is operated by the Minderoo OceanOmics Centre at UWA and is not part of this repository. Please cite:

> Dissanayaka, A. (2026). Multi-Assay Toolkit (MAT): convert multi-assay FAIRe eDNA data into an
> OBIS-ready Darwin Core Archive. Minderoo OceanOmics Centre at UWA.

Bug reports and suggestions are welcome as GitHub issues.
