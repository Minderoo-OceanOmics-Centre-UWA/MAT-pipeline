### R/detect_reference_db.R
#
# A publication is built from either "curated database" FAIRe files or
# "NCBI nt" FAIRe files - never a mix of the two, since the taxonomic
# assignments in the two kinds of file come from different reference
# databases. OceanOmics FAIRe filenames embed the type
# (e.g. "OcOm_2408_16SFishD_asv_curateddb_final_faire_metadata.xlsx" vs
# "OcOm_2408_16SFishD_asv_nt_final_faire_metadata.xlsx").

REFERENCE_DB_CHOICES <- c("Curated database" = "curated", "NCBI nt database" = "nt")

#' @param filename The uploaded file's ORIGINAL name (not its temp path)
#' @return "curated", "nt", or NA_character_ if the name doesn't clearly
#'   say (or says both) - never guessed.
detect_reference_db_from_filename <- function(filename) {
  if (is.null(filename) || is.na(filename) || !nzchar(filename)) return(NA_character_)

  tokens <- strsplit(tolower(sub("\\.[A-Za-z0-9]+$", "", filename)), "[^a-z0-9]+")[[1]]
  is_curated <- any(tokens %in% c("curateddb", "curated"))
  is_nt <- "nt" %in% tokens

  if (is_curated == is_nt) return(NA_character_)
  if (is_curated) "curated" else "nt"
}

# Since 2026-12-04 (user's choice) there is no curated / nt selector: the type
# is read from the file names. A name that says neither is accepted. Only a
# clear mix (some files say curateddb, others nt) is still blocked.

#' @param filenames Original file names (any length)
#' @return "curated", "nt", "mixed", or NA_character_ (no name says either)
detect_reference_db_set <- function(filenames) {
  d <- unique(stats::na.omit(vapply(as.character(unlist(filenames)), detect_reference_db_from_filename, character(1))))
  if (length(d) == 0) return(NA_character_)
  if (length(d) > 1) return("mixed")
  d
}

#' Label for the report / methods: which reference database the files used.
reference_db_label <- function(filenames) {
  d <- detect_reference_db_set(filenames)
  if (is.na(d) || d == "mixed") return("Reference database not stated in file names")
  names(REFERENCE_DB_CHOICES)[REFERENCE_DB_CHOICES == d]
}

FAIRE_FILENAME_EXAMPLE <- "OcOm_2408_16SFishD_asv_curateddb_final_faire_metadata.xlsx"

#' Does an uploaded file name follow the usual OceanOmics naming convention
#' (<project>_<assay name>_asv_<curateddb or nt>_final_faire_metadata.xlsx)?
#' Only used for a friendly reminder - never blocks anything.
#' @return character vector of what differs (empty = follows the convention)
filename_convention_gaps <- function(filename, assay_name = NA_character_) {
  if (is.null(filename) || is.na(filename) || !nzchar(filename)) return(character())
  base <- tolower(sub("\\.[A-Za-z0-9]+$", "", filename))
  tokens <- strsplit(base, "[^a-z0-9]+")[[1]]
  gaps <- character()
  if (!is.null(assay_name) && !is.na(assay_name) && nzchar(trimws(assay_name)) &&
      !tolower(trimws(assay_name)) %in% tokens) {
    gaps <- c(gaps, paste0("it doesn't include the assay name (", trimws(assay_name), ")"))
  }
  if (is.na(detect_reference_db_from_filename(filename))) {
    gaps <- c(gaps, "it doesn't say \"curateddb\" or \"nt\"")
  }
  if (!grepl("faire", base)) gaps <- c(gaps, "it doesn't mention FAIRe")
  gaps
}
