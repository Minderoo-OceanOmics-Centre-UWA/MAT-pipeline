### R/occurrence_core.R
#
# Optional Occurrence-core layout (added 2026-12-04, user's request).
#
# MAT always BUILDS an Event core + per-assay Occurrence / DNA Derived Data
# extensions (see CLAUDE.md - that stays the internal model and the default
# output). When the user picks "Occurrence core" in Step 1, the finished
# tables are reshaped here, at the very end, into the other layout OBIS
# accepts for DNA-derived data (manual.obis.org/dna_data):
#
#   Occurrence core (one file per assay, all mapped to the same core in the IPT)
#     = every detection, with its sample's Event fields (date, coordinates,
#       depth, locality, protocol, ...) copied onto the row
#       +-- occurrenceID --> DNA Derived Data extension (one file per assay)
#       +-- occurrenceID --> eMoF extension (optional)
#
# Consequences, all shown to the user in Step 1 / Step 7:
# - No Event.csv: a sample with no detections has no row anywhere.
# - Sample-level eMoF facts (vessel, voyage, filters, ...) must be linked to
#   an occurrenceID, so they are repeated for every detection of that sample.
# - The Event core's sampleSizeValue/Unit (amount of water or sediment
#   sampled) would clash with the Occurrence's sampleSizeValue/Unit (total
#   DNA sequence reads, which OBIS needs for relative abundance), so the
#   sample amount moves to an eMoF row ("Sample size") instead of being lost.
# - occurrenceID is already unique across all assays (sample + assay + ASV).
#
# Pure functions; no Shiny. Doing it here (not in the builders) keeps the
# Event-core output byte-identical to before.

CORE_TYPE_CHOICES <- c("Event core (recommended)" = "event", "Occurrence core" = "occurrence")

EMOF_SAMPLE_SIZE_TYPE    <- "Sample size"
EMOF_SAMPLE_SIZE_TYPE_ID <- "https://w3id.org/mixs/0000001"   # MIxS samp_size

normalise_core_type <- function(x) {
  if (is.null(x) || length(x) == 0 || is.na(x) || !x %in% CORE_TYPE_CHOICES) "event" else x
}

.filled <- function(x) !is.na(x) & nzchar(trimws(as.character(x)))

#' Reshape an Event-core build into an Occurrence-core layout.
#'
#' @param event_core Event core data frame (one row per sample)
#' @param occurrence_tables Named list of per-assay Occurrence tables (final, after taxonomy review)
#' @param dna_tables Named list of per-assay DNA Derived Data tables (final)
#' @param emof eMoF table keyed by eventID (may be NULL)
#' @return list(occurrence, dna, emof, notes = list of counts used in the UI / methods text)
as_occurrence_core <- function(event_core, occurrence_tables, dna_tables, emof = NULL) {
  event_core <- as.data.frame(event_core, stringsAsFactors = FALSE)

  # Sample amount -> eMoF (see header). Only when it is actually filled in.
  sample_size_emof <- NULL
  if ("sampleSizeValue" %in% names(event_core) && any(.filled(event_core$sampleSizeValue))) {
    keep <- .filled(event_core$sampleSizeValue)
    unit <- if ("sampleSizeUnit" %in% names(event_core)) as.character(event_core$sampleSizeUnit[keep]) else NA_character_
    sample_size_emof <- data.frame(
      eventID = event_core$eventID[keep], occurrenceID = NA_character_,
      measurementType = EMOF_SAMPLE_SIZE_TYPE, measurementTypeID = EMOF_SAMPLE_SIZE_TYPE_ID,
      measurementValue = as.character(event_core$sampleSizeValue[keep]), measurementValueID = NA_character_,
      measurementUnit = unit, measurementUnitID = NA_character_, stringsAsFactors = FALSE)
  }
  event_fields <- event_core[, setdiff(names(event_core), c("sampleSizeValue", "sampleSizeUnit")), drop = FALSE]

  occ_out <- list()
  for (a in names(occurrence_tables)) {
    occ <- as.data.frame(occurrence_tables[[a]], stringsAsFactors = FALSE)
    shared <- setdiff(intersect(names(occ), names(event_fields)), "eventID")
    ev <- event_fields[match(occ$eventID, event_fields$eventID), setdiff(names(event_fields), "eventID"), drop = FALSE]
    # A column in both (e.g. one added from FAIRe in Step 3): the detection's
    # own value wins, the sample's fills the gaps.
    for (col in shared) {
      occ[[col]] <- ifelse(.filled(occ[[col]]), as.character(occ[[col]]), as.character(ev[[col]]))
    }
    ev <- ev[, setdiff(names(ev), shared), drop = FALSE]
    lead <- intersect(c("occurrenceID", "eventID"), names(occ))
    out <- cbind(occ[, lead, drop = FALSE], ev, occ[, setdiff(names(occ), lead), drop = FALSE])
    rownames(out) <- NULL
    occ_out[[a]] <- out
  }

  # DNA Derived Data links to the core's id (occurrenceID); its eventID column
  # was only there to link to an Event core.
  dna_out <- lapply(dna_tables, function(d) d[, setdiff(names(d), "eventID"), drop = FALSE])

  # eMoF: per-sample rows become one row per detection of that sample.
  emof_all <- dplyr::bind_rows(Filter(Negate(is.null), list(emof, sample_size_emof)))
  emof_out <- NULL
  n_events_without_detections <- 0L
  if (nrow(emof_all) > 0) {
    links <- dplyr::bind_rows(lapply(occurrence_tables, function(o) data.frame(eventID = o$eventID, occ_id = o$occurrenceID, stringsAsFactors = FALSE)))
    per_occ   <- emof_all[.filled(emof_all$occurrenceID), , drop = FALSE]
    per_event <- emof_all[!.filled(emof_all$occurrenceID), , drop = FALSE]
    n_events_without_detections <- length(setdiff(unique(per_event$eventID), links$eventID))
    expanded <- dplyr::inner_join(per_event, links, by = "eventID", relationship = "many-to-many")
    expanded$occurrenceID <- expanded$occ_id
    expanded$occ_id <- NULL
    emof_out <- dplyr::bind_rows(per_occ, expanded)
    order_ids <- links$occ_id
    emof_out <- emof_out[order(match(emof_out$occurrenceID, order_ids)), , drop = FALSE]
    emof_out <- emof_out[, c("occurrenceID", setdiff(names(emof_out), c("occurrenceID", "eventID"))), drop = FALSE]
    rownames(emof_out) <- NULL
  }

  all_occ_events <- unique(unlist(lapply(occurrence_tables, function(o) o$eventID), use.names = FALSE))
  list(
    occurrence = occ_out,
    dna = dna_out,
    emof = emof_out,
    notes = list(
      samples_total            = nrow(event_core),
      samples_without_records  = sum(!event_core$eventID %in% all_occ_events),
      sample_size_moved        = !is.null(sample_size_emof),
      emof_rows_event_layout   = if (is.null(emof) && is.null(sample_size_emof)) 0L else nrow(emof_all),
      emof_rows                = if (is.null(emof_out)) 0L else nrow(emof_out),
      emof_events_dropped      = n_events_without_detections
    )
  )
}

#' The tables as they will be written to the archive, for either layout.
#' @return list(core_type, event (NULL for Occurrence core), occurrence, dna, emof, notes)
archive_layout <- function(core_type, event_core, occurrence_tables, dna_tables, emof = NULL) {
  core_type <- normalise_core_type(core_type)
  if (core_type == "event") {
    return(list(core_type = "event", event = event_core, occurrence = occurrence_tables,
                dna = dna_tables, emof = emof, notes = list()))
  }
  oc <- as_occurrence_core(event_core, occurrence_tables, dna_tables, emof)
  list(core_type = "occurrence", event = NULL, occurrence = oc$occurrence, dna = oc$dna, emof = oc$emof, notes = oc$notes)
}

#' Occurrence-core link checks: every extension row must point at a core row.
#' @return list(dna_missing = named list of orphan occurrenceIDs per assay, emof_missing = character())
check_occurrence_core_links <- function(layout) {
  core_ids <- unlist(lapply(layout$occurrence, function(o) o$occurrenceID), use.names = FALSE)
  list(
    dna_missing  = lapply(layout$dna, function(d) setdiff(d$occurrenceID, core_ids)),
    emof_missing = if (is.null(layout$emof)) character() else setdiff(layout$emof$occurrenceID, core_ids)
  )
}

# Methods sentence for eml.xml, so data users know how the dataset is laid out.
core_type_method_note <- function(core_type, notes = list()) {
  if (normalise_core_type(core_type) != "occurrence") return(NULL)
  paste0(
    "The dataset is published as an Occurrence core: each record is one DNA sequence (ASV) detected in one sample by one assay, ",
    "with the sample's date, position and collection details repeated on the record. DNA sequence, primer and PCR details are in the ",
    "DNA Derived Data extension, linked by occurrenceID.",
    if (isTRUE(notes$emof_rows > 0)) " Sample-level facts in the extendedMeasurementOrFact extension are repeated for every record from that sample." else "",
    if (isTRUE(notes$sample_size_moved)) " The amount of water or sediment sampled is given there as \"Sample size\", because sampleSizeValue on each record holds the total number of DNA sequence reads in the sample." else "",
    if (isTRUE(notes$samples_without_records > 0)) paste0(" ", notes$samples_without_records, " sample(s) had no detections and therefore have no records.") else ""
  )
}
