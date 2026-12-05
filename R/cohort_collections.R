#' GAMBL cohorts as named collections
#'
#' The curated mapping of GAMBL `cohort` values to the collection names
#' shown to people, e.g. in Lymphopedia's incidence tables. Cohort names are
#' internal and often not meaningful outside the lab; collections group the
#' BC Cancer cohorts together and name the external ones by their source
#' (e.g. `dlbcl_chapuy` is "Broad").
#'
#' @format A data frame with one row per cohort, or per cohort and pathology:
#' \describe{
#'   \item{cohort}{GAMBL cohort, as in the sample metadata.}
#'   \item{pathology}{`NA` for a row that applies to every pathology in the
#'     cohort; otherwise a pathology code, and the row overrides the cohort's
#'     general row for that pathology.}
#'   \item{collection}{The name to show.}
#'   \item{exclude_reason}{`NA`, or why these samples are left out of
#'     collection-level summaries for now.}
#' }
#' @source Curated in `data-raw/cohort_collections.tsv`; built by
#'   `data-raw/cohort_collections.R`.
"cohort_collections"

#' Citations for the studies behind the GAMBL data
#'
#' One row per study in `gambl_mutations.db`'s `sample_study` table (a
#' sample can belong to several), with the study's PubMed ID and its citekey
#' in the lab's bibliography (`morinlab.bib`), so pages and reports built on
#' the data can cite every study whose samples they use.
#'
#' @format A data frame:
#' \describe{
#'   \item{study}{Study name, as in `sample_study$study`.}
#'   \item{pmid}{PubMed ID (as in `sample_study$reference_PMID`).}
#'   \item{citekey}{Citekey in morinlab.bib. `NA` (with `pmid`) for
#'     `GAMBL_unpublished`: local GAMBL samples not yet published.}
#' }
#' @source Curated in `data-raw/study_citations.tsv`; built by
#'   `data-raw/cohort_collections.R`.
"study_citations"

#' The collection, and any default exclusion, of GAMBL cohorts
#'
#' Resolves [cohort_collections] for samples: a row for the cohort and the
#' sample's pathology wins over the cohort's general row, and a cohort with no
#' row is its own collection. Cell-line cohorts (names ending `cell_lines` or
#' `CellLines`) are excluded even without a row, so a new one isn't counted as
#' tumours. Tools that summarise GAMBL patients (Lymphopedia, GAMBLR.chat) leave
#' out samples with an `exclude_reason` by default.
#'
#' @param cohort Cohort names, as in the sample metadata.
#' @param pathology Pathology codes, one per cohort (or one for all); `NA` uses
#'   the cohorts' general rows only.
#'
#' @return A data frame with one row per input: `cohort`, `pathology`,
#'   `collection` and `exclude_reason` (`NA` unless left out by default).
#' @export
#' @examples
#' cohort_collection(c("dlbcl_chapuy", "NCI_DLBCL_Golub", "NCI_DLBCL_Golub"),
#'                   c("DLBCL", "DLBCL", "PMBCL"))
cohort_collection <- function(cohort, pathology = NA_character_) {
  cohort <- as.character(cohort)
  pathology <- rep_len(as.character(pathology), length(cohort))
  map <- GAMBLR.data::cohort_collections
  specific <- map[!is.na(map$pathology), , drop = FALSE]
  general <- map[is.na(map$pathology), , drop = FALSE]
  i <- match(paste(cohort, pathology), paste(specific$cohort, specific$pathology))
  j <- match(cohort, general$cohort)
  collection <- ifelse(!is.na(i), specific$collection[i], ifelse(!is.na(j), general$collection[j], cohort))
  exclude_reason <- ifelse(!is.na(i), specific$exclude_reason[i], general$exclude_reason[j])
  cell_lines <- grepl("(_cell_lines|CellLines)$", cohort)
  exclude_reason[is.na(exclude_reason) & cell_lines] <- "cell lines, not tumours"
  data.frame(cohort = cohort, pathology = pathology, collection = collection, exclude_reason = exclude_reason,
             stringsAsFactors = FALSE)
}
