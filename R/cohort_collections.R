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
