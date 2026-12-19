# Builds data/cohort_collections.rda and data/study_citations.rda from the curated TSVs beside this script:
#   cohort_collections.tsv  GAMBL cohorts -> the collection names shown to people (Lymphopedia, GAMBLR.chat)
#   study_citations.tsv     the studies in gambl_mutations.db's sample_study table -> PMID and morinlab.bib citekey
# Edit a TSV, then run from the package root:
#   Rscript data-raw/cohort_collections.R
# A row with an empty pathology applies to every pathology in that cohort; a row with a pathology overrides it.
cohort_collections <- utils::read.delim("data-raw/cohort_collections.tsv", colClasses = "character", na.strings = "")
stopifnot(identical(names(cohort_collections), c("cohort", "pathology", "collection", "exclude_reason")),
          !anyNA(cohort_collections$cohort), !anyNA(cohort_collections$collection),
          !anyDuplicated(cohort_collections[, c("cohort", "pathology")]))
save(cohort_collections, file = "data/cohort_collections.rda", compress = "xz")
message("Wrote data/cohort_collections.rda: ", nrow(cohort_collections), " rows")

study_citations <- utils::read.delim("data-raw/study_citations.tsv", colClasses = "character", na.strings = "")
# every study has a PMID and citekey except GAMBL_unpublished (local samples not yet published), shown without one
stopifnot(identical(names(study_citations), c("study", "pmid", "citekey")), !anyNA(study_citations$study),
          !anyNA(study_citations$citekey[study_citations$study != "GAMBL_unpublished"]),
          !anyDuplicated(study_citations$study))
save(study_citations, file = "data/study_citations.rda", compress = "xz")
message("Wrote data/study_citations.rda: ", nrow(study_citations), " rows")
