# test_gambl_db.R
#
# Simple, dependency-light sanity checks for a freshly built gambl_mutations.db.
# Run after building the DB (on the GSC side) to confirm the output is usable by
# the GAMBLR.open accessors.
#
# Usage:
#   Rscript data-raw/test_gambl_db.R [OUT_DB]
#
# Exits non-zero if any critical check fails. For a regression check against
# the previous build, run data-raw/compare_bundle_changes.R.

suppressMessages({ library(DBI); library(RSQLite) })

args   <- commandArgs(trailingOnly = TRUE)
db     <- if (length(args) >= 1) args[[1]] else "gambl_mutations.db"

fails <- 0L
check <- function(cond, msg) {
  status <- if (isTRUE(cond)) "PASS" else { fails <<- fails + 1L; "FAIL" }
  cat(sprintf("  [%s] %s\n", status, msg))
}

stopifnot(file.exists(db))
con <- dbConnect(SQLite(), db, flags = SQLITE_RO)
on.exit(dbDisconnect(con))
tbls <- dbListTables(con)
n    <- function(t) dbGetQuery(con, sprintf("SELECT COUNT(*) n FROM %s", t))$n
cols <- function(t) dbListFields(con, t)
builds_in <- function(t) sort(dbGetQuery(con, sprintf("SELECT DISTINCT genome_build g FROM %s", t))$g)

cat("== tables present ==\n")
for (t in c("maf","seg","bedpe","sample_meta","sample_study","variant_pipeline","patient_outcomes","build_info"))
  check(t %in% tbls, sprintf("table %s exists", t))
check(!("ashm" %in% tbls), "table ashm does NOT exist (merged into maf)")

cat("\n== row counts (all > 0) ==\n")
for (t in c("maf","seg","bedpe","sample_meta","sample_study","variant_pipeline","patient_outcomes")) {
  cnt <- if (t %in% tbls) n(t) else 0
  check(cnt > 0, sprintf("%-11s has %d rows", t, cnt))
}

cat("\n== both genome builds present ==\n")
for (t in c("maf","seg","bedpe"))
  if (t %in% tbls)
    check(all(c("grch37","hg38") %in% builds_in(t)),
          sprintf("%-6s has builds: %s", t, paste(builds_in(t), collapse=", ")))

cat("\n== required columns present (what the accessors filter on) ==\n")
req <- list(
  maf   = c("mutation_id","Chromosome","Start_Position","End_Position","Tumor_Sample_Barcode",
            "Pipeline","Hugo_Symbol","Variant_Classification","t_alt_count","genome_build"),
  seg   = c("ID","chrom","start","end","CN","seg_seq_type","cn_pipeline","cn_type","genome_build"),
  bedpe = c("tumour_sample_id","CHROM_A","START_A","CHROM_B","START_B","VAF_tumour","SCORE","FILTER","genome_build"),
  sample_meta = c("sample_id","Tumor_Sample_Barcode","seq_type","study"),
  sample_study = c("sample_id","study","study_id","reference_PMID"),
  variant_pipeline = c("mutation_id","Pipeline"),
  # the columns every released study has (others depend on data-raw/public_outcome_studies.tsv)
  patient_outcomes = c("patient_id","CODE_OS","OS_YEARS")
)
for (t in names(req)) if (t %in% tbls) {
  missing <- setdiff(req[[t]], cols(t))
  check(length(missing) == 0,
        sprintf("%-11s columns present%s", t,
                if (length(missing)) paste0(" (MISSING: ", paste(missing, collapse=", "), ")") else ""))
}

cat("\n== indexes present ==\n")
# NB: idx_maf_gene was asserted here previously but was never actually
# created by write_mutations_db.R (maf has no Hugo_Symbol index -- gene
# queries resolve to a region first, see gambl_mutations_db()'s docs), so
# this check always failed regardless of any other change. Fixed here to
# assert indexes that actually exist.
idx <- dbGetQuery(con, "SELECT name FROM sqlite_master WHERE type='index'")$name
for (i in c("idx_maf_pos","idx_maf_sample","idx_maf_mutation_id",
            "idx_seg_sample",
            "idx_bedpe_sample","idx_bedpe_pos_a","idx_bedpe_pos_b",
            "idx_study_sample","idx_study_study",
            "idx_vp_mutation_id","idx_outcomes_patient"))
  check(i %in% idx, sprintf("index %s", i))

cat("\n== patient_outcomes ==\n")
if ("patient_outcomes" %in% tbls) {
  check(dbGetQuery(con, "SELECT COUNT(*) - COUNT(DISTINCT patient_id) d FROM patient_outcomes")$d == 0,
        "patient_outcomes has one row per patient")
  check(dbGetQuery(con, "SELECT COUNT(*) n FROM patient_outcomes WHERE patient_id NOT IN (SELECT patient_id FROM sample_meta)")$n == 0,
        "every patient_outcomes patient is in sample_meta")
  check(!any(c("sex", "cause_of_death", "hiv_status", "tx_primary") %in% cols("patient_outcomes")),
        "patient_outcomes has no excluded columns (sex, cause_of_death, hiv_status, tx_primary)")
  # outcomes only for the studies in data-raw/public_outcome_studies.tsv, and IPI only where that file releases it
  studies <- read.delim("data-raw/public_outcome_studies.tsv", comment.char = "#", stringsAsFactors = FALSE)
  in_list <- function(x) paste0("('", paste(x, collapse = "','"), "')")
  has_ipi <- "IPI" %in% cols("patient_outcomes")
  print(dbGetQuery(con, paste(
    "SELECT s.study, COUNT(DISTINCT o.patient_id) n_patients",
    if (has_ipi) ", COUNT(DISTINCT CASE WHEN o.IPI IS NOT NULL THEN o.patient_id END) n_with_IPI",
    "FROM patient_outcomes o JOIN (SELECT DISTINCT patient_id, study FROM sample_meta) s",
    "ON s.patient_id = o.patient_id WHERE s.study IN", in_list(studies$study), "GROUP BY s.study")), row.names = FALSE)
  # a patient's outcomes are released through any of their studies, so each must have a sample in one that releases them
  check(dbGetQuery(con, paste("SELECT COUNT(*) n FROM patient_outcomes WHERE patient_id NOT IN",
                              "(SELECT patient_id FROM sample_meta WHERE study IN", in_list(studies$study), ")"))$n == 0,
        "every patient with outcomes has a sample in a study that releases outcomes")
  if (has_ipi) {
    ipi_studies <- studies$study[grepl("IPI", studies$groups)]
    check(dbGetQuery(con, paste("SELECT COUNT(*) n FROM patient_outcomes WHERE IPI IS NOT NULL AND patient_id NOT IN",
                                "(SELECT patient_id FROM sample_meta WHERE study IN", in_list(ipi_studies), ")"))$n == 0,
          "every patient with IPI has a sample in a study that releases IPI")
    check(dbGetQuery(con, "SELECT COUNT(*) n FROM patient_outcomes WHERE IPI IS NOT NULL AND IPI NOT BETWEEN 0 AND 5")$n == 0,
          "IPI is 0-5 where present")
  }
}

cat("\n== pipelines present ==\n")
# Pipeline is normalized to lowercase at write time (see write_mutations_db.R)
# so it can be matched with a plain, indexed equality instead of every query
# needing to wrap the column in LOWER()/tolower().
pipes <- dbGetQuery(con, "SELECT DISTINCT Pipeline p FROM maf")$p
for (p in c("slms-3","publication"))
  check(p %in% pipes, sprintf("Pipeline '%s' present (all: %s)", p, paste(pipes, collapse=", ")))

cat("\n== spot query: MYC locus, grch37, slms-3 returns variants ==\n")
myc <- dbGetQuery(con, "SELECT COUNT(*) n FROM maf WHERE genome_build='grch37'
  AND Chromosome='8' AND Start_Position>128723128 AND Start_Position<128774067
  AND Pipeline='slms-3'")$n
check(myc > 0, sprintf("MYC slms-3 variants found: %d", myc))

cat("\n== build_info counts match actual table counts ==\n")
if ("build_info" %in% tbls) {
  bi <- dbGetQuery(con, "SELECT key, value FROM build_info")
  getbi <- function(k) as.numeric(bi$value[bi$key == k])
  for (t in c("maf","seg","bedpe"))
    check(isTRUE(getbi(paste0("n_", t)) == n(t)),
          sprintf("build_info n_%s == COUNT(%s)", t, t))
  check(isTRUE(getbi("n_variant_pipeline") == n("variant_pipeline")),
        sprintf("build_info n_variant_pipeline == COUNT(variant_pipeline)"))
}


cat("\n== genome coverage includes every curated aSHM region ==\n")
# The regions GAMBLR.chat and Lymphopedia report on (the curated catalogue in inst/extdata/gambl_reference.db) must
# all be ones the bundle pulled every genome mutation for; otherwise they'd show 0% instead of "no data".
check("genome_coverage" %in% tbls, "table genome_coverage exists")
ref_db <- "inst/extdata/gambl_reference.db"
if ("genome_coverage" %in% tbls && file.exists(ref_db)) {
  ref <- dbConnect(SQLite(), ref_db, flags = SQLITE_RO)
  curated <- dbGetQuery(ref, 'SELECT gene, region, chrom, start, "end", build FROM ashm_regions')
  dbDisconnect(ref)
  cov <- dbGetQuery(con, "SELECT genome_build, chrom, start, \"end\" FROM genome_coverage WHERE source = 'aSHM region'")
  for (b in c("grch37", "hg38")) {
    x <- curated[curated$build == b, ]
    cb <- cov[cov$genome_build == b, ]
    inside <- vapply(seq_len(nrow(x)), function(i) any(cb$chrom == sub("^chr", "", x$chrom[i]) &
                                                       cb$start <= x$start[i] & cb$end >= x$end[i]), logical(1))
    check(all(inside), sprintf("%s: all %d curated aSHM regions are in genome_coverage%s", b, nrow(x),
                               if (any(!inside)) paste0(" (missing: ", paste(x$gene[!inside], x$region[!inside],
                                                                            collapse = ", "), ")") else ""))
  }
} else if (!file.exists(ref_db)) {
  cat("  [SKIP] run from the GAMBLR.data root to compare against inst/extdata/gambl_reference.db\n")
}

cat(sprintf("\n==== %s: %d check(s) failed ====\n", if (fails==0) "ALL PASSED" else "FAILURES", fails))
if (fails > 0) quit(status = 1)
