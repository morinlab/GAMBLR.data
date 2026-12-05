# write_mutations_db.R
#
# Reusable build-time helper: given the in-memory `sample_data` list (as
# assembled by data-raw/assemble_bundled_data.R), write the normalized
# `gambl_mutations.db` SQLite database with indexes matching the GAMBLR.open
# accessors. This is the ONGOING path that replaces bundling `sample_data.rda`:
#   assemble_bundled_data.R  ->  sample_data (in memory)  ->  write_mutations_db()
#
# `source()` this file (it defines the function; it does not run anything).
# Requires the DBI and RSQLite packages (Imports of GAMBLR.data).

write_mutations_db <- function(sample_data,
                               out_db = "gambl_mutations.db",
                               builds = c("grch37", "hg38"),
                               source_desc = "assemble_bundled_data.R") {
  stopifnot(is.list(sample_data), !is.null(sample_data$meta))

  if (file.exists(out_db)) file.remove(out_db)
  con <- DBI::dbConnect(RSQLite::SQLite(), out_db)
  on.exit(DBI::dbDisconnect(con))
  # speed up the bulk load
  DBI::dbExecute(con, "PRAGMA journal_mode = OFF")
  DBI::dbExecute(con, "PRAGMA synchronous = OFF")

  # sample metadata (single table, no genome build). reference_PMID is
  # dropped here -- it's single-valued (one row per sample) and can't
  # correctly represent a sample belonging to more than one study (each with
  # its own PMID); sample_study is the source of truth for that now.
  sample_meta_out <- as.data.frame(sample_data$meta)
  sample_meta_out$reference_PMID <- NULL
  DBI::dbWriteTable(con, "sample_meta", sample_meta_out, overwrite = TRUE)

  # sample_study: many-to-many bridge table (sample_id, study) replacing the
  # old inline Study column on maf rows -- guarded so older sample_data
  # objects that predate this table (e.g. via the legacy .rda adapter) don't
  # hard-crash a build that simply won't have cohort-membership data.
  n_sample_study <- 0L
  if (!is.null(sample_data$sample_study) && nrow(sample_data$sample_study)) {
    DBI::dbWriteTable(con, "sample_study", as.data.frame(sample_data$sample_study),
                      overwrite = TRUE)
    n_sample_study <- nrow(sample_data$sample_study)
  }

  # patient_outcomes: one row per patient (outcome columns whitelisted in data-raw/public_outcome_columns.txt);
  # guarded like sample_study so sample_data objects without it still build
  n_patient_outcomes <- 0L
  if (!is.null(sample_data$patient_outcomes) && nrow(sample_data$patient_outcomes)) {
    DBI::dbWriteTable(con, "patient_outcomes", as.data.frame(sample_data$patient_outcomes), overwrite = TRUE)
    n_patient_outcomes <- nrow(sample_data$patient_outcomes)
  }

  # genome_coverage: where the bundle has every mutation of each genome (curated aSHM regions and padded lymphoma
  # gene windows), one row per region and build; lets tools tell "no mutation" from "no data". Guarded like the others.
  n_genome_coverage <- 0L
  if (!is.null(sample_data$genome_coverage) && nrow(sample_data$genome_coverage)) {
    DBI::dbWriteTable(con, "genome_coverage", as.data.frame(sample_data$genome_coverage), overwrite = TRUE)
    n_genome_coverage <- nrow(sample_data$genome_coverage)
  }

  # Natural mutation-call key, reused from GAMBLR.open::get_ssm_by_region()
  # (which already applies the same distinct() at read time) as a write-time
  # safety net: no cohort-specific pull block should ever again be able to
  # introduce duplicate mutation rows for a sample that's pulled more than
  # once, regardless of the reason.
  # maf_seq_type is part of the key so a genome-called and capture-called
  # mutation for the same sample that happen to land on the same
  # position/allele stay two distinct rows instead of collapsing into one --
  # Publication-pipeline rows don't carry a per-row seq_type, so it's filled
  # from the sample metadata below before dedup -- left as NA it would never
  # match the SLMS-3 call of the same variant, which defeats the merge into
  # one row with both pipelines in variant_pipeline.
  dedup_keys <- list(
    maf = c("Tumor_Sample_Barcode", "Chromosome", "Start_Position", "End_Position", "Tumor_Seq_Allele2", "maf_seq_type")
  )

  # variant_pipeline: many-to-many bridge table (mutation_id, Pipeline), same
  # pattern as sample_study (sample_id, study). A single Pipeline column on
  # maf can only hold one value per variant, but the same real mutation
  # can legitimately be produced by more than one pipeline (e.g. a cohort's
  # own published/curated maf and our independent SLMS-3 recall both calling
  # the same position) -- when that happens the dedup below collapses them
  # to one row, silently making the call invisible to a tool_name-filtered
  # query for the other pipeline even though the variant itself is still
  # fully present in the table. Captured here, before dedup, so no
  # pipeline's claim to a variant is ever lost regardless of which row
  # "wins" as maf's single representative copy.
  #
  # mutation_id is a surrogate integer key assigned to each deduped maf
  # row (unique across both genome builds), and variant_pipeline references
  # it as a plain foreign key instead of repeating the 5-column natural key
  # on every row. Matching pre-dedup pipeline claims back to their surviving
  # row still requires the natural key -- that cost doesn't disappear, it
  # just moves here, to a one-time write-time join, instead of every
  # read-time query in get_ssm_from_db() having to join on a 5-column
  # composite (two of them text) instead of a single indexed integer column.
  # (No elem column here -- that only ever existed to disambiguate maf's and
  # ashm's independent mutation_id spaces; maf and ashm were merged into one
  # table with one mutation_id sequence, so there's nothing left to
  # disambiguate.)
  variant_pipeline_rows <- list()

  # SQLite has no enum type: the pipeline names are TEXT, held to the known values by a CHECK constraint (so a new
  # source with, say, "SLMS3" fails the write instead of quietly becoming a third pipeline). dbWriteTable() can't add
  # constraints, so these tables are created from DBI's own CREATE TABLE statement with the CHECKs appended.
  allowed_pipelines <- c("slms-3", "publication")
  pipeline_check <- sprintf('CHECK ("Pipeline" IN (%s))', paste0("'", allowed_pipelines, "'", collapse = ", "))
  stop_unknown_pipelines <- function(x, what) {
    bad <- setdiff(unique(x$Pipeline), allowed_pipelines)
    if (length(bad)) stop(what, ": unknown Pipeline value(s) ", paste(bad, collapse = ", "), "; allowed: ",
                          paste(allowed_pipelines, collapse = ", "), call. = FALSE)
  }
  create_with_checks <- function(name, x, checks) {
    sql <- as.character(DBI::sqlCreateTable(con, name, x[0, , drop = FALSE], row.names = FALSE))
    sql <- sub("\\)\\s*$", paste0(",\n  ", paste(checks, collapse = ",\n  "), "\n)"), sql)
    DBI::dbExecute(con, sql)
  }

  # genome-build-stamped frames; append per build to keep peak memory low
  write_element <- function(elem) {
    first <- TRUE
    total <- 0L
    dk <- dedup_keys[[elem]]
    next_id <- 1L
    for (b in builds) {
      x <- sample_data[[b]][[elem]]
      if (is.null(x) || !nrow(x)) next
      x <- as.data.frame(x)
      x$genome_build <- b
      # Normalized to lowercase here, once, at the write boundary -- so
      # every reader (get_ssm_from_db(), raw SQL) can match Pipeline with a
      # plain equality against a plain index, instead of every query needing
      # to wrap the column in LOWER()/tolower() (which a normal b-tree index
      # can't be used to satisfy).
      if ("Pipeline" %in% names(x)) x$Pipeline <- tolower(x$Pipeline)

      if (elem == "maf") {
        # Standard MAF columns no pipeline fills for these data (under 1% of rows in data-v1.5): not stored. Nothing in
        # GAMBLR.open/utils/viz/chat reads them (checked 2026-11-28; they appear only in MAF column lists and in
        # fread_maf() for reading MAF files), and maftools' required columns are all kept.
        empty_maf_columns <- c("Center", "dbSNP_Val_Status", "Tumor_Validation_Allele1", "Tumor_Validation_Allele2",
                               "Match_Norm_Validation_Allele1", "Match_Norm_Validation_Allele2", "Verification_Status",
                               "Validation_Status", "Mutation_Status", "Sequencing_Phase", "Sequence_Source",
                               "Validation_Method", "Score", "BAM_File", "Sequencer", "Tumor_Sample_UUID",
                               "Matched_Norm_Sample_UUID",
                               # and two that carry nothing: Entrez_Gene_Id is 0 on every row, and NCBI_Build repeats
                               # genome_build ("GRCh37" for grch37)
                               "Entrez_Gene_Id", "NCBI_Build")
        x <- x[, setdiff(names(x), empty_maf_columns), drop = FALSE]
        # whole numbers as INTEGER (1-4 bytes) rather than REAL (8): coordinates and read counts
        for (col in intersect(c("Start_Position", "End_Position", "t_depth", "t_ref_count", "t_alt_count",
                                "n_depth", "n_ref_count", "n_alt_count"), names(x))) {
          x[[col]] <- suppressWarnings(as.integer(round(as.numeric(as.character(x[[col]])))))
        }
        if ("Pipeline" %in% names(x)) stop_unknown_pipelines(x, paste0("maf/", b))
        # Chromosome naming per build -- grch37 unprefixed (1, X), hg38
        # prefixed (chr1, chrX) -- whatever the source MAF used (Reddy's
        # published calls arrive as chr1 in grch37). Without this, identical
        # calls differ on the dedup key below and are stored twice, and a
        # grch37 region query (unprefixed) can't find the prefixed ones.
        if ("Chromosome" %in% names(x)) {
          chrom <- sub("^chr", "", as.character(x$Chromosome))
          x$Chromosome <- if (b == "grch37") chrom else paste0("chr", chrom)
        }
        # Publication-pipeline rows carry no maf_seq_type. It's part of the
        # dedup key, so an NA there never matches the SLMS-3 call of the same
        # variant and the two are never merged (variant_pipeline then never
        # records a second pipeline for anything). Fill it from the sample's
        # seq_type in the bundled metadata.
        if ("maf_seq_type" %in% names(x) && "seq_type" %in% names(sample_data$meta)) {
          meta_type <- stats::setNames(as.character(sample_data$meta$seq_type), sample_data$meta$sample_id)
          fill <- is.na(x$maf_seq_type)
          x$maf_seq_type[fill] <- unname(meta_type[as.character(x$Tumor_Sample_Barcode[fill])])
          still_na <- unique(x$Tumor_Sample_Barcode[is.na(x$maf_seq_type)])
          if (length(still_na)) {
            message(sprintf("[write_mutations_db] maf/%s: no seq_type in the metadata for %d sample(s), maf_seq_type left NA: %s",
                            b, length(still_na), paste(utils::head(still_na, 10), collapse = ", ")))
          }
        }
      }

      if (!is.null(dk)) {
        before <- nrow(x)
        # where pipelines agree on a variant, keep the SLMS-3 row as maf's
        # representative copy (consistent annotation and read counts across
        # samples); every pipeline's claim is still recorded in
        # variant_pipeline below
        if ("Pipeline" %in% names(x)) x <- x[order(x$Pipeline != "slms-3"), , drop = FALSE]
        deduped <- dplyr::distinct(x, dplyr::across(dplyr::all_of(dk)), .keep_all = TRUE)
        if (nrow(deduped) < before) {
          message(sprintf("[write_mutations_db] %s/%s: dropped %d duplicate row(s)",
                          elem, b, before - nrow(deduped)))
        }
        deduped$mutation_id <- seq.int(next_id, length.out = nrow(deduped))
        next_id <- next_id + nrow(deduped)

        if ("Pipeline" %in% names(x)) {
          id_lookup <- deduped %>% dplyr::select(dplyr::all_of(dk), mutation_id)
          variant_pipeline_rows[[length(variant_pipeline_rows) + 1]] <<- x %>%
            dplyr::select(dplyr::all_of(dk), Pipeline) %>%
            dplyr::distinct() %>%
            dplyr::inner_join(id_lookup, by = dk) %>%
            dplyr::select(mutation_id, Pipeline)
        }
        x <- deduped
      }
      if (first && elem == "maf" && "Pipeline" %in% names(x)) {
        create_with_checks("maf", x, pipeline_check)
        DBI::dbAppendTable(con, "maf", x)
      } else {
        DBI::dbWriteTable(con, elem, x, append = !first, overwrite = first)
      }
      total <- total + nrow(x)
      first <- FALSE
    }
    total
  }
  counts <- vapply(c("maf", "seg", "bedpe"), write_element, integer(1))

  n_variant_pipeline <- 0L
  if (length(variant_pipeline_rows)) {
    variant_pipeline <- as.data.frame(dplyr::bind_rows(variant_pipeline_rows))
    stop_unknown_pipelines(variant_pipeline, "variant_pipeline")
    create_with_checks("variant_pipeline", variant_pipeline, pipeline_check)
    DBI::dbAppendTable(con, "variant_pipeline", variant_pipeline)
    n_variant_pipeline <- nrow(variant_pipeline)
  }

  # indexes mirroring how the GAMBLR.open accessors query the data.
  # wrapped in try() so a build missing an optional table/column is non-fatal.
  #
  # No indexes on Pipeline or maf_seq_type alone: each has two values, so SQLite never chose them (checked with
  # EXPLAIN QUERY PLAN for region, sample and pipeline-filtered queries, 2026-11-28) and they took ~40 MB.
  # idx_*_mutation_id give the variant_pipeline
  # semi-join (in get_ssm_from_db()'s tool_name resolution) an index to
  # actually use on both sides of the join -- without one, that join has to
  # scan maf in full for every query with a non-NULL tool_name (the
  # default), which is most of them.
  idx <- c(
    "CREATE INDEX idx_maf_pos     ON maf(genome_build, Chromosome, Start_Position)",
    "CREATE INDEX idx_maf_sample  ON maf(Tumor_Sample_Barcode)",
    "CREATE INDEX idx_maf_mutation_id ON maf(mutation_id)",
    "CREATE INDEX idx_seg_sample  ON seg(genome_build, ID)",
    "CREATE INDEX idx_seg_pos     ON seg(genome_build, chrom, start)",
    # bedpe previously only had an index on tumour_sample_id alone -- every
    # get_sv_from_db()/get_manta_sv() call also filters genome_build first,
    # and its optional region filter checks both breakpoint ends (CHROM_A/
    # START_A OR CHROM_B/START_B), none of which had anything to use, meaning
    # a full table scan regardless of how selective the actual filters were.
    # tumour_sample_id leads its own index (more selective than genome_build
    # alone) with genome_build appended so sample-restricted queries resolve
    # in one lookup; separate genome_build-led indexes on each breakpoint end
    # let SQLite's OR-optimization use a different index per side of a
    # region search.
    "CREATE INDEX idx_bedpe_sample ON bedpe(tumour_sample_id, genome_build)",
    "CREATE INDEX idx_bedpe_pos_a  ON bedpe(genome_build, CHROM_A, START_A)",
    "CREATE INDEX idx_bedpe_pos_b  ON bedpe(genome_build, CHROM_B, START_B)",
    "CREATE INDEX idx_meta_sample  ON sample_meta(sample_id)",
    "CREATE INDEX idx_meta_barcode ON sample_meta(Tumor_Sample_Barcode)",
    "CREATE INDEX idx_study_sample ON sample_study(sample_id)",
    "CREATE INDEX idx_study_study  ON sample_study(study)",
    "CREATE UNIQUE INDEX idx_outcomes_patient ON patient_outcomes(patient_id)",
    "CREATE INDEX idx_meta_patient ON sample_meta(patient_id)",
    "CREATE INDEX idx_vp_mutation_id ON variant_pipeline(mutation_id)",
    "CREATE INDEX idx_coverage_pos ON genome_coverage(genome_build, chrom, start)"
  )
  for (stmt in idx) try(DBI::dbExecute(con, stmt), silent = TRUE)

  # self-describing provenance / expected-counts table (used by the tests)
  # build_notes: named character of extra provenance from the assembler (e.g. hg38_annotated_genes)
  notes <- if (is.null(sample_data$build_notes)) character(0) else sample_data$build_notes
  DBI::dbWriteTable(con, "build_info", data.frame(
    key = c("source", "built_at", "builder",
            "n_maf", "n_seg", "n_bedpe", "n_samples", "n_sample_study", "n_variant_pipeline",
            "n_patient_outcomes", "n_genome_coverage", names(notes)),
    value = c(source_desc,
              format(Sys.time(), tz = "UTC", usetz = TRUE),
              "write_mutations_db",
              counts[["maf"]], counts[["seg"]],
              counts[["bedpe"]], nrow(sample_data$meta), n_sample_study, n_variant_pipeline,
              n_patient_outcomes, n_genome_coverage, unname(notes)),
    stringsAsFactors = FALSE
  ), overwrite = TRUE)

  DBI::dbExecute(con, "VACUUM")
  DBI::dbExecute(con, "ANALYZE")

  message(sprintf("Wrote %s (%.0f MB)  maf=%d seg=%d bedpe=%d samples=%d",
                  out_db, file.info(out_db)$size / 1024^2,
                  counts[["maf"]], counts[["seg"]],
                  counts[["bedpe"]], nrow(sample_data$meta)))
  invisible(out_db)
}
