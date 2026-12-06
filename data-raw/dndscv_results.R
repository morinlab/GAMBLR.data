# dndscv_results.R
#
# Collects GAMBL's dNdScv results (gambl repo, versioned_results/dNdScv_hg38, written by src/R/run_dndscv_versioned.R
# with GAMBLR.utils::run_dndscv()) into two TSVs that build_reference_db.R loads as the `dndscv` and `dndscv_runs`
# tables:
#
#   inst/extdata/dndscv_hg38.tsv.gz    one row per gene model x pathology: counts, dN/dS ratios, one-sided q values,
#                                      flags (ashm, blacklisted, flag, readthrough) and the matched-tumour columns
#   inst/extdata/dndscv_hg38_runs.tsv  per-pathology counts (patients, genomes, exomes, ...) and run provenance
#
# Gene names: dNdScv's GRCh38.p12 reference names genes as Ensembl did in 2018 (HIST1H1E, SEPT9, ...). `gene` is the
# current symbol from GAMBLR.data's gencode_to_symbol (matched on the model's Ensembl gene ID) and `gene_name` keeps
# dNdScv's own name (CDKN2A.p16INK4a and CDKN2A.p14arf both have gene CDKN2A). A model keeps its dNdScv name when its
# ID has no current symbol, or when the current symbol is already another model's name (Ensembl merged a clone-named
# model into a named gene since p12, e.g. AC018755.2 -> SIGLEC5). `ashm` is recomputed on the current symbols against
# the reference database's ashm_regions (run_dndscv() matched dNdScv's names, so SEPT9 missed SEPTIN9's region).
#
# Sample IDs are not copied; local file paths in the run info are reduced to file names.
#
# Usage:
#   Rscript data-raw/dndscv_results.R [DNDSCV_DIR] [REFERENCE_RDA]
#     DNDSCV_DIR     default ~/git/gambl/versioned_results/dNdScv_hg38
#     REFERENCE_RDA  the RefCDS the run used (run_info.tsv names it), for the models' Ensembl IDs;
#                    default ~/reference/dndscv/RefCDS_human_GRCh38.p12_GAMBL.rda (md5 checked against run_info.tsv)

suppressMessages({library(dplyr); library(readr)})

args <- commandArgs(trailingOnly = TRUE)
dndscv_dir <- path.expand(ifelse(length(args) >= 1, args[[1]], "~/git/gambl/versioned_results/dNdScv_hg38"))
ref_rda <- path.expand(ifelse(length(args) >= 2, args[[2]], "~/reference/dndscv/RefCDS_human_GRCh38.p12_GAMBL.rda"))
out_genes <- file.path("inst", "extdata", "dndscv_hg38.tsv.gz")
out_runs <- file.path("inst", "extdata", "dndscv_hg38_runs.tsv")

run_info <- read_tsv(file.path(dndscv_dir, "run_info.tsv"), col_types = "cc")
info <- setNames(run_info$value, run_info$key)
stopifnot(info[["genome_build"]] == "hg38")

# ---- Ensembl IDs of the reference's gene models, checked against the run's reference --------------------------------
ref_md5 <- sub(".*md5 ([0-9a-f]+).*", "\\1", info[["refdb"]])
if (unname(tools::md5sum(ref_rda)) != ref_md5) stop(ref_rda, " is not the reference the run used (md5 ", ref_md5, ")")
e <- new.env(); load(ref_rda, envir = e)
models <- tibble(
  gene_name = vapply(e$RefCDS, function(x) x$gene_name, ""),
  ensembl_gene_id = sub("\\..*$", "", vapply(e$RefCDS, function(x) x$gene_id, ""))
)
stopifnot(!anyDuplicated(models$gene_name))

# ---- current symbols -------------------------------------------------------------------------------------------------
g2s <- local({ e <- new.env(); load(file.path("data", "gencode_to_symbol.rda"), envir = e); get("gencode_to_symbol", envir = e) }) |>
  filter(!is.na(hgnc_symbol), hgnc_symbol != "") |>
  distinct(ensembl_gene_id, .keep_all = TRUE)
models <- models |>
  mutate(dndscv_gene = sub("\\.(p16INK4a|p14arf)$", "", gene_name),
         current = g2s$hgnc_symbol[match(ensembl_gene_id, g2s$ensembl_gene_id)],
         gene = ifelse(is.na(current) | (current != dndscv_gene & current %in% dndscv_gene), dndscv_gene, current))
renamed <- models |> filter(gene != dndscv_gene)
stopifnot(!anyDuplicated(distinct(models, dndscv_gene, gene)$gene))
message(nrow(renamed), " gene models renamed to current symbols (e.g. ",
        paste(head(paste(renamed$dndscv_gene, "->", renamed$gene)[grepl("^HIST|^SEPT", renamed$dndscv_gene)], 4), collapse = ", "), ")")

ashm_genes <- local({
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path("inst", "extdata", "gambl_reference.db"))
  on.exit(DBI::dbDisconnect(con))
  DBI::dbGetQuery(con, "SELECT DISTINCT gene FROM ashm_regions WHERE gene != 'None'")$gene
})

# ---- per-gene results ------------------------------------------------------------------------------------------------
# entity: the reference database's entity name where it differs from GAMBL's pathology code (none since the curated
# lists renamed PMBL to PMBCL, 2026-12-05; kept for any future difference)
entity_of <- character(0)
files <- list.files(dndscv_dir, pattern = "\\.dndscv\\.tsv$", full.names = TRUE)
genes <- bind_rows(lapply(files, function(f) {
  read_tsv(f, col_types = cols(gene = "c", gene_name = "c", flag = "c", .default = "?")) |>
    mutate(pathology = sub("\\.dndscv\\.tsv$", "", basename(f)))
})) |>
  select(-gene) |>
  left_join(select(models, gene_name, gene, ensembl_gene_id), by = "gene_name") |>
  mutate(entity = ifelse(pathology %in% names(entity_of), entity_of[pathology], pathology),
         ashm_run = ashm,
         ashm = gene %in% ashm_genes) |>
  relocate(pathology, entity, gene, gene_name, ensembl_gene_id)
stopifnot(!anyNA(genes$gene), !anyDuplicated(genes[c("pathology", "gene_name")]))
newly_ashm <- genes |> filter(ashm & !ashm_run) |> distinct(gene_name, gene)
if (nrow(newly_ashm)) message("ashm flag gained on current symbols: ", paste(newly_ashm$gene_name, "->", newly_ashm$gene, collapse = ", "))
genes <- select(genes, -ashm_run)

# ---- per-pathology run table -----------------------------------------------------------------------------------------
per_path <- run_info |>
  filter(grepl("\\.", key) & sub("\\..*$", "", key) %in% unique(genes$pathology)) |>
  # <pathology>.<field>; a field can itself contain dots (MZL.GAMBLR.utils, from a run of only some pathologies)
  mutate(pathology = sub("\\..*$", "", key), field = sub("^[^.]*\\.", "", key)) |>
  select(pathology, field, value) |>
  tidyr::pivot_wider(names_from = field, values_from = value) |>
  mutate(across(any_of(c("patients", "genomes", "exomes", "matched", "mutations", "hypermutators_excluded",
                         "genes_q_below_0_1")), as.integer))
strip_paths <- function(x) gsub("(^| )/[^ ]*/", "\\1", x)       # absolute paths -> file names
shared <- run_info |> filter(!(grepl("\\.", key) & sub("\\..*$", "", key) %in% unique(genes$pathology))) |>
  mutate(value = strip_paths(value))
# run-level fields (dates, code, settings) are shared, except for pathologies run on their own later, whose own
# values (e.g. MZL.run_started) take precedence
shared_vals <- setNames(shared$value, shared$key)
runs <- per_path |>
  mutate(entity = ifelse(pathology %in% names(entity_of), entity_of[pathology], pathology), .after = pathology)
for (k in names(shared_vals)) {
  runs[[k]] <- if (k %in% colnames(per_path)) coalesce(strip_paths(runs[[k]]), shared_vals[[k]]) else shared_vals[[k]]
}

write_tsv(genes, out_genes, na = "")
write_tsv(runs, out_runs, na = "")
message("wrote ", out_genes, " (", nrow(genes), " rows: ", n_distinct(genes$gene_name), " gene models x ",
        n_distinct(genes$pathology), " pathologies) and ", out_runs)
