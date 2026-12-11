# build_reference_db.R
#
# Proof-of-concept: build a single normalized SQLite reference database from the
# canonical LLMPP curated gene lists (NOT the versioned lymphoma_genes_*.rda
# objects). This one file is intended to become the shared backing store for
# GAMBLR.data accessors, the Lymphopedia wiki, and the Lymphopedia JSON/SQL API.
#
# Usage:
#   Rscript data-raw/build_reference_db.R [LLMPP_CURATED_DIR] [OUT_DB]
#
# Design notes:
#   * The per-entity curated TSVs have heterogeneous schemas. We normalize the
#     common core into one long `gene_entity` table (one row per gene x entity)
#     and stash the entity-specific columns as JSON in `extra` so nothing is lost.
#   * "Which version" becomes a column (source_version), not a filename
#     convention -- this collapses the lymphoma_genes_*_v0.1/v0.2/v_latest soup.
#   * Each gene's supporting study (citekey, pmid) and the study behind its
#     curated mutation effect (effect_citekey, effect_pmid) are columns, and the
#     `citations` table (from misc/citations_details.tsv) gives every supporting
#     study's full reference. Citekeys are those of the maintained bibliography in
#     the Lymphopedia site repository (morinlab.bib + extra_references.bib; set
#     LYMPHOPEDIA_BIB_DIR if it isn't ~/git/lymphopedia-site). The build stops if
#     a gene row cites a study with no citation row, or gives a PMID that
#     contradicts it, and warns about citekeys missing from that bibliography.

suppressMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(DBI)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
curated_dir <- ifelse(length(args) >= 1, args[[1]],
                      path.expand("~/git/LLMPP/resources/curated"))
out_db <- ifelse(length(args) >= 2, args[[2]],
                 file.path("inst", "extdata", "gambl_reference.db"))

stopifnot(dir.exists(curated_dir))
dir.create(dirname(out_db), recursive = TRUE, showWarnings = FALSE)

# LLMPP source version -> stamped into every row so the data is self-describing
llmpp_version <- tryCatch(
  system(paste("git -C", shQuote(dirname(dirname(curated_dir))),
               "describe --always --dirty"), intern = TRUE),
  error = function(e) NA_character_
)
if (length(llmpp_version) == 0 || is.na(llmpp_version[1])) {
  llmpp_version <- paste0("LLMPP-", format(Sys.Date()))
} else {
  llmpp_version <- paste0("LLMPP@", llmpp_version[1])
}

# entity -> curated file
entity_files <- c(
  DLBCL = "dlbcl_genes.tsv",
  BL    = "bl_genes.tsv",
  FL    = "fl_genes.tsv",
  PMBCL = "pmbl_genes.tsv",   # entity named as GAMBL's pathology code (the file keeps its old name)
  MCL   = "mcl_genes.tsv",
  MZL   = "mzl_genes.tsv",
  cHL   = "chl_genes.tsv",    # split from the PMBL list 2026-12; tiers provisional (LLMPP Readme)
  PBL   = "pbl_genes.tsv"     # started 2026-12 (LLMPP Readme)
)

# pull a column by any of several candidate names (case-insensitive); NA if absent
pick <- function(df, candidates) {
  hit <- names(df)[tolower(names(df)) %in% tolower(candidates)]
  if (length(hit) == 0) return(rep(NA_character_, nrow(df)))
  as.character(df[[hit[1]]])
}

core_cols <- c("gene", "tier", "ashm", "qc", "citekey", "pmid", "mutation_effect", "effect_citekey", "effect_pmid")

harmonize_one <- function(entity, file) {
  df <- suppressWarnings(read_tsv(file, col_types = cols(.default = "c"),
                                  name_repair = "unique_quiet"))
  core <- tibble(
    gene            = pick(df, c("Gene", "gene", "Hugo_Symbol")),
    entity          = entity,
    tier            = pick(df, c("Tier")),
    ashm            = pick(df, c("aSHM")),
    qc              = pick(df, c("QC")),
    citekey         = pick(df, c("citekey")),
    pmid            = pick(df, c("PMID")),
    mutation_effect = pick(df, c("MutationEffect")),
    effect_citekey  = pick(df, c("MutationEffect-citekey", "Effect-CiteKey")),
    effect_pmid     = pick(df, c("Mutation-PMID"))
  ) |> filter(!is.na(gene), gene != "")
  # keep everything else as JSON so entity-specific fields are not lost
  used <- c("Gene", "gene", "Hugo_Symbol", "Tier", "aSHM", "QC", "citekey",
            "PMID", "MutationEffect", "MutationEffect-citekey", "Effect-CiteKey",
            "Mutation-PMID")
  extra_df <- df[, !tolower(names(df)) %in% tolower(used), drop = FALSE]
  extra_df <- extra_df[, names(extra_df) != "" & !grepl("^\\.\\.\\.", names(extra_df)),
                       drop = FALSE]
  core$extra <- if (ncol(extra_df) == 0) NA_character_ else
    vapply(seq_len(nrow(core)), function(i)
      toJSON(as.list(extra_df[i, , drop = FALSE]), auto_unbox = TRUE, na = "null"),
      character(1))
  core
}

# symbol -> ensembl map, reused from GAMBLR.data's own gencode_to_symbol object,
# so gene_format = "ensembl" keeps working from the DB. One ensembl id per symbol.
sym2ens <- local({
  e <- new.env(); load(file.path("data", "gencode_to_symbol.rda"), envir = e)
  get("gencode_to_symbol", envir = e) |>
    dplyr::filter(!is.na(hgnc_symbol), hgnc_symbol != "") |>
    dplyr::distinct(hgnc_symbol, .keep_all = TRUE) |>
    dplyr::select(gene = hgnc_symbol, ensembl_gene_id)
})

gene_entity <- bind_rows(
  Map(function(e, f) harmonize_one(e, file.path(curated_dir, f)),
      names(entity_files), entity_files)
) |>
  left_join(sym2ens, by = "gene") |>
  mutate(
    tier = suppressWarnings(as.integer(tier)),
    source_version = llmpp_version
  ) |>
  relocate(ensembl_gene_id, .after = gene) |>
  relocate(source_version, .after = last_col())

# --- citations: the full reference for every supporting study -----------------
citations <- suppressWarnings(read_tsv(file.path(curated_dir, "misc", "citations_details.tsv"),
                                       col_types = cols(.default = "c"), name_repair = "unique_quiet"))
citations <- tibble(
  citekey              = pick(citations, c("citekey")),
  pmid                 = pick(citations, c("pmid")),
  date                 = pick(citations, c("date")),
  methodology          = pick(citations, c("methodology")),
  n_tumour_normal      = suppressWarnings(as.integer(pick(citations, c("tumor-normal pairs")))),
  n_unpaired_tumours   = suppressWarnings(as.integer(pick(citations, c("unpaired-tumors")))),
  n_cell_lines         = suppressWarnings(as.integer(pick(citations, c("cell lines")))),
  citation             = pick(citations, c("citation_full")),
  source_version       = llmpp_version
) |> filter(!is.na(citekey), citekey != "")
stopifnot("citations_details.tsv has a repeated citekey" = !anyDuplicated(citations$citekey))

# every gene row's supporting study needs a citation row, and its PMID (where the gene list gives one) must agree
uncited <- setdiff(na.omit(gene_entity$citekey), citations$citekey)
if (length(uncited) > 0) {
  stop("gene list citekeys with no row in misc/citations_details.tsv: ", paste(uncited, collapse = ", "))
}
cited_pmid <- citations$pmid[match(gene_entity$citekey, citations$citekey)]
clash <- !is.na(gene_entity$pmid) & !is.na(cited_pmid) & gene_entity$pmid != cited_pmid
if (any(clash)) {
  stop("gene list PMIDs that contradict their citekey's PMID in citations_details.tsv: ",
       paste(sprintf("%s (%s): %s vs %s", gene_entity$gene[clash], gene_entity$entity[clash],
                     gene_entity$pmid[clash], cited_pmid[clash]), collapse = "; "))
}
# lists that give only a citekey (MCL, MZL, PMBCL) get the PMID from the citation
n_filled <- sum(is.na(gene_entity$pmid) & !is.na(cited_pmid))
gene_entity$pmid <- dplyr::coalesce(gene_entity$pmid, cited_pmid)

# --- second reference table: aSHM regions (both genome builds) ----------------
read_ashm <- function(file, build) {
  df <- suppressWarnings(read_tsv(file, col_types = cols(.default = "c"),
                                  name_repair = "unique_quiet"))
  tibble(
    gene               = pick(df, c("gene")),
    chrom              = pick(df, c("chr_name", "Chromosome", "chrom", "chr")),
    start              = as.integer(df[[2]]),
    end                = as.integer(df[[3]]),
    region             = pick(df, c("region")),
    regulatory_comment = pick(df, c("regulatory_comment")),
    build              = build,
    source_version     = llmpp_version
  ) |> filter(!is.na(gene))
}
ashm_dir <- file.path(curated_dir, "aSHM")
ashm_regions <- bind_rows(
  read_ashm(file.path(ashm_dir, "somatic_hypermutation_locations_GRCh37.txt"), "grch37"),
  read_ashm(file.path(ashm_dir, "somatic_hypermutation_locations_hg38.txt"),   "hg38")
)

# --- third reference table: the genes behind the GAMBL classifiers ------------
# One row per (classifier, feature) whose feature names a gene, from GAMBLR.utils' classifier tables
# (inst/extdata/classifier_features.tsv and genetic_features.grch37.tsv; override the folder with
# GAMBLR_UTILS_EXTDATA). data_type is ssm (a mutation feature), cnv or sv; subgroup is the LymphGen subgroup a
# feature belongs to (DLBClass features aren't assigned to clusters).
utils_extdata <- Sys.getenv("GAMBLR_UTILS_EXTDATA", system.file("extdata", package = "GAMBLR.utils"))
classifier_features <- read_tsv(file.path(utils_extdata, "classifier_features.tsv"), col_types = cols(.default = "c"))
genetic_features <- read_tsv(file.path(utils_extdata, "genetic_features.grch37.tsv"), col_types = cols(.default = "c"))
classifier_genes <- classifier_features |>
  inner_join(select(genetic_features, feature, gene, data_type), by = "feature") |>
  filter(!is.na(gene), nzchar(gene)) |>
  transmute(classifier, gene, feature, data_type, subgroup = na_if(group, ""), classifier_feature) |>
  distinct()
stopifnot(nrow(classifier_genes) > 0)

# --- featured genes: genes Lymphopedia gives pages to although they're not tier 1 anywhere, aSHM or classifier genes --
# (LLMPP resources/curated/lymphopedia_featured_genes.tsv, curated; the bundle also stores all their mutations)
featured_file <- file.path(curated_dir, "lymphopedia_featured_genes.tsv")
featured_genes <- if (file.exists(featured_file)) {
  suppressWarnings(read_tsv(featured_file, col_types = cols(.default = "c"), comment = "#")) |>
    transmute(gene = trimws(gene), reason) |> filter(!is.na(gene), nzchar(gene)) |> distinct(gene, .keep_all = TRUE)
} else tibble(gene = character(0), reason = character(0))
not_curated <- setdiff(featured_genes$gene, gene_entity$gene)
if (length(not_curated)) message("Featured genes in no curated gene list: ", paste(not_curated, collapse = ", "))

# --- gene groups: sets of genes Lymphopedia covers on one page, not as gene pages (e.g. the IGH constant genes) -----
# (LLMPP resources/curated/lymphopedia_gene_groups.tsv; the bundle stores all their mutations)
groups_file <- file.path(curated_dir, "lymphopedia_gene_groups.tsv")
gene_groups <- if (file.exists(groups_file)) {
  suppressWarnings(read_tsv(groups_file, col_types = cols(.default = "c"), comment = "#")) |>
    transmute(group, slug, position = as.integer(position), gene = trimws(gene), note = na_if(note, "")) |>
    filter(!is.na(gene), nzchar(gene))
} else tibble(group = character(0), slug = character(0), position = integer(0), gene = character(0), note = character(0))
stopifnot(!anyDuplicated(gene_groups[, c("slug", "gene")]))

# --- copy-number drivers: genes (or regions) curated as drivers through copy-number change ------------------------
# (LLMPP resources/curated/cn_drivers.tsv; separate from the mutation-nominated gene lists, rules in its Readme). One row
# per gene x entity x event; gene is NA for region-only rows. Multi-study columns hold ';'-separated PMIDs; attribution
# is 'type:pmid,pmid;type:pmid'.
cn_file <- file.path(curated_dir, "cn_drivers.tsv")
cn_drivers <- if (file.exists(cn_file)) {
  suppressWarnings(read_tsv(cn_file, col_types = cols(.default = "c"), comment = "#")) |>
    transmute(gene = na_if(trimws(gene), ""), entity, region, direction, cn_level, tier = as.integer(tier),
              citekey = na_if(citekey, ""), pmid = na_if(pmid, ""), confirmed_by_pmid = na_if(confirmed_by_pmid, ""),
              attribution = na_if(attribution, ""), notes = na_if(notes, ""), source_version = llmpp_version)
} else tibble(gene = character(0), entity = character(0), region = character(0), direction = character(0),
              cn_level = character(0), tier = integer(0), citekey = character(0), pmid = character(0),
              confirmed_by_pmid = character(0), attribution = character(0), notes = character(0),
              source_version = character(0))
stopifnot(all(cn_drivers$direction %in% c("gain", "loss")),
          all(cn_drivers$cn_level %in% c("amplification", "gain", "deep_loss", "loss")),
          all(cn_drivers$tier %in% 1:2),
          all(cn_drivers$direction == "gain" | cn_drivers$cn_level %in% c("deep_loss", "loss")),
          all(cn_drivers$direction == "loss" | cn_drivers$cn_level %in% c("amplification", "gain")),
          !anyDuplicated(cn_drivers[, c("gene", "entity", "region", "direction")]))
# a gene row needs attribution evidence (otherwise it belongs in a region-only row)
stopifnot(all(is.na(cn_drivers$gene) | !is.na(cn_drivers$attribution) | cn_drivers$tier == 2))
bad_attr <- cn_drivers$attribution[!is.na(cn_drivers$attribution) &
  !grepl("^(sole_gene|cis_expression|structural_variant|mutation|functional):[0-9]+(,[0-9]+)*(;(sole_gene|cis_expression|structural_variant|mutation|functional):[0-9]+(,[0-9]+)*)*$",
         cn_drivers$attribution)]
if (length(bad_attr)) stop("cn_drivers.tsv: malformed attribution: ", paste(bad_attr, collapse = " | "))
uncited <- setdiff(na.omit(cn_drivers$citekey), citations$citekey)
if (length(uncited)) message("cn_drivers.tsv citekeys with no citations row (add to misc/citations_details.tsv): ",
                             paste(uncited, collapse = ", "))

# --- gene evidence: studies bearing on a listed gene beyond its first report and confirmation (LLMPP
# resources/curated/gene_evidence.tsv; one row per gene x entity x study x role, rules in its Readme). Doesn't set tiers.
# Checked here so a bad row fails the build, but not written to the database: it stays an LLMPP-only record.
ev_file <- file.path(curated_dir, "gene_evidence.tsv")
gene_evidence <- if (file.exists(ev_file)) {
  suppressWarnings(read_tsv(ev_file, col_types = cols(.default = "c"), comment = "#")) |>
    transmute(gene = trimws(gene), entity, citekey, pmid = na_if(pmid, ""), role, evidence, note = na_if(note, ""),
              source_version = llmpp_version)
} else tibble(gene = character(0), entity = character(0), citekey = character(0), pmid = character(0),
              role = character(0), evidence = character(0), note = character(0), source_version = character(0))
stopifnot(!anyNA(gene_evidence$gene), !anyNA(gene_evidence$citekey),
          all(gene_evidence$role %in% c("supporting", "functional", "contested", "against")),
          all(gene_evidence$evidence %in% c("genome", "exome", "panel", "ctDNA", "functional", "other")),
          all(is.na(gene_evidence$pmid) | grepl("^[0-9]+$", gene_evidence$pmid)),
          !anyDuplicated(gene_evidence[, c("gene", "entity", "citekey", "role")]))
ev_unlisted <- !paste(gene_evidence$gene, gene_evidence$entity) %in% paste(gene_entity$gene, gene_entity$entity)
if (any(ev_unlisted)) stop("gene_evidence.tsv rows for genes not on that entity's list: ",
                           paste(unique(paste(gene_evidence$gene, gene_evidence$entity)[ev_unlisted]), collapse = ", "))
uncited <- setdiff(gene_evidence$citekey, citations$citekey)
if (length(uncited)) stop("gene_evidence.tsv citekeys with no row in misc/citations_details.tsv: ",
                          paste(uncited, collapse = ", "))
ev_pmid <- citations$pmid[match(gene_evidence$citekey, citations$citekey)]
ev_clash <- !is.na(gene_evidence$pmid) & !is.na(ev_pmid) & gene_evidence$pmid != ev_pmid
if (any(ev_clash)) stop("gene_evidence.tsv PMIDs that contradict their citekey: ",
                        paste(gene_evidence$citekey[ev_clash], collapse = ", "))
gene_evidence$pmid <- dplyr::coalesce(gene_evidence$pmid, ev_pmid)
# a supporting row that repeats the list's own first report or confirmation adds nothing
ev_listed <- gene_entity |>
  transmute(gene, entity, origin = citekey,
            confirmer = vapply(extra, function(x) if (is.na(x)) NA_character_ else
              { v <- jsonlite::fromJSON(x)$Additional_Support; if (is.null(v)) NA_character_ else as.character(v) },
              character(1)))
ev_dup <- gene_evidence |> left_join(ev_listed, by = c("gene", "entity")) |>
  filter(role == "supporting", citekey == origin | citekey %in% confirmer)
if (nrow(ev_dup)) message("gene_evidence.tsv supporting rows that repeat the list's citekey/Additional_Support: ",
                          paste(ev_dup$gene, ev_dup$entity, ev_dup$citekey, collapse = "; "))

# --- driver rearrangements: established translocations / fusions that activate a gene (LLMPP
# resources/curated/sv_drivers.tsv; one row per gene x entity; not tiered). Multi-study columns hold ';'-separated values.
sv_file <- file.path(curated_dir, "sv_drivers.tsv")
sv_drivers <- if (file.exists(sv_file)) {
  suppressWarnings(read_tsv(sv_file, col_types = cols(.default = "c"), comment = "#")) |>
    transmute(gene, entity, event, partners = na_if(partners, ""), citekey = na_if(citekey, ""), pmid = na_if(pmid, ""),
              notes = na_if(notes, ""), source_version = llmpp_version)
} else tibble(gene = character(0), entity = character(0), event = character(0), partners = character(0),
              citekey = character(0), pmid = character(0), notes = character(0), source_version = character(0))
stopifnot(!anyNA(sv_drivers$gene), !anyNA(sv_drivers$entity), !anyNA(sv_drivers$event), !anyNA(sv_drivers$pmid),
          all(grepl("^[0-9]+(;[0-9]+)*$", sv_drivers$pmid)), !anyDuplicated(sv_drivers[, c("gene", "entity", "event")]))

# --- pathways: genes grouped into pathways and modules for pathway figures (LLMPP resources/curated/pathways.tsv; one
# row per gene x pathway, rules in its Readme). Membership is by function; counting comes from hit_rules.
pw_file <- file.path(curated_dir, "pathways.tsv")
pathways <- if (file.exists(pw_file)) {
  suppressWarnings(read_tsv(pw_file, col_types = cols(.default = "c"), comment = "#")) |>
    transmute(pathway, slug, module = na_if(module, ""), position = as.integer(position), gene = trimws(gene),
              protein = na_if(trimws(protein), ""),
              citekey = na_if(citekey, ""), pmid = na_if(pmid, ""), notes = na_if(notes, ""),
              source_version = llmpp_version)
} else tibble(pathway = character(0), slug = character(0), module = character(0), position = integer(0),
              gene = character(0), protein = character(0), citekey = character(0), pmid = character(0), notes = character(0),
              source_version = character(0))
stopifnot(!anyNA(pathways$pathway), !anyNA(pathways$slug), !anyNA(pathways$gene), !anyNA(pathways$position),
          all(grepl("^[a-z0-9-]+$", pathways$slug)), !anyDuplicated(pathways[, c("slug", "gene")]),
          !anyDuplicated(pathways[, c("slug", "position")]),
          all(tapply(pathways$pathway, pathways$slug, function(x) length(unique(x)) == 1)),
          all(is.na(pathways$pmid) | grepl("^[0-9]+(;[0-9]+)*$", pathways$pmid)),
          # one protein name per gene, whichever pathway rows carry it
          all(tapply(pathways$protein, pathways$gene, function(x) length(unique(x)) == 1)))
pw_known <- unique(c(gene_entity$gene[gene_entity$tier %in% 1:2], na.omit(cn_drivers$gene), sv_drivers$gene))
pw_unknown <- setdiff(pathways$gene, pw_known)
if (length(pw_unknown)) message("pathways.tsv genes not on a curated list at tier 1-2 nor a CN/SV driver: ",
                                paste(pw_unknown, collapse = ", "))
uncited <- setdiff(na.omit(pathways$citekey), citations$citekey)
if (length(uncited)) message("pathways.tsv citekeys with no citations row: ", paste(uncited, collapse = ", "))

# --- pathway edges: directed relationships between genes in a pathway (LLMPP resources/curated/pathway_edges.tsv; one
# row per edge, rules in its Readme). An endpoint that isn't a member of the pathway is a context node: drawn, never
# counted. context_entities is provenance only (where the relationship was shown); it never restricts counting.
pe_file <- file.path(curated_dir, "pathway_edges.tsv")
pathway_edges <- if (file.exists(pe_file)) {
  suppressWarnings(read_tsv(pe_file, col_types = cols(.default = "c"), comment = "#")) |>
    transmute(edge_id, pathway, source = trimws(source), target = trimws(target), effect, mechanism = na_if(mechanism, ""),
              context_entities = na_if(context_entities, ""), evidence = na_if(evidence, ""),
              citekey = na_if(citekey, ""), pmid = na_if(pmid, ""), notes = na_if(notes, ""),
              source_version = llmpp_version) |>
    left_join(distinct(pathways, pathway, slug), by = "pathway") |> relocate(slug, .after = pathway)
} else tibble(edge_id = character(0), pathway = character(0), slug = character(0), source = character(0),
              target = character(0), effect = character(0), mechanism = character(0), context_entities = character(0),
              evidence = character(0), citekey = character(0), pmid = character(0), notes = character(0),
              source_version = character(0))
stopifnot(!anyNA(pathway_edges$edge_id), !anyDuplicated(pathway_edges$edge_id),
          !anyNA(pathway_edges$slug),   # every edge belongs to a curated pathway
          !anyNA(pathway_edges$source), !anyNA(pathway_edges$target),
          all(pathway_edges$effect %in% c("activates", "inhibits", "binds", "required for")),
          all(is.na(pathway_edges$pmid) | grepl("^[0-9]+(;[0-9]+)*$", pathway_edges$pmid)))
pe_member <- paste(pathway_edges$slug, pathway_edges$source) %in% paste(pathways$slug, pathways$gene) |
  paste(pathway_edges$slug, pathway_edges$target) %in% paste(pathways$slug, pathways$gene)
stopifnot(all(pe_member))   # an edge between two context nodes belongs to some other pathway
uncited <- setdiff(na.omit(pathway_edges$citekey), citations$citekey)
if (length(uncited)) message("pathway_edges.tsv citekeys with no citations row: ", paste(uncited, collapse = ", "))

# --- pathway references: the reviews a pathway's membership follows as a whole (LLMPP
# resources/curated/pathway_references.tsv; one row per pathway and review, rules in its Readme)
pr_file <- file.path(curated_dir, "pathway_references.tsv")
pathway_references <- if (file.exists(pr_file)) {
  suppressWarnings(read_tsv(pr_file, col_types = cols(.default = "c"), comment = "#")) |>
    transmute(slug, scope = na_if(scope, ""), citekey = na_if(citekey, ""), pmid = na_if(pmid, ""),
              notes = na_if(notes, ""), source_version = llmpp_version)
} else tibble(slug = character(0), scope = character(0), citekey = character(0), pmid = character(0),
              notes = character(0), source_version = character(0))
stopifnot(all(pathway_references$slug %in% pathways$slug),   # every reference belongs to a curated pathway
          !anyNA(pathway_references$pmid), all(grepl("^[0-9]+$", pathway_references$pmid)),
          !anyDuplicated(pathway_references[, c("slug", "pmid")]))

# --- citekeys vs the maintained bibliography (Lymphopedia site repo: morinlab.bib + extra_references.bib) ---------
# Warns only: a citekey missing from the bibliography won't resolve on the site. Skipped if the bib files aren't found.
bib_dir <- Sys.getenv("LYMPHOPEDIA_BIB_DIR", path.expand("~/git/lymphopedia-site"))
bib_files <- file.path(bib_dir, c("morinlab.bib", "extra_references.bib"))
if (all(file.exists(bib_files))) {
  bib_keys <- unlist(lapply(bib_files, function(f)
    sub("^@[A-Za-z]+\\{([^,]+),.*$", "\\1", grep("^@[A-Za-z]+\\{", readLines(f, encoding = "UTF-8", warn = FALSE), value = TRUE))))
  split_keys <- function(x) { x <- unlist(strsplit(na.omit(as.character(x)), "[;,]")); x <- trimws(x); x[x != "" & x != "NA"] }
  confirmers <- vapply(gene_entity$extra, function(x) if (is.na(x)) NA_character_ else
    { v <- jsonlite::fromJSON(x)$Additional_Support; if (is.null(v)) NA_character_ else as.character(v) }, character(1))
  caveat_raw <- suppressWarnings(read_tsv(file.path(curated_dir, "misc", "citations_details.tsv"),
                                          col_types = cols(.default = "c"), name_repair = "unique_quiet"))
  caveat_text <- if ("caveat" %in% names(caveat_raw)) na.omit(caveat_raw$caveat) else character(0)
  caveat_keys <- unique(unlist(regmatches(caveat_text, gregexpr("(?<=@)[A-Za-z0-9_:-]+", caveat_text, perl = TRUE))))
  used <- list(
    `gene lists`          = c(gene_entity$citekey, gene_entity$effect_citekey, confirmers),
    `citations_details`   = citations$citekey,
    `caveats`             = caveat_keys,
    `gene_evidence`       = gene_evidence$citekey,
    `cn_drivers`          = cn_drivers$citekey,
    `sv_drivers`          = sv_drivers$citekey,
    `pathways`            = pathways$citekey,
    `pathway_edges`       = pathway_edges$citekey,
    `pathway_references`  = pathway_references$citekey)
  for (src in names(used)) {
    missing_bib <- setdiff(unique(split_keys(used[[src]])), bib_keys)
    if (length(missing_bib)) message(src, " citekeys missing from the maintained bibliography (", bib_dir, "): ",
                                     paste(sort(missing_bib), collapse = ", "))
  }
  uncited <- setdiff(caveat_keys, citations$citekey)
  if (length(uncited)) message("citekeys cited in caveats with no citations_details.tsv row: ", paste(uncited, collapse = ", "))
} else message("Maintained bibliography not found in ", bib_dir, "; citekeys not checked against it (set LYMPHOPEDIA_BIB_DIR)")

# --- dN/dS: GAMBL's dNdScv results (hg38 run), collected by data-raw/dndscv_results.R into inst/extdata ----------------
# dndscv: one row per gene model x pathology (gene = current symbol, gene_name = dNdScv's model name; entity = this
# database's entity name, the same as the pathology code). dndscv_runs: per-pathology cohort counts and run provenance.
dndscv <- read_tsv(file.path("inst", "extdata", "dndscv_hg38.tsv.gz"), col_types = cols(flag = "c", .default = "?"))
dndscv_runs <- read_tsv(file.path("inst", "extdata", "dndscv_hg38_runs.tsv"), col_types = cols(.default = "c"))
stopifnot(!anyDuplicated(dndscv[, c("pathology", "gene_name")]), setequal(dndscv$pathology, dndscv_runs$pathology))
# the database keeps every pathology's row for genes it knows about (curated, featured, aSHM) or that any run calls
# significant (q < 0.1 in any test); the whole table (~20,000 genes, 16 MB as SQLite) stays in the .tsv.gz
dndscv_sig <- dndscv |>
  filter(pmin(qglobal_cv, qmis_cv, qtrunc_cv, qallsubs_cv, qind_cv, na.rm = TRUE) < 0.1) |>
  pull(gene)
dndscv <- filter(dndscv, gene %in% c(gene_entity$gene, featured_genes$gene, ashm_regions$gene, dndscv_sig))

# --- hit rules: what counts as a hit for each gene in each entity (pathway figures, GAMBLR.utils) --------------------
# Derived here from the curated tables, never curated by hand, so they follow every curation change. One rule set per
# tier cut-off (max_tier 1, the default, and 2; tier 3 is never counted). Rule terms (space-separated, any one is a hit):
#   MUT          any non-silent coding mutation           MUT=TRUNC    truncating mutation
#   MUT=HOTSPOT  a mutation in a hotspot or curated region, resolved when applied (curated set, or the called set too)
#   AMP / GAIN / HOMDEL / LOSS   copy number at a curated CN driver's level   SV=<partners>   a curated driver SV
# rule_all counts any mutation; rule_conservative counts mutations matching the gene's role: lof -> truncating +
# hotspots, gof (incl. NEO) -> hotspots, unknown -> none. CN and SV terms are the same in both and come only from
# cn_drivers / sv_drivers for that gene and entity. A gene above max_tier in an entity with a curated list isn't counted
# there; entity "*" is the default for pathologies with no curated list (mutations only).
# Role evidence, strongest first, each from this entity, else the gene's other entities when they agree:
#   curated  mutation_effect (experimental evidence)        cn  direction of a curated CN driver (gain gof, loss lof)
#   sv       driver SV with an IG partner (activation: gof; non-IG partners give no direction)
#   dnds     GAMBL dNdScv pattern, q < 0.1: truncating or indel selected lof, missense only gof (aSHM and blacklisted
#            genes left out). Inferred, so used only on request: role_inferred / rule_conservative_inferred.
derive_hit_rules <- function(gene_entity, cn_drivers, sv_drivers, dndscv, max_tier) {
  ge <- as.data.frame(gene_entity[!is.na(gene_entity$tier) & gene_entity$tier <= max_tier, ])
  cn <- as.data.frame(cn_drivers[!is.na(cn_drivers$gene), ])
  sv <- as.data.frame(sv_drivers)
  role_of <- function(eff) ifelse(eff %in% "LOF", "lof", ifelse(eff %in% c("GOF", "NEO"), "gof", NA_character_))
  sig <- function(q) !is.na(q) & q < 0.1
  dn <- as.data.frame(dndscv)
  dn$role <- ifelse(sig(dn$qtrunc_cv) | sig(dn$qind_cv), "lof", ifelse(sig(dn$qmis_cv), "gof", NA_character_))
  cur <- data.frame(gene = ge$gene, entity = ge$entity, role = role_of(ge$mutation_effect))
  sources <- list(
    curated = cur[!is.na(cur$role), ],
    cn = unique(data.frame(gene = cn$gene, entity = cn$entity, role = ifelse(cn$direction == "gain", "gof", "lof"))),
    sv = unique(data.frame(gene = sv$gene, entity = sv$entity, role = "gof")[grepl("\\bIG[HKL]\\b", sv$partners), ]),
    dnds = dn[!is.na(dn$role) & !as.logical(dn$ashm) %in% TRUE & !as.logical(dn$blacklisted) %in% TRUE,
              c("gene", "entity", "role")])
  pick <- function(ev, g, e) {
    own <- unique(ev$role[ev$gene %in% g & ev$entity %in% e])
    if (length(own)) return(c(if (length(own) == 1) own else "conflict", "own"))
    oth <- unique(ev$role[ev$gene %in% g & !ev$entity %in% e])
    if (length(oth)) c(if (length(oth) == 1) oth else "conflict", "other") else c(NA_character_, NA_character_)
  }
  resolve <- function(got, use) {
    for (k in use) if (!is.na(got[[k]][1]) && got[[k]][1] != "conflict")
      return(c(got[[k]][1], paste0(k, if (got[[k]][2] == "other") "_other" else "")))
    c("unknown", if (any(vapply(got[use], `[`, "", 1) %in% "conflict")) "conflict" else "none")
  }
  cn_term <- c(amplification = "AMP", gain = "GAIN", deep_loss = "HOMDEL", loss = "LOSS")
  keys <- unique(rbind(ge[, c("gene", "entity")], cn[, c("gene", "entity")], sv[, c("gene", "entity")]))
  keys <- rbind(keys, data.frame(gene = unique(ge$gene), entity = "*"))   # defaults: genes within max_tier somewhere
  rows <- lapply(seq_len(nrow(keys)), function(i) {
    g <- keys$gene[i]; e <- keys$entity[i]
    own <- ge[ge$gene %in% g & ge$entity %in% e, ]
    got <- lapply(sources, pick, g = g, e = if (e == "*") "" else e)
    evidence <- unlist(lapply(names(got), function(k) if (!is.na(got[[k]][1]))
      paste0(k, ":", got[[k]][1], if (got[[k]][2] == "other") "(other entities)" else "")))
    r <- resolve(got, c("curated", "cn", "sv"))
    ri <- resolve(got, names(sources))
    counts_mut <- nrow(own) > 0 || e == "*"
    mut_rule <- function(role) if (!counts_mut) character(0) else
      switch(role, lof = c("MUT=TRUNC", "MUT=HOTSPOT"), gof = "MUT=HOTSPOT", unknown = character(0))
    c_rows <- cn[cn$gene %in% g & cn$entity %in% e, ]
    s_rows <- sv[sv$gene %in% g & sv$entity %in% e, ]
    cnsv <- c(unname(unique(cn_term[c_rows$cn_level])),
              if (nrow(s_rows)) paste0("SV=", paste(unique(unlist(strsplit(s_rows$partners, ";"))), collapse = ",")))
    roles <- unique(na.omit(vapply(got, `[`, "", 1)))
    data.frame(max_tier = as.integer(max_tier), gene = g, entity = e,
               tier = if (nrow(own)) as.integer(own$tier[1]) else NA_integer_,
               role = r[1], role_source = r[2], role_evidence = paste(evidence, collapse = "; "),
               evidence_disagrees = length(setdiff(roles, "conflict")) > 1,
               rule_all = paste(c(if (counts_mut) "MUT", cnsv), collapse = " "),
               rule_conservative = paste(c(mut_rule(r[1]), cnsv), collapse = " "),
               role_inferred = if (r[1] == "unknown" && startsWith(ri[2], "dnds")) ri[1] else NA_character_,
               rule_conservative_inferred = paste(c(mut_rule(ri[1]), cnsv), collapse = " "),
               source_version = llmpp_version, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  out[order(out$gene, out$entity == "*", out$entity), ]
}
hit_rules <- rbind(derive_hit_rules(gene_entity, cn_drivers, sv_drivers, dndscv, 1),
                   derive_hit_rules(gene_entity, cn_drivers, sv_drivers, dndscv, 2))
rownames(hit_rules) <- NULL
stopifnot(!anyDuplicated(hit_rules[, c("max_tier", "gene", "entity")]))
disagree <- hit_rules[hit_rules$max_tier == 1 & hit_rules$evidence_disagrees & hit_rules$entity != "*", ]
if (nrow(disagree)) message("hit_rules: ", nrow(disagree), " tier-1 gene x entity rows whose role evidence disagrees ",
                            "(strongest source used): ", paste(unique(disagree$gene), collapse = ", "))

# --- gene biotypes: which curated genes have no protein-coding sequence (lncRNAs, miRNAs) ---------------------------
# from Ensembl, fetched once into data-raw/gene_biotypes.tsv so the build needs no network; tools count "any mutation in
# the gene" for the non-coding ones instead of coding mutations
gene_biotypes <- utils::read.delim("data-raw/gene_biotypes.tsv", comment.char = "#", colClasses = "character")
stopifnot(identical(names(gene_biotypes), c("gene", "biotype", "ensembl_source")), !anyDuplicated(gene_biotypes$gene))
missing_biotype <- setdiff(unique(c(gene_entity$gene, ashm_regions$gene[ashm_regions$gene != "None"], classifier_genes$gene,
                                     featured_genes$gene, na.omit(cn_drivers$gene), sv_drivers$gene)),
                           gene_biotypes$gene)
if (length(missing_biotype)) message("No biotype for ", length(missing_biotype), " gene(s) (refresh gene_biotypes.tsv): ",
                                     paste(head(missing_biotype, 10), collapse = ", "))

# --- write the database -------------------------------------------------------
if (file.exists(out_db)) file.remove(out_db)
con <- dbConnect(RSQLite::SQLite(), out_db)
on.exit(dbDisconnect(con))

dbWriteTable(con, "gene_entity", as.data.frame(gene_entity), overwrite = TRUE)
dbWriteTable(con, "ashm_regions", as.data.frame(ashm_regions), overwrite = TRUE)
dbWriteTable(con, "citations", as.data.frame(citations), overwrite = TRUE)
dbWriteTable(con, "classifier_genes", as.data.frame(classifier_genes), overwrite = TRUE)
dbWriteTable(con, "gene_biotypes", as.data.frame(gene_biotypes), overwrite = TRUE)
dbWriteTable(con, "featured_genes", as.data.frame(featured_genes), overwrite = TRUE)
dbWriteTable(con, "gene_groups", as.data.frame(gene_groups), overwrite = TRUE)
dbWriteTable(con, "cn_drivers", as.data.frame(cn_drivers), overwrite = TRUE)
dbWriteTable(con, "sv_drivers", as.data.frame(sv_drivers), overwrite = TRUE)
dbWriteTable(con, "dndscv", as.data.frame(dndscv), overwrite = TRUE)
dbWriteTable(con, "dndscv_runs", as.data.frame(dndscv_runs), overwrite = TRUE)
dbWriteTable(con, "hit_rules", hit_rules, overwrite = TRUE)
dbWriteTable(con, "pathways", as.data.frame(pathways), overwrite = TRUE)
dbWriteTable(con, "pathway_edges", as.data.frame(pathway_edges), overwrite = TRUE)
dbWriteTable(con, "pathway_references", as.data.frame(pathway_references), overwrite = TRUE)
dbWriteTable(con, "build_info", data.frame(
  key   = c("source", "source_version", "built_at", "builder"),
  value = c("LLMPP resources/curated", llmpp_version,
            format(Sys.time(), tz = "UTC", usetz = TRUE),
            "data-raw/build_reference_db.R")
), overwrite = TRUE)

dbExecute(con, "CREATE INDEX idx_ge_gene ON gene_entity(gene)")
dbExecute(con, "CREATE INDEX idx_ge_entity ON gene_entity(entity)")
dbExecute(con, "CREATE INDEX idx_ge_tier ON gene_entity(tier)")
dbExecute(con, "CREATE INDEX idx_ashm_gene ON ashm_regions(gene)")
dbExecute(con, "CREATE INDEX idx_cn_gene ON cn_drivers(gene)")
dbExecute(con, "CREATE INDEX idx_sv_gene ON sv_drivers(gene)")
dbExecute(con, "CREATE INDEX idx_dndscv_gene ON dndscv(gene)")
dbExecute(con, "CREATE INDEX idx_hit_rules_gene ON hit_rules(gene)")
dbExecute(con, "CREATE INDEX idx_pathways_slug ON pathways(slug)")
dbExecute(con, "CREATE INDEX idx_pathway_edges_slug ON pathway_edges(slug)")
dbExecute(con, "CREATE UNIQUE INDEX idx_cite_key ON citations(citekey)")
dbExecute(con, "CREATE INDEX idx_classifier_gene ON classifier_genes(gene)")
dbExecute(con, "CREATE UNIQUE INDEX idx_biotype_gene ON gene_biotypes(gene)")

cat(sprintf("Wrote %s\n  gene_entity : %d rows (%d genes, %d entities; %d PMIDs filled from citations)\n  citations   : %d studies\n  ashm_regions: %d rows\n  classifiers : %d gene features (%d genes)\n  hit_rules   : %d rows (max_tier 1: %d)\n  pathways    : %d genes in %d pathways (%d edges, %d references)\n  version     : %s\n",
            out_db, nrow(gene_entity), dplyr::n_distinct(gene_entity$gene),
            dplyr::n_distinct(gene_entity$entity), n_filled, nrow(citations),
            nrow(ashm_regions), nrow(classifier_genes), dplyr::n_distinct(classifier_genes$gene),
            nrow(hit_rules), sum(hit_rules$max_tier == 1), nrow(pathways), dplyr::n_distinct(pathways$slug), nrow(pathway_edges),
            nrow(pathway_references), llmpp_version))
