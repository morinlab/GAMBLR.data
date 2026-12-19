# --- Working directory & config -------------------------------------------
# Run from the GAMBLR.data checkout (holds inst/extdata and data/); override
# with the GAMBLR_DATA_ROOT env var. No hard-coded paths.
PKG_ROOT <- Sys.getenv("GAMBLR_DATA_ROOT", unset = getwd())
stopifnot(dir.exists(PKG_ROOT))
setwd(PKG_ROOT)

library(readxl)
library(GAMBLR)
library(parallel)
library(tidyverse)

# GAMBLR.results locates GSC data via config.yml (repo_base / project_base).
# check_config_and_value() looks first in the working directory, then falls back
# to the copy shipped in GAMBLR.results/inst/extdata. As a last resort (and to
# cover any direct config::get() calls), point R_CONFIG_FILE at that shipped
# config when nothing else provides one.
if (!file.exists("config.yml") && !nzchar(Sys.getenv("R_CONFIG_FILE"))) {
    Sys.setenv(R_CONFIG_FILE = system.file("extdata", "config.yml",
                                            package = "GAMBLR.results"))
}

# get_gambl_metadata()'s min_corrected_cov QC filter (default 15x) can drop
# samples that were previously part of a released bundle out of a fresh one
# (e.g. 01-16433_tumorA/B: FFPE genomes with coverage under the bar, silently
# excluded, taking all their SNVs with them). Disable it for bundle assembly
# so a rebuild doesn't lose samples that are already in the released dataset.
# Shadows the package function for the rest of this script, so every call
# site (there are ~13) picks this up in one place.
get_gambl_metadata <- function(...) {
    GAMBLR.results::get_gambl_metadata(..., min_corrected_cov = 0) %>%
        standardize_coo()
}

# The gambl metadata spells an unclassified COO call both "UNCLASS" and
# "Unclassified" (and the published sheets vary too). Force one spelling,
# UNCLASS, everywhere in the bundle so COO groupings don't split in two.
# Applied in the wrapper above and again to the final public sample_meta.
standardize_coo <- function(df, cols = c("COO_consensus")) {
    for (col in intersect(cols, colnames(df))) {
        df[[col]] <- ifelse(
            grepl("^unclass(ified)?$", trimws(df[[col]]), ignore.case = TRUE),
            "UNCLASS",
            df[[col]]
        )
    }
    df
}

# Global variables definition
colnames_for_bundled_meta <- c(
    "patient_id",
    "sample_id",
    "Tumor_Sample_Barcode",
    "seq_type",
    "sex",
    "COO_consensus",
    "lymphgen",
    "genetic_subgroup",
    "EBV_status_inf",
    "cohort",
    "pathology",
    "reference_PMID"
)

pmids <- list(
    "Dreval_FL" = 37084389,
    "Grande_BL" = 30617194,
    "Thomas_BL" = 36201743,
    "Reddy_DLBCL" = 28985567,
    "Schmitz_DLBCL" = 29641966,
    "Chapuy_DLBCL" = 29713087,
    "Chapuy_other" = 22343534,
    "Arthur_DLBCL" = 30275490,
    "Hilton_DLBCL" = 37319384,
    "Morin_2013" = 23699601,
    "Kridel_FL" = 27959929,
    "Wienand_cHL" = 31816062,
    "Morin_2016" = 26647218,
    "Pararajalingam_MCL" = 32160292,
    "Nadeu_MCL" = 32584970,
    "Kalmbach_FL" = 37563306,
    "Zhou_BL" = 31300419,
    "Lopez_BL" = 30926794,
    "Collinge_HGBL" = 40674706,
    "Mottok_PMBCL" = 31292115,
    "Schleussner_PMBCL" = 37935654,
    "Chapuy_PMBL" = 31697821,
    "Maura_cHL" = 36723991
)

# NCI_DLBCL_Golub mixes exomes from three studies, one per pathology: DLBCL (Lohr 2012), cHL (Wienand 2019) and PMBCL
# (Chapuy 2019: its 37 PMBLs, 2 of them first sequenced for Lohr 2012, deposited in the same dbGaP study, phs000450)
golub_studies <- data.frame(
    pathology = c("DLBCL", "cHL", "PMBCL"),
    study = c("Lohr", "Wienand", "Chapuy_PMBL"),
    reference_PMID = c(pmids$Chapuy_other, pmids$Wienand_cHL, pmids$Chapuy_PMBL)
)

maf_columns_to_keep <- c(
    "RefSeq",
    "Protein_position",
    # Carries genome/capture provenance through every select(all_of(all_cols))/
    # select(any_of(all_cols)) call below, so a sample_id with both seq_types
    # doesn't become indistinguishable once its rows are merged (see
    # GAMBLR.results::get_ssm_by_regions(), which now stamps this per-row).
    "maf_seq_type"
)

all_cols <- c(
    names(GAMBLR.helpers:::maf_header[1:45]),
    maf_columns_to_keep
)

# restrict to the most inclusive DLBCL gene list. Expanded to include known
# aliases (e.g. old/new HGNC histone names) so the Hugo_Symbol %in%
# all_lymphoma_genes filters below don't drop rows annotated under a gene's
# other name.
# The genes Lymphopedia has pages for -- tier 1 in at least one entity in the LLMPP gene lists, every aSHM gene
# (MIR142 for MIR142HG), every gene with a mutation feature in a GAMBL classifier (LymphGen, DLBClass; the
# classifier_genes table), the curated featured genes (the featured_genes table), the genes of Lymphopedia's
# group pages (the gene_groups table) and genes significant in GAMBL's dNdScv runs (the dndscv table), all from this
# package's reference database, minus data-raw/bundle_gene_exclusions.tsv. Nothing else: tier 2/3-only
# genes aren't added (about 113 Mb more of windows; decision 2026-11-28), and the older comprehensive DLBCL list
# (lymphoma_genes_comprehensive) was dropped 2026-12-05 (Ryan): 79 genes outside these rules, ~19% of the bundle's
# mutation rows.
site_genes <- local({
    con <- DBI::dbConnect(RSQLite::SQLite(), "inst/extdata/gambl_reference.db", flags = RSQLite::SQLITE_RO)
    on.exit(DBI::dbDisconnect(con))
    tier1 <- DBI::dbGetQuery(con, "SELECT DISTINCT gene FROM gene_entity WHERE tier = 1")$gene
    ashm <- DBI::dbGetQuery(con, "SELECT DISTINCT gene FROM ashm_regions WHERE gene != 'None'")$gene
    stopifnot("rebuild the reference database first (data-raw/build_reference_db.R)" =
                  "classifier_genes" %in% DBI::dbListTables(con))
    classifier <- DBI::dbGetQuery(con, "SELECT DISTINCT gene FROM classifier_genes WHERE data_type = 'ssm'")$gene
    # curated extras (LLMPP lymphopedia_featured_genes.tsv), e.g. tier 2 genes Lymphopedia features
    featured <- if ("featured_genes" %in% DBI::dbListTables(con)) DBI::dbGetQuery(con, "SELECT gene FROM featured_genes")$gene
                else character(0)
    # genes of Lymphopedia's group pages (LLMPP lymphopedia_gene_groups.tsv), e.g. the IGH constant genes
    grouped <- if ("gene_groups" %in% DBI::dbListTables(con)) DBI::dbGetQuery(con, "SELECT gene FROM gene_groups")$gene
               else character(0)
    # genes under positive selection in GAMBL's own dNdScv runs (global q < 0.1 in any entity; blacklisted genes have
    # no q values), added 2026-12-06 (Ryan), e.g. BCOR, INO80 and KDM6A in DLBCL; IG genes included (the site handles
    # them separately)
    dnds <- if ("dndscv" %in% DBI::dbListTables(con))
                DBI::dbGetQuery(con, "SELECT DISTINCT gene FROM dndscv WHERE qglobal_cv < 0.1")$gene else character(0)
    # reviewed exceptions, never loaded (data-raw/bundle_gene_exclusions.tsv)
    excluded <- read.delim("data-raw/bundle_gene_exclusions.tsv", comment.char = "#")$gene
    genes <- unique(c(tier1, ashm, ifelse(ashm == "MIR142HG", "MIR142", ashm), classifier, featured, grouped, dnds))
    setdiff(genes, excluded)
})
all_lymphoma_genes <- GAMBLR.utils::expand_gene_aliases(unique(site_genes))

# Which of a site gene's SLMS-3 calls are loaded (decision 2026-12-06, Ryan). By default only coding and splice calls
# (GAMBLR.data:::coding_class: non-silent coding, Silent, Splice_Site, Splice_Region, Translation_Start_Site), since
# whole-gene windows were mostly intronic and flanking calls nothing uses. The whole window is kept for:
#   - aSHM genes (their non-coding mutations are the point),
#   - genes with no coding calls at all in the pull (non-coding genes, e.g. MALAT1, NEAT1),
#   - genes in data-raw/bundle_full_gene_body.tsv (e.g. HNRNPH1),
# and non-coding calls are also kept within 4 kb either side of the TSS of genes with a LymphGen tss4kb feature
# (Synon: silent and non-coding mutations near the TSS). Publication MAFs and the cell lines' genome-wide pull keep
# their existing (published) configuration. genome_coverage records the scope of each window.
full_body_genes <- local({
    con <- DBI::dbConnect(RSQLite::SQLite(), "inst/extdata/gambl_reference.db", flags = RSQLite::SQLITE_RO)
    on.exit(DBI::dbDisconnect(con))
    ashm <- DBI::dbGetQuery(con, "SELECT DISTINCT gene FROM ashm_regions WHERE gene != 'None'")$gene
    listed <- read.delim("data-raw/bundle_full_gene_body.tsv", comment.char = "#")$gene
    GAMBLR.utils::expand_gene_aliases(unique(c(ashm, ifelse(ashm == "MIR142HG", "MIR142", ashm), listed)))
})
tss_genes <- local({
    con <- DBI::dbConnect(RSQLite::SQLite(), "inst/extdata/gambl_reference.db", flags = RSQLite::SQLITE_RO)
    on.exit(DBI::dbDisconnect(con))
    g <- DBI::dbGetQuery(con, "SELECT DISTINCT gene FROM classifier_genes
                               WHERE classifier = 'LymphGen' AND data_type = 'ssm' AND feature LIKE '%tss4kb'")$gene
    setdiff(g, full_body_genes)
})
TSS_WINDOW_BP <- 4000
tss_windows <- function(build) {
    w <- GAMBLR.utils::get_gene_tss(tss_genes, genome_build = build, window = c(-TSS_WINDOW_BP, TSS_WINDOW_BP))
    data.frame(chrom = sub("^chr", "", as.character(w$chrom)), start = w$window_start, end = w$window_end,
               gene = w$gene)
}
message("[DIAG] gene scope: ", length(full_body_genes), " full-body symbols (with aliases); TSS +/- ", TSS_WINDOW_BP,
        " bp for ", length(tss_genes), " LymphGen tss4kb genes: ", paste(tss_genes, collapse = ", "))

# Genes whose grch37 SLMS-3 annotation is replaced by their hg38 calls lifted to grch37 (hg38 annotation kept): the
# grch37 annotation is wrong for them and re-annotating every sample isn't practical (decision 2026-11-28).
#   MAP3K14: grch37 annotates on a non-coding transcript (ENST00000344686), so coding changes are "RNA", and calls in
#            the 3' end (overlapping MAP3K14-AS1) aren't labelled MAP3K14 at all; hg38 uses ENST00000376926.
#   LCOR:    grch37 mixes transcripts, mostly the short isoform (ENST00000286067, protein positions 310 lower than
#            hg38's full-length ENST00000421806), so calls in the long isoform's exons are 5' flank and some intronic
#            calls are missense.
hg38_annotated_genes <- c("MAP3K14", "LCOR")

# Read-through symbols that SLMS-3's annotation gives to calls in a lymphoma gene's own coding sequence, in both builds,
# so the gene loses most of its calls to the Hugo_Symbol filter (decision 2026-12-04):
#   CSNK2B: most CSNK2B calls are annotated on the CSNK2B-LY6G5B-1181 read-through (grch37 ENST00000375880; hg38 calls it
#           AL662899.4, ENST00000617558), whose protein numbering is 19 residues behind CSNK2B's (read-through Q182* is
#           CSNK2B Q201*). In GAMBL DLBCL, 20 of 26 non-silent CSNK2B calls carried the read-through symbol.
# Calls inside the gene (gene coordinates, per build) get its symbol and their protein positions shifted by the offset;
# Transcript_ID and HGVSc stay the read-through's. Calls in the read-through's other part (LY6G5B) are left alone.
readthrough_relabel <- data.frame(
    symbol = c("CSNK2B-LY6G5B-1181", "AL662899.4"),
    projection = c("grch37", "hg38"),
    gene = "CSNK2B",
    chrom = "6",
    start = c(31633013, 31665226),
    end = c(31638120, 31670343),
    protein_offset = 19
)
shift_protein <- function(x, offset) {
    # first residue number in p.Gln182Ter / p.Q182* / 182/215 / 182-183 strings
    out <- x
    has <- !is.na(x) & grepl("[0-9]", x)
    out[has] <- vapply(x[has], function(s) {
        m <- regmatches(s, gregexpr("[0-9]+", s))[[1]]
        pieces <- regmatches(s, gregexpr("[0-9]+", s), invert = TRUE)[[1]]
        # shift every residue number except a trailing protein length after "/"
        shifted <- as.character(as.integer(m) + offset)
        if (grepl("/[0-9]+$", s)) shifted[length(shifted)] <- m[length(m)]
        paste0(c(rbind(pieces[-length(pieces)], shifted), pieces[length(pieces)]), collapse = "")
    }, character(1))
    out
}
relabel_readthrough <- function(maf, projection) {
    rules <- readthrough_relabel[readthrough_relabel$projection == projection, , drop = FALSE]
    for (i in seq_len(nrow(rules))) {
        r <- rules[i, ]
        hit <- maf$Hugo_Symbol %in% r$symbol & sub("^chr", "", as.character(maf$Chromosome)) == r$chrom &
            maf$Start_Position >= r$start & maf$Start_Position <= r$end
        hit[is.na(hit)] <- FALSE
        if (!any(hit)) next
        maf$Hugo_Symbol[hit] <- r$gene
        for (col in intersect(c("HGVSp_Short", "HGVSp", "Protein_position"), colnames(maf))) {
            maf[[col]][hit] <- shift_protein(as.character(maf[[col]][hit]), r$protein_offset)
        }
        message(sprintf("[DIAG] relabel_readthrough(%s): %d %s call(s) -> %s (protein positions +%d)",
                        projection, sum(hit), r$symbol, r$gene, r$protein_offset))
    }
    maf
}
message("[DIAG] gene windows for ", length(all_lymphoma_genes), " gene symbols (with aliases)")

# Captured once, up front -- referenced by pull_data()'s diagnostics below.
# GAMBLR.data:::coding_class is a lazy-loaded internal object; reading it on
# every pull_data() call (deep into Phase 4) instead of once here means any
# mid-run change to the installed GAMBLR.data package (e.g. a concurrent
# devtools::install()) can hit a missing/replaced .rdb file well after this
# script started, rather than failing fast at startup if at all.
diag_coding_class <- GAMBLR.data:::coding_class

# Built once, reused by every get_ssm_by_regions() call below that wants only
# lymphoma-gene mutations. Restricting via tabix -R (region) instead of
# pulling every mutation for a sample set is the performance win; every call
# site still adds `filter(Hugo_Symbol %in% all_lymphoma_genes)` afterward on
# the now-small result, because gene_to_region()'s coordinates and VEP's
# Hugo_Symbol assignment don't always agree at gene boundaries -- without the
# post-filter, mutations from overlapping/neighbouring genes and non-coding
# loci (e.g. AC/AL/AF-prefixed lncRNA transcripts) leak in as false "gains".
# GENE_PAD_BP widens the tabix window itself so real target-gene mutations
# just outside gene_to_region()'s exact span (promoter/UTR/annotation-source
# discrepancies) aren't lost before the Hugo_Symbol filter even sees them;
# the filter makes over-padding cheap (extra I/O, not incorrect inclusion).
# 10kb is a 2x margin over VEP's default 5kb upstream/downstream annotation
# window (the likely source of Hugo_Symbol on these rows) -- e.g. an ID3
# variant 4.2kb upstream of its TSS (well inside VEP's 5kb default, but
# outside a 2kb pad) was confirmed lost under the old 2000bp value.
GENE_PAD_BP <- 10000
lymphoma_genes_bed_grch37 <- create_bed_data(
    gene_to_region(gene_symbol = all_lymphoma_genes, projection = "grch37",
                   return_as = "bed", pad_length = GENE_PAD_BP),
    genome_build = "grch37"
)
lymphoma_genes_bed_hg38 <- create_bed_data(
    gene_to_region(gene_symbol = all_lymphoma_genes, projection = "hg38",
                   return_as = "bed", pad_length = GENE_PAD_BP),
    genome_build = "hg38"
)

# Wraps an expression, printing its wall-clock time; returns the expression's
# value unchanged. Used below to benchmark get_ssm_by_samples()
# (subset_from_merge TRUE vs FALSE, per-sample loop) against
# get_ssm_by_regions() (tabix -R) at each call site, to decide which
# approach to standardize on for each use case.
time_it <- function(label, expr) {
    t0 <- Sys.time()
    result <- expr
    elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    message(sprintf("[TIMING] %-55s %8.1fs", label, elapsed))
    result
}

##### Importing SLMS-3 variants
# Reused by the single consolidated SLMS-3 pull in Phase 4 below (and by
# nothing else -- every cohort-specific SLMS-3 pull that used to call this
# once per cohort block has been removed; see Phase 4).
pull_data <- function(
        pull_meta,
        pull_projection = "grch37"
    ){
    lymphoma_genes_bed <- if(pull_projection == "grch37") lymphoma_genes_bed_grch37 else lymphoma_genes_bed_hg38

    # label identifies this specific call (projection x seq_type) in the log,
    # since pull_data() is called 4 times per build (genome/capture x
    # grch37/hg38) -- without this, diagnostics from different calls would
    # be indistinguishable in the log.
    call_label <- sprintf("pull_data(%s, seq_type=%s, n=%d samples)",
                           pull_projection,
                           paste(unique(pull_meta$seq_type), collapse = "/"),
                           n_distinct(pull_meta$sample_id))
    message(sprintf("[DIAG] %s: starting", call_label))
    diag_summary(pull_meta, paste0(call_label, ": input metadata"), study_col = NULL)

    raw <- get_ssm_by_regions(
        regions_bed = lymphoma_genes_bed,
        these_samples_metadata = pull_meta,
        basic_columns = FALSE,
        projection = pull_projection
    )

    # Catches exactly the kind of silent, no-error data loss this
    # investigation is chasing: if get_ssm_by_regions() only partially read
    # an underlying file, readr/vroom's parsing-problem log (normally only
    # surfaced as a generic console warning) is captured here per-call
    # instead, so a future run can show precisely which rows/columns had
    # problems rather than just that "one or more parsing issues" occurred
    # somewhere in the whole build.
    probs <- tryCatch(readr::problems(raw), error = function(e) NULL)
    n_probs <- if (!is.null(probs)) nrow(probs) else NA_integer_
    message(sprintf("[DIAG] %s: raw get_ssm_by_regions() = %d rows, %d distinct Tumor_Sample_Barcode, %s parsing problem(s)",
                     call_label, nrow(raw), n_distinct(raw$Tumor_Sample_Barcode),
                     if (is.na(n_probs)) "unknown (problems() not applicable to this object)" else n_probs))
    if (!is.null(probs) && nrow(probs) > 0) {
        message(sprintf("[DIAG] %s: parsing problem detail (up to 20 rows):", call_label))
        print(utils::head(probs, 20))
    }
    diag_summary_maf(raw, paste0(call_label, ": raw, pre Hugo_Symbol filter, all Variant_Classifications"))
    diag_summary_maf(raw %>% filter(Variant_Classification %in% diag_coding_class),
                      paste0(call_label, ": raw, pre Hugo_Symbol filter, coding-classified only"))

    slms3 <- relabel_readthrough(raw, pull_projection) %>%
    filter(Hugo_Symbol %in% all_lymphoma_genes) %>%
    select(
        all_of(all_cols)
    )

    diag_summary_maf(slms3, paste0(call_label, ": final, post Hugo_Symbol filter, all Variant_Classifications"))
    diag_summary_maf(slms3 %>% filter(Variant_Classification %in% diag_coding_class),
                      paste0(call_label, ": final, post Hugo_Symbol filter, coding-classified only"))

    return(slms3)
}


# --- Diagnostics -------------------------------------------------------------
# Prints per-study row/sample counts at a labeled checkpoint, so a build's
# log shows exactly where a cohort's count changes (or unexpectedly drops)
# in real time, instead of only being discoverable afterward via a separate
# GSC session against the finished DB. sample_col/study_col differ across
# checkpoints (metadata frames use sample_id + study or cohort; maf-shaped
# frames use Tumor_Sample_Barcode and carry no inline study column at all --
# use diag_summary_maf for those).
diag_summary <- function(df, label, sample_col = "sample_id", study_col = "study") {
    message(sprintf("[DIAG] %s: %d rows, %d distinct %s", label, nrow(df), n_distinct(df[[sample_col]]), sample_col))
    if (!is.null(study_col) && study_col %in% names(df)) {
        summary_tbl <- df %>%
            group_by(.data[[study_col]]) %>%
            summarise(n_rows = n(), n_samples = n_distinct(.data[[sample_col]]), .groups = "drop") %>%
            arrange(desc(n_rows))
        print(as.data.frame(summary_tbl))
    }
    invisible(df)
}

# Same idea for maf/ashm-shaped frames: no inline study column, so study is
# looked up via sample_study. A sample in >1 study is counted once per study
# it belongs to (matching how sample_study itself works), so totals across
# studies can exceed nrow(df) -- that's expected, not a bug.
diag_summary_maf <- function(df, label, study_lookup = sample_data$sample_study) {
    message(sprintf("[DIAG] %s: %d rows, %d distinct Tumor_Sample_Barcode", label, nrow(df), n_distinct(df$Tumor_Sample_Barcode)))
    summary_tbl <- df %>%
        left_join(study_lookup %>% select(sample_id, study), by = c("Tumor_Sample_Barcode" = "sample_id"), relationship = "many-to-many") %>%
        group_by(study) %>%
        summarise(n_rows = n(), n_samples = n_distinct(Tumor_Sample_Barcode), .groups = "drop") %>%
        arrange(desc(n_rows))
    print(as.data.frame(summary_tbl))
    invisible(df)
}

# Prints which of before_ids are missing from after_ids -- for catching
# silent-filter row loss (e.g. a get_gambl_metadata() re-fetch that quietly
# drops sample_ids not present in the live source) at the exact step it
# happens, instead of guessing after the fact.
diag_missing <- function(before_ids, after_ids, label) {
    missing <- setdiff(before_ids, after_ids)
    message(sprintf("[DIAG] %s: %d of %d input ids missing after this step%s",
                     label, length(missing), length(before_ids),
                     if (length(missing) > 0) paste0(" (e.g. ", paste(head(missing, 5), collapse = ", "), ")") else ""))
    invisible(missing)
}


# ============================================================================
# Phase 1: metadata (and, where genuinely distinct per-paper data exists,
# Publication-pipeline SSM calls) for every cohort. No SLMS-3 pulling here --
# that used to happen per-cohort-block, which silently duplicated mutation
# rows whenever a sample belonged to more than one cohort (confirmed: e.g.
# the Dreval FL x Hilton trios overlap). Every cohort below also builds a
# small (sample_id, study, study_id, reference_PMID) frame, assembled into
# the new sample_study table in Phase 2 -- this replaces the old inline
# `Study =` tagging on mutation rows entirely, for every pipeline, so cohort
# membership is tracked once per sample instead of once per mutation row.
# ============================================================================

# --- Thomas BL (grch37, genome) --------------------------------------------
# It has more patients and also contains sample ids, not just patient ids
bl_data <- list()

bl_data$meta <- read_xlsx("inst/extdata/studies/BL_Thomas.xlsx", sheet = 1)

bl_data$meta_to_bundle <- data.frame(
    bl_data$meta$`Patient barcode`,
    bl_data$meta$`Genome sample id`,
    bl_data$meta$`Genome sample id`,
    rep("genome", nrow(bl_data$meta)),
    bl_data$meta$Sex,
    rep(NA, nrow(bl_data$meta)),
    rep(NA, nrow(bl_data$meta)),
    rep(NA, nrow(bl_data$meta)),
    bl_data$meta$`EBV status`,
    rep("BL_Thomas", nrow(bl_data$meta)),
    rep("BL", nrow(bl_data$meta)),
    rep(pmids$Thomas_BL, nrow(bl_data$meta))
)

colnames(bl_data$meta_to_bundle) <- colnames_for_bundled_meta

bl_data$meta_to_bundle <- bl_data$meta_to_bundle %>%
    filter(! sample_id == "NA") %>%
    arrange(sample_id)

bl_data$meta_to_bundle <- read_xlsx(
        "inst/extdata/studies/BL_Thomas.xlsx",
        sheet = 12
    ) %>%
    rename("sample_id" = "Patient barcode") %>%
    filter(sample_id %in% bl_data$meta_to_bundle$sample_id) %>%
    select(sample_id, Subgroup) %>%
    right_join(
        bl_data$meta_to_bundle,
        .
    ) %>%
    mutate(genetic_subgroup = Subgroup) %>%
    select(- Subgroup)

diag_summary(bl_data$meta_to_bundle, "bl_data$meta_to_bundle", study_col = "cohort")

# Where each Thomas BL patient was treated (Table S1's "Tissue source site"), and its country: the paper's survival
# analyses left out Uganda and Brazil (missing data and batch effects), so a test of its claims needs them. Joined onto
# the BL_Thomas samples in the metadata fixing below; NA for every other study.
site_country_of <- c(
    "BC Cancer" = "Canada", "Belo Horizonte" = "Brazil", "Children's Oncology Group" = "USA",
    "Lyon University Hospital" = "France", "Massachusetts General Hospital" = "USA",
    "Memorial Sloan Kettering Cancer Center" = "USA", "National Cancer Institude" = "USA",
    "Robert-Bosch Hospital" = "Germany", "St Mary's Lacor Hospital" = "Uganda",
    "St. Jude Children's Research Hospital" = "USA", "Uganda Cancer Institute" = "Uganda",
    "Washington University in St. Louis" = "USA")
bl_sites <- bl_data$meta %>%
    transmute(sample_id = `Genome sample id`, tissue_source_site = `Tissue source site`,
              site_country = unname(site_country_of[`Tissue source site`])) %>%
    filter(!is.na(sample_id), sample_id != "NA")
stopifnot(!anyNA(bl_sites$site_country[!is.na(bl_sites$tissue_source_site)]))

bl_data$ssm_to_bundle <- read_xlsx(
        "inst/extdata/studies/BL_Thomas.xlsx",
        sheet = 6
    ) %>%
    rename(
        "Tumor_Sample_Barcode" = "tumor_biospecimen_id",
        "Matched_Norm_Sample_Barcode" = "normal_biospecimen_id"
    ) %>%
    select(names(GAMBLR.helpers:::maf_header[1:45])) %>%
    filter(Tumor_Sample_Barcode %in% bl_data$meta_to_bundle$sample_id)


# study_id mirrors sample_id here (not patient_id): the xlsx's own
# "Genome sample id" column was already adopted directly as sample_id, and
# patient_id is patient-level, not sample-level -- ambiguous for any cohort
# where a patient could have more than one sample (see hilton_study below
# for a case where that ambiguity is real).
thomas_bl_study <- data.frame(
    sample_id = bl_data$meta_to_bundle$sample_id,
    study = "Thomas",
    study_id = as.character(bl_data$meta_to_bundle$sample_id),
    reference_PMID = pmids$Thomas_BL
)


# Grande et al. 2019 published a subset of these BLs first; the xlsx marks them in "Publication status"
grande_study <- bl_data$meta %>%
    filter(`Publication status` == "Grande et al,2019") %>%
    transmute(sample_id = as.character(`Genome sample id`), study = "Grande",
              study_id = as.character(`Genome sample id`), reference_PMID = pmids$Grande_BL) %>%
    filter(sample_id %in% bl_data$meta_to_bundle$sample_id)


# --- Dreval FL (grch37, genome) ---------------------------------------------
fl_data <- list()

fl_data$meta <- read_xlsx("inst/extdata/studies/FL_Dreval.xlsx", sheet = 1)

fl_data$meta_to_bundle <- data.frame(
    fl_data$meta$`Patient barcode`,
    fl_data$meta$`Genome sample id`,
    fl_data$meta$`Genome sample id`,
    rep("genome", nrow(fl_data$meta)),
    fl_data$meta$Sex,
    rep(NA, nrow(fl_data$meta)),
    rep(NA, nrow(fl_data$meta)),
    fl_data$meta$`cFL/dFL label`,
    rep(NA, nrow(fl_data$meta)),
    rep("FL_Dreval", nrow(fl_data$meta)),
    fl_data$meta$Pathology,
    rep(pmids$Dreval_FL, nrow(fl_data$meta))
)

colnames(fl_data$meta_to_bundle) <- colnames_for_bundled_meta

fl_data$meta_to_bundle <- fl_data$meta_to_bundle %>%
    filter(! sample_id == "NA") %>%
    arrange(sample_id)

diag_summary(fl_data$meta_to_bundle, "fl_data$meta_to_bundle", study_col = "cohort")

fl_data$ssm_to_bundle <- read_xlsx(
        "inst/extdata/studies/FL_Dreval.xlsx",
        sheet = 2
    )

difference <- setdiff(
    names(GAMBLR.helpers:::maf_header[1:45]),
    colnames(fl_data$ssm_to_bundle)
)

new_cols <- setNames(rep(NA, length(difference)), difference)

fl_data$ssm_to_bundle  <- fl_data$ssm_to_bundle %>%
    mutate(!!! new_cols) %>%
    select(names(GAMBLR.helpers:::maf_header[1:45]))


diag_summary_maf(fl_data$ssm_to_bundle, "fl_data$ssm_to_bundle (raw, as read from xlsx sheet 2)", study_lookup = data.frame(sample_id = fl_data$meta_to_bundle$sample_id, study = "FL_Dreval"))

# study_id mirrors sample_id, not patient_id -- see thomas_bl_study above.
dreval_study <- data.frame(
    sample_id = fl_data$meta_to_bundle$sample_id,
    study = "Dreval",
    study_id = as.character(fl_data$meta_to_bundle$sample_id),
    reference_PMID = pmids$Dreval_FL
)


# Some of these genomes were published earlier; the xlsx's "Reference" column names the study (MMML-seq is the
# ICGC MALY-DE data, already covered by Dreval; "Newly sequenced" means none). "Arthur et al,2018" is left out:
# arthur_study below already has those genomes, from Arthur's own table (with its case IDs as study_id).
dreval_prior_refs <- c("Morin et al,2013" = "Morin_2013", "Kridel et al,2016" = "Kridel")
dreval_prior_pmids <- c(Morin_2013 = pmids$Morin_2013, Kridel = pmids$Kridel_FL)
dreval_prior_study <- fl_data$meta %>%
    filter(Reference %in% names(dreval_prior_refs)) %>%
    transmute(sample_id = as.character(`Genome sample id`), study = unname(dreval_prior_refs[Reference]),
              study_id = as.character(`Genome sample id`)) %>%
    mutate(reference_PMID = unname(dreval_prior_pmids[study])) %>%
    filter(sample_id %in% fl_data$meta_to_bundle$sample_id)


# --- Thomas DLBCL (hg38, genome) --------------------------------------------
dlbcl_data <- list()

dlbcl_data$meta <- read_xlsx("inst/extdata/studies/BL_Thomas.xlsx", sheet = 2)

dlbcl_data$meta_to_bundle <- data.frame(
    dlbcl_data$meta$`Patient barcode`,
    dlbcl_data$meta$`Genome sample id`,
    dlbcl_data$meta$`Genome sample id`,
    rep("genome", nrow(dlbcl_data$meta)),
    dlbcl_data$meta$Sex,
    rep(NA, nrow(dlbcl_data$meta)),
    rep(NA, nrow(dlbcl_data$meta)),
    rep(NA, nrow(dlbcl_data$meta)),
    dlbcl_data$meta$`EBV status`,
    rep("DLBCL_Thomas", nrow(dlbcl_data$meta)),
    rep("DLBCL", nrow(dlbcl_data$meta)),
    rep(pmids$Thomas_BL, nrow(dlbcl_data$meta))
)

colnames(dlbcl_data$meta_to_bundle) <- colnames_for_bundled_meta

dlbcl_data$meta_to_bundle <- dlbcl_data$meta_to_bundle %>%
    filter(! sample_id == "NA") %>%
    arrange(sample_id)

diag_summary(dlbcl_data$meta_to_bundle, "dlbcl_data$meta_to_bundle", study_col = "cohort")

dlbcl_data$ssm_to_bundle <- read_xlsx(
        "inst/extdata/studies/BL_Thomas.xlsx",
        sheet = 6
    ) %>%
    rename(
        "Tumor_Sample_Barcode" = "tumor_biospecimen_id",
        "Matched_Norm_Sample_Barcode" = "normal_biospecimen_id"
    ) %>%
    select(names(GAMBLR.helpers:::maf_header[1:45])) %>%
    filter(Tumor_Sample_Barcode %in% dlbcl_data$meta_to_bundle$sample_id)

# study_id mirrors sample_id, not patient_id -- see thomas_bl_study above.
thomas_dlbcl_study <- data.frame(
    sample_id = dlbcl_data$meta_to_bundle$sample_id,
    study = "Thomas",
    study_id = as.character(dlbcl_data$meta_to_bundle$sample_id),
    reference_PMID = pmids$Thomas_BL
)


# --- DLBCL capture cohorts: Reddy, Schmitz, Chapuy, Golub -------------------
reddy_data <- list()
schmitz_data <- list()
chapuy_data <- list()
golub_data <- list()

# Importing metadata from Reddy et al and updating IDs to be consistent with GAMBL metadata
reddy_meta_full <- read_excel(
        "inst/extdata/studies/DLBCL_Reddy.xlsx",
        sheet = 1
    ) %>%
    mutate(
        study_id = `Sample  ID`,
        patient_id = paste0(
            "Reddy_",
            `Sample  ID`
        ),
        sample_id = paste0(
            "Reddy_",
            `Sample  ID`,
            "T"
        ),
        Tumor_Sample_Barcode = sample_id
    ) %>%
    dplyr::rename("COO_consensus" = "ABC GCB (RNAseq)") %>%
    mutate(
        COO_consensus = ifelse(
            COO_consensus == "Unclassified",
            "UNCLASS",
            COO_consensus
        )
    )

# Reddy's own paper-specific sample identifier ("Sample  ID"), captured
# before it's dropped by the select() below -- see reddy_study.
reddy_study <- data.frame(
    sample_id = reddy_meta_full$sample_id,
    study = "Reddy",
    study_id = as.character(reddy_meta_full$study_id),
    reference_PMID = pmids$Reddy_DLBCL
)

reddy_meta <- reddy_meta_full %>%
    dplyr::select(
        sample_id,
        patient_id,
        Tumor_Sample_Barcode,
        sex = Gender,
        COO_consensus
    )

# (config is resolved via config.yml / the GAMBLR.results fallback; no chdir to
# a gambl repo is needed to locate data — repo_base is absolute)

# patient_id is deliberately retained here (unlike the original version of
# this select(), which dropped it) so all-capture samples get a real
# patient_id in sample_data$meta instead of NA.
reddy_meta_gambl <- get_gambl_metadata() %>%
    dplyr::filter(cohort == "dlbcl_reddy") %>%
    dplyr::select(
        sample_id, patient_id, lymphgen, EBV_status_inf, cohort, pathology,
        seq_type, unix_group, genome_build, pairing_status, normal_sample_id
    ) %>%
    mutate(reference_PMID = pmids$Reddy_DLBCL)

reddy_data$meta_to_bundle <- left_join(
    reddy_meta,
    reddy_meta_gambl
)

diag_missing(reddy_meta$sample_id, reddy_data$meta_to_bundle$sample_id[!is.na(reddy_data$meta_to_bundle$cohort)], "Reddy meta -> reddy_meta_gambl join (missing cohort after join)")
diag_summary(reddy_data$meta_to_bundle, "reddy_data$meta_to_bundle", study_col = "cohort")

schmitz_data$meta <- get_gambl_metadata() %>%
    dplyr::filter(cohort == "dlbcl_schmitz") %>%
    mutate(reference_PMID = pmids$Schmitz_DLBCL) %>%
    mutate(
        genetic_subgroup = lymphgen_wright,
        lymphgen = lymphgen_wright
    )

chapuy_data$meta <- get_gambl_metadata() %>%
    dplyr::filter(cohort == "dlbcl_chapuy") %>%
    mutate(reference_PMID = pmids$Chapuy_DLBCL) %>%
    mutate(genetic_subgroup = lymphgen) %>%
    filter(!sample_id == "DLBCL-RICOVER_148-Tumor")

golub_data$meta <- get_gambl_metadata() %>%
    dplyr::filter(cohort == "NCI_DLBCL_Golub") %>%
    mutate(reference_PMID = golub_studies$reference_PMID[match(pathology, golub_studies$pathology)]) %>%
    mutate(genetic_subgroup = lymphgen)

all_capture_meta <- bind_rows(
        schmitz_data$meta,
        chapuy_data$meta,
        golub_data$meta
    ) %>%
    select(
        all_of(
            colnames(reddy_meta_gambl)
        )
    ) %>%
    bind_rows(
        .,
        reddy_meta_gambl
    )

diag_summary(all_capture_meta, "all_capture_meta", study_col = "cohort")

# No paper-specific ID has been parsed anywhere in this script for these
# three cohorts (unlike Reddy/Thomas/Dreval/Arthur, they're pulled straight
# from GAMBL's own metadata, never cross-referenced against each paper's own
# supplementary sample table) -- study_id is NA until that sourcing is done.
schmitz_study <- data.frame(
    sample_id = schmitz_data$meta$sample_id,
    study = "Schmitz",
    study_id = NA_character_,
    reference_PMID = pmids$Schmitz_DLBCL
)
chapuy_study <- data.frame(
    sample_id = chapuy_data$meta$sample_id,
    study = "Chapuy",
    study_id = NA_character_,
    reference_PMID = pmids$Chapuy_DLBCL
)
golub_study <- data.frame(
    sample_id = golub_data$meta$sample_id,
    study = golub_studies$study[match(golub_data$meta$pathology, golub_studies$pathology)],
    study_id = NA_character_,
    reference_PMID = golub_studies$reference_PMID[match(golub_data$meta$pathology, golub_studies$pathology)]
)
stopifnot(!anyNA(golub_study$study))   # a pathology in this cohort that golub_studies doesn't name

# Add data from Reddy paper's own original variant calls (distinct from the
# SLMS-3 recall above -- this is the as-published set, kept as its own
# Publication-pipeline pull, not deduplicated against SLMS-3).
reddy_original_maf <- read_tsv(
    "inst/extdata/studies/reddy_original_variants_with_VAF.maf.gz"
) %>%
    select(any_of(all_cols)) %>%
    # the published file's grch37 chromosomes are chr-prefixed (chr3); GAMBL's grch37 calls aren't (3)
    mutate(Chromosome = sub("^chr", "", as.character(Chromosome)))


# --- DLBCL cell lines --------------------------------------------------------
cell_lines_data <- list()

cell_lines_data$meta <- get_gambl_metadata(seq_type_filter = "genome") %>%
    filter(sample_id %in% c(
        "DOHH-2", "SU-DHL-10", "OCI-Ly10", "OCI-Ly3", "SU-DHL-4"
    )) %>%
    arrange(sample_id)

message(sprintf("[DIAG] cell_lines_data$meta: %d rows (expect 5): %s",
                 nrow(cell_lines_data$meta), paste(cell_lines_data$meta$sample_id, collapse = ", ")))

cell_lines_data$meta_to_bundle <- data.frame(
    cell_lines_data$meta$patient_id,
    cell_lines_data$meta$sample_id,
    cell_lines_data$meta$sample_id,
    cell_lines_data$meta$seq_type,
    cell_lines_data$meta$sex,
    rep(NA, nrow(cell_lines_data$meta)),
    rep(NA, nrow(cell_lines_data$meta)),
    rep(NA, nrow(cell_lines_data$meta)),
    cell_lines_data$meta$EBV_status_inf,
    rep("DLBCL_cell_lines", nrow(cell_lines_data$meta)),
    rep("DLBCL", nrow(cell_lines_data$meta)),
    rep(NA, nrow(cell_lines_data$meta))
)

colnames(cell_lines_data$meta_to_bundle) <- colnames_for_bundled_meta

# No sample_study row for cell lines -- no published cohort applies to them
# (matches the previous Study=NA behaviour for this group).


# --- Arthur (grch37, genome) -------------------------------------------------
# Previously bundled from a raw, completely unfiltered flat file
# (inst/extdata/studies/DLBCL_Arthur.maf.gz, tagged Pipeline="strelka") with
# no sample-list gate and no lymphoma-gene-panel restriction at all --
# 2.83M rows / 65,121 distinct genes, ~18,480 "mutations" per sample vs
# ~137 for a properly gene-panel-restricted SLMS-3 sample. That block is
# removed entirely; Arthur's samples now flow through the same consolidated
# SLMS-3 pull as every other cohort (Phase 4).
# Case ID -> patient_id is done as an explicit join (not a
# `patient_id %in% arthur_case_ids$\`Case ID\`` filter) so a type mismatch
# between the xlsx's Case ID and GAMBL's patient_id (e.g. numeric vs
# character -- the same class of bug already fixed for study_id/Reddy's
# Sample ID elsewhere in this script; read_xlsx() can silently type a
# leading-zero ID like "08-15460" as numeric) can't silently drop matching
# patients from a %in% comparison. transmute() keeps only what's needed for
# the join, since nothing else from this sheet is used downstream.
arthur_case_ids <- read_xlsx(
    "inst/extdata/studies/DLBCL_Arthur.xlsx",
    sheet = 1
) %>% filter(`WGS data` == 1) %>%
    transmute(patient_id = as.character(`Case ID`))

# sample_id/Tumor_Sample_Barcode are GAMBL's own real values throughout --
# never overwritten to the paper's own patient-level ID (as the removed
# code used to do). Arthur's own "Case ID" is captured separately as
# study_id in arthur_study below, joined to metadata by sample_id like any
# other study-specific identifier.
#
# No `!grepl("tumor", sample_id)` filter here (the previous version of this
# block had one): it excluded every sample for any patient with more than
# one tumor biopsy (e.g. ..._tumorA/..._tumorB -- the same multi-sample-
# per-patient pattern Hilton has), dropping those patients' SLMS-3 coverage
# entirely. No other cohort in this script excludes samples this way.
arthur_meta <- get_gambl_metadata() %>%
    mutate(patient_id = as.character(patient_id)) %>%
    inner_join(arthur_case_ids, by = "patient_id") %>%
    filter(seq_type == "genome") %>%
    mutate(
        cohort = "DLBCL_Arthur",
        reference_PMID = pmids$Arthur_DLBCL
    )

diag_missing(arthur_case_ids$patient_id, arthur_meta$patient_id, "Arthur Case ID -> patient_id join (WGS-flagged patients with no matching genome sample in get_gambl_metadata())")
diag_summary(arthur_meta, "arthur_meta", study_col = "cohort")

arthur_study <- data.frame(
    sample_id = arthur_meta$sample_id,
    study = "Arthur",
    study_id = as.character(arthur_meta$patient_id),
    reference_PMID = pmids$Arthur_DLBCL
)


# --- Hilton trios (genome + capture, both projections) ----------------------
trios_samples <- read_xlsx(
    "inst/extdata/studies/DLBCL_Hilton.xlsx"
) %>%
drop_na(DNAseq_sample_id)

# (config is resolved via config.yml / the GAMBLR.results fallback; no chdir to
# a gambl repo is needed to locate data — repo_base is absolute)

trios_meta <- get_gambl_metadata() %>%
    filter(
        seq_type %in% c("genome", "capture"),
        sample_id %in% trios_samples$DNAseq_sample_id
    ) %>%
    mutate(
        cohort = "DLBCL_Hilton",
        reference_PMID = pmids$Hilton_DLBCL
    )

diag_missing(trios_samples$DNAseq_sample_id, trios_meta$sample_id, "Hilton trios DNAseq_sample_id -> get_gambl_metadata() (samples in the trios sheet not found live)")
diag_summary(trios_meta, "trios_meta", study_col = "cohort")

# study_id uses sample_id, not patient_id: Hilton is a trios study, so a
# single patient can have multiple samples (e.g. LY_RELY_116_tumorA and
# LY_RELY_116_tumorB) -- patient_id would collapse them to the same
# study_id, making the two rows ambiguous. sample_id already carries the
# distinguishing suffix and matches what the paper itself would call each
# sample.
hilton_study <- data.frame(
    sample_id = trios_meta$sample_id,
    study = "Hilton",
    study_id = as.character(trios_meta$sample_id),
    reference_PMID = pmids$Hilton_DLBCL
)


# --- MCL (genome + capture; MCL_Morin hg38, MCL_Barcelona and the cell lines grch37) -------------------------
# Study membership per sample from inst/extdata/studies/MCL_studies.tsv (from the gambl deposit records):
# Pararajalingam 2020 (MCL_Morin genomes and exomes), Nadeu 2020 (MCL_Barcelona), and "GAMBL unpublished" for the
# other BC Cancer MCL_Morin genomes. The cell lines get no study row, like the DLBCL cell lines.
mcl_cohorts <- c("MCL_Barcelona", "MCL_CellLines", "MCL_Morin", "MCL_Morin-exomes")
mcl_studies <- read.delim("inst/extdata/studies/MCL_studies.tsv", comment.char = "#", colClasses = "character")
mcl_study_label <- c("Pararajalingam" = "MCL_Pararajalingam", "Nadeu" = "MCL_Nadeu", "GAMBL unpublished" = "GAMBL_unpublished")
mcl_study_pmid <- c("Pararajalingam" = pmids$Pararajalingam_MCL, "Nadeu" = pmids$Nadeu_MCL, "GAMBL unpublished" = NA_real_)

mcl_meta <- get_gambl_metadata() %>%
    filter(cohort %in% mcl_cohorts, seq_type %in% c("genome", "capture"))
mcl_meta_study <- mcl_studies$study[match(paste(mcl_meta$sample_id, mcl_meta$seq_type),
                                          paste(mcl_studies$sample_id, mcl_studies$seq_type))]
mcl_meta <- mcl_meta %>%
    mutate(
        # becomes sample_meta$study (the cohort column is renamed to study below, as for every block)
        cohort = ifelse(is.na(mcl_meta_study), ifelse(cohort == "MCL_CellLines", "MCL_cell_lines", cohort),
                        unname(mcl_study_label[mcl_meta_study])),
        reference_PMID = unname(mcl_study_pmid[mcl_meta_study])
    )
message(sprintf("[DIAG] mcl_meta: %d samples (%s)", nrow(mcl_meta),
                paste(names(table(mcl_meta$cohort)), table(mcl_meta$cohort), collapse = ", ")))
diag_missing(mcl_studies$sample_id, mcl_meta$sample_id, "MCL_studies.tsv sample_ids -> get_gambl_metadata() (listed but not found live)")

mcl_study <- mcl_studies %>%
    filter(sample_id %in% mcl_meta$sample_id) %>%
    transmute(sample_id, study = sub(" ", "_", study), study_id = sample_id,
              reference_PMID = unname(mcl_study_pmid[study]))


# --- Published GAMBL cohorts bundled whole (every sample in one paper) -------
# FL_Ott: Kalmbach et al. 2023 (164 FL exomes). BL_UK_Pediatric: Zhou et al. 2019 (73 sporadic paediatric BL exomes,
# CCLG tissue bank; the paper's cohort is paediatric, median age 8, range 0-19). BL_ICGC: 17 paediatric BL genomes from
# ICGC MMML-Seq, credited to Lopez et al. 2019 (39 sporadic BL genomes); gambl's deposit info credits their EGA study
# (EGAS00001001692) to PCAWG 2020, but Lopez is the BL paper (decision 2026-11-28). All are marked published in gambl's
# deposit info; none shares patients with the other bundled cohorts. BL_panea (Panea 2019) is left out for now: tumour-only exomes with no EBV status.
# PMBCL_Mottok: Mottok et al. 2019 (95 PMBCL exomes, 74 of them tumour-only; EGAS00001003746). PMBCL_Schleussner:
# Schleussner et al. 2023 (14 PMBCL genomes with matched normals; EGAS00001006452). Added 2026-12-05 so PMBCL has
# more PMBCL patients beside the NCI_DLBCL_Golub PMBCLs (Chapuy 2019); neither shares patients with the bundle.
# cHL_Maura: Maura et al. 2023 (25 cHL genomes of flow-sorted HRS cells with matched normals; EGAS00001006884). Added
# 2026-12-05 beside the NCI_DLBCL_Golub cHL exomes (Wienand 2019). ctDNA_Montreal (cHL) is unpublished and left out.
published_cohorts <- data.frame(
    cohort = c("FL_Ott", "BL_UK_Pediatric", "BL_ICGC", "PMBCL_Mottok", "PMBCL_Schleussner", "cHL_Maura"),
    study = c("Kalmbach", "Zhou", "Lopez", "Mottok", "Schleussner", "Maura"),
    meta_study = c("FL_Kalmbach", "BL_Zhou", "BL_Lopez", "PMBCL_Mottok", "PMBCL_Schleussner", "cHL_Maura"),
    reference_PMID = c(pmids$Kalmbach_FL, pmids$Zhou_BL, pmids$Lopez_BL, pmids$Mottok_PMBCL, pmids$Schleussner_PMBCL,
                       pmids$Maura_cHL)
)
published_meta <- get_gambl_metadata() %>%
    filter(cohort %in% published_cohorts$cohort, seq_type %in% c("genome", "capture")) %>%
    # PA012 (PMBCL_Mottok) has copy number but no SSM calls in the merged exome MAF (dropped from it after the Nov 7
    # refresh, like the exome-pool samples without calls); left out so it doesn't count as unmutated everywhere
    filter(sample_id != "PA012")
published_row <- match(published_meta$cohort, published_cohorts$cohort)
published_study <- published_meta %>%
    transmute(sample_id, study = published_cohorts$study[published_row], study_id = sample_id,
              reference_PMID = published_cohorts$reference_PMID[published_row])
published_meta <- published_meta %>%
    # becomes sample_meta$study (the cohort column is renamed to study below, as for every block)
    mutate(cohort = published_cohorts$meta_study[published_row],
           reference_PMID = published_cohorts$reference_PMID[published_row])
message(sprintf("[DIAG] published_meta: %d samples (%s)", nrow(published_meta),
                paste(names(table(published_meta$cohort)), table(published_meta$cohort), collapse = ", ")))
stopifnot(all(published_cohorts$meta_study %in% published_meta$cohort))


# --- Collinge HGBCL-NOS (capture + genome) -----------------------------------
# Collinge et al. 2025: the LLMPP HGBCL-NOS cohort (48 exomes, 12 genomes in GAMBL), listed in
# inst/extdata/studies/HGBL_Collinge.tsv with the paper's own sample IDs. Its tumours come from several GAMBL cohorts
# (LLMPP_DLBCL, LLMPP_HGBL-NOS, LLMPP_HGBL-DH-BCL2, LLMPP_P01), so they're selected by sample, not by cohort. Their
# pathology comes from gambl's sample sheets, which follow the paper: the submitted HGBCL-NOS, or HGBL-DH-BCL2 for
# the double-hits (by FISH, or a cryptic rearrangement found by sequencing); the central review isn't used.
collinge_samples <- read.delim("inst/extdata/studies/HGBL_Collinge.tsv", comment.char = "#", colClasses = "character")
collinge_meta <- get_gambl_metadata() %>%
    filter(paste(sample_id, seq_type) %in% paste(collinge_samples$sample_id, collinge_samples$seq_type)) %>%
    # becomes sample_meta$study (the cohort column is renamed to study below, as for every block)
    mutate(cohort = "HGBL_Collinge", reference_PMID = pmids$Collinge_HGBL)
diag_missing(collinge_samples$sample_id, collinge_meta$sample_id, "HGBL_Collinge.tsv sample_ids -> get_gambl_metadata() (listed but not found live)")
diag_summary(collinge_meta, "collinge_meta", study_col = "cohort")
message("[DIAG] collinge_meta pathology: ", paste(names(table(collinge_meta$pathology)), table(collinge_meta$pathology),
                                                  sep = "=", collapse = ", "))
collinge_study <- collinge_samples %>%
    filter(sample_id %in% collinge_meta$sample_id) %>%
    transmute(sample_id, study = "Collinge", study_id, reference_PMID = pmids$Collinge_HGBL)


# ============================================================================
# Phase 2: assemble sample_data$meta and sample_data$sample_study once, now
# that every cohort's metadata (including Arthur and Hilton, previously
# added much later -- after the main aSHM pull had already run without them)
# is available from the start.
# ============================================================================
sample_data <- list()

sample_data$meta <- bind_rows(
    bl_data$meta_to_bundle,
    fl_data$meta_to_bundle,
    dlbcl_data$meta_to_bundle,
    cell_lines_data$meta_to_bundle
)

sample_data$meta <- sample_data$meta %>%
    select(-COO_consensus, -lymphgen, -EBV_status_inf) %>%
    left_join(
        .,
        get_gambl_metadata() %>%
            select(
                sample_id,
                COO_consensus,
                lymphgen,
                EBV_status_inf
            )
    ) %>%
    select(all_of(colnames_for_bundled_meta))

sample_data$meta <- bind_rows(
    sample_data$meta,
    all_capture_meta,
    arthur_meta,
    trios_meta,
    mcl_meta,
    published_meta,
    collinge_meta
)

diag_summary(sample_data$meta, "sample_data$meta (all cohorts bound, pre metadata-fixing)", study_col = "cohort")

### begin metadata fixing
# This preserves the original cohort column and ensures there are no duplicates
# in the metadata
fix <- sample_data$meta
fix <- fix %>% rename(study = cohort)

diag_summary(fix, "fix (post rename cohort->study)", study_col = "study")

# Keep only sample_id/seq_type/study/reference_PMID/genetic_subgroup from
# the per-block frames -- everything else comes fresh from the join below
# instead of whatever narrow/partial copy a given cohort block happened to
# carry. genetic_subgroup is kept here specifically because it's paper-
# supplement-specific (from the Thomas/Dreval xlsx sheets, not central
# tracking) and would NOT be reintroduced by that join -- live
# get_gambl_metadata() has no such column.
fix <- fix %>%
    select(sample_id, seq_type, study, reference_PMID, genetic_subgroup)

pre_join_ids <- fix$sample_id
fix <- left_join(
    fix,
    get_gambl_metadata(),
    by = c("sample_id", "seq_type")
)

message(sprintf("[DIAG] fix (post live get_gambl_metadata() join): %d rows (was %d rows pre-join -- any increase means the join fanned out)", nrow(fix), length(pre_join_ids)))

# Per-sample SLMS-3 mutation burden from the GAMBLR.results collate cache (the mutation_burden table of
# collate_results_db(), computed at the GSC and synced to project_base; set GAMBLR_COLLATED_DB to use another
# copy). Read-only: collate_results_db() itself would compute missing rows from the local MAFs, which can be out of
# date. burden_kit is the capture kit whose unpadded targets were the territory (NA for genomes and for exomes of
# unknown kit, which use the protein-coding CDS); the cache's source description carries GSC paths, so it isn't
# published. burden values of unmatched samples include germline variants (see pairing_status).
collated_db_path <- Sys.getenv("GAMBLR_COLLATED_DB",
    unset = paste0(GAMBLR.helpers::check_config_and_value("project_base"),
                   GAMBLR.helpers::check_config_and_value("results_merged$collated_db")))
if (!file.exists(collated_db_path)) {
    stop("Collate cache not found at ", collated_db_path, ". Sync it from the GSC (sync_gambl_results.py, group ",
         "collated_db) or set GAMBLR_COLLATED_DB.", call. = FALSE)
}
collated_con <- DBI::dbConnect(RSQLite::SQLite(), collated_db_path, flags = RSQLite::SQLITE_RO)
mutation_burden <- DBI::dbReadTable(collated_con, "mutation_burden") %>%
    transmute(sample_id, seq_type, n_ssm, burden_per_mb, burden_snv_per_mb, burden_indel_per_mb,
              burden_territory, burden_mb,
              burden_kit = ifelse(burden_territory %in% "capture_targets",
                                  sub(" unpadded targets.*$", "", burden_territory_source), NA_character_))
DBI::dbDisconnect(collated_con)
fix <- left_join(fix, mutation_burden, by = c("sample_id", "seq_type"))
fix <- left_join(fix, bl_sites, by = "sample_id")
message("[DIAG] site_country (BL_Thomas, from Table S1): ",
        paste(names(table(fix$site_country)), table(fix$site_country), sep = "=", collapse = ", "))
message(sprintf("[DIAG] mutation burden from %s: %d of %d samples have a value (genome %d, capture %d)",
                collated_db_path, sum(!is.na(fix$burden_per_mb)), nrow(fix),
                sum(!is.na(fix$burden_per_mb) & fix$seq_type == "genome"),
                sum(!is.na(fix$burden_per_mb) & fix$seq_type == "capture")))
diag_summary(fix, "fix (post live get_gambl_metadata() join)", study_col = "study")

# sample_meta ends up in the PUBLICLY-DISTRIBUTED gambl_mutations.db (a
# GitHub Release asset anyone can download and query directly with SQL) --
# restrict it to an explicit whitelist rather than everything live
# get_gambl_metadata() happens to return, which includes internal-only
# columns (biopsy_id, data_path, fastq_data_path/fastq_link_name,
# link_name, library_id, res_id, unix_group, ...) that must never end up
# in a public artifact. The whitelist lives in a plain text file, not
# here, so a developer can add a column to future builds by editing that
# file -- no code change needed. all_of() (not any_of()) deliberately
# errors on a typo'd/renamed column name rather than silently dropping it.
public_metadata_cols <- readLines("data-raw/public_sample_meta_columns.txt")
public_metadata_cols <- trimws(public_metadata_cols)
public_metadata_cols <- public_metadata_cols[
    nzchar(public_metadata_cols) & !startsWith(public_metadata_cols, "#")
]
fix <- fix %>%
    select(sample_id, seq_type, study, reference_PMID, all_of(public_metadata_cols))

diag_summary(fix, "fix (post public-column whitelist)", study_col = "study")

fix <- fix %>% filter(!is.na(study))

# DLBClass: GAMBL's DLBClass run through GAMBLR.predict (GAMBLR.results::collate_dlbclass(source = "gamblr_predict"),
# the gambl repo's versioned_results/DLBclass-GAMBLR/), by tumour sample_id. For every tumour classified, the top
# cluster (C1-C5; no low-confidence calls relabelled) and its confidence, with copy number (dlbclass) and without
# (dlbclass_no_cnv); consumers apply their own confidence cut-off. Reddy's with-copy-number calls are left blank until
# its copy-number input is checked (its C2 calls are far above the other cohorts'; decision 2026-12-09).
dlbclass_calls <- GAMBLR.results::collate_dlbclass(distinct(fix, sample_id), source = "gamblr_predict") %>%
    select(sample_id, dlbclass, dlbclass_confidence, dlbclass_no_cnv, dlbclass_no_cnv_confidence)
stopifnot(!anyDuplicated(dlbclass_calls$sample_id))
fix <- fix %>%
    left_join(dlbclass_calls, by = "sample_id") %>%
    mutate(dlbclass = ifelse(cohort %in% "dlbcl_reddy", NA_character_, dlbclass),
           dlbclass_confidence = ifelse(cohort %in% "dlbcl_reddy", NA_real_, dlbclass_confidence))
message("[DIAG] DLBClass (with copy number): ", paste(names(table(fix$dlbclass, useNA = "ifany")),
                                                      table(fix$dlbclass, useNA = "ifany"), sep = "=", collapse = ", "),
        "; without copy number: ", sum(!is.na(fix$dlbclass_no_cnv)), " calls (",
        sum(!is.na(fix$dlbclass_no_cnv) & fix$cohort %in% "dlbcl_reddy"), " Reddy)")

diag_missing(pre_join_ids, fix$sample_id, "fix: post-join !is.na(study) filter (sample_ids dropped here)")
diag_summary(fix, "fix (post filter !is.na(study))", study_col = "study")

fix <- standardize_coo(fix) %>% distinct()
message("[DIAG] COO_consensus values in sample_meta: ",
        paste(names(table(fix$COO_consensus, useNA = "ifany")),
              table(fix$COO_consensus, useNA = "ifany"), sep = "=", collapse = ", "))

diag_summary(fix, "fix (post distinct -- this becomes sample_data$meta)", study_col = "study")

sample_data$meta <- fix
### end metadata fixing

# patient_outcomes: one row per public patient with outcomes (OS/PFS/..., IPI, treatment class), from
# GAMBLR.results::get_gambl_outcomes(). The columns are whitelisted in data-raw/public_outcome_columns.txt, which
# must mention every column get_gambl_outcomes() returns (the build stops otherwise). sex isn't repeated here:
# sample_meta's sex already comes from the same patient-level table.
source("data-raw/patient_outcomes.R")
sample_data$patient_outcomes <- assemble_patient_outcomes(GAMBLR.results::get_gambl_outcomes(), sample_data$meta)
message(sprintf("[DIAG] patient_outcomes: %d patients (of %d in sample_meta), %d with OS",
                nrow(sample_data$patient_outcomes), dplyr::n_distinct(sample_data$meta$patient_id),
                sum(!is.na(sample_data$patient_outcomes$OS_YEARS))))

# sample_study: a many-to-many bridge table (one row per (sample_id, study)
# pair, not one row per sample), replacing the old inline `Study =` tagging
# on mutation rows. A sample belonging to N studies is simply N rows here --
# no schema change needed as multi-study overlap becomes more common.
# Every DLBCL_Marra genome was in Morin et al. 2016 (first author's confirmation, 2026-11-28). Morin 2011 used a subset
# that isn't recorded anywhere we can read (not in phs000235's public run metadata), so it has no rows.
morin2016_study <- sample_data$meta %>%
    filter(cohort == "DLBCL_Marra") %>%
    distinct(sample_id) %>%
    transmute(sample_id, study = "Morin_2016", study_id = sample_id, reference_PMID = pmids$Morin_2016)
stopifnot(nrow(morin2016_study) > 0)

sample_data$sample_study <- bind_rows(
    morin2016_study,
    mcl_study,
    published_study,
    collinge_study,
    thomas_bl_study,
    grande_study,
    thomas_dlbcl_study,
    dreval_study,
    dreval_prior_study,
    reddy_study,
    schmitz_study,
    chapuy_study,
    golub_study,
    arthur_study,
    hilton_study
) %>%
    # one row per (sample, study): the same membership from two sources (e.g. a study's own table and another
    # paper's reference column) differs only in study_id, so keep the first, from the study-specific frames above
    distinct(sample_id, study, .keep_all = TRUE)

diag_summary(sample_data$sample_study, "sample_data$sample_study", study_col = "study")


#add SVs
# Adding the manta SVs for published studies. Scoped to sample_data$meta (the
# metadata just finalized above, for this run) rather than
# GAMBLR.data::sample_data$meta (whatever happens to be installed) so the SV
# sample scope is self-consistent with the rest of this bundle instead of
# drifting with installed-package state across runs.
full_genome_meta <- get_gambl_metadata(seq_type_filter = "genome")

bundled_meta <- full_genome_meta %>%
    filter(
        sample_id %in% sample_data$meta$sample_id
    )

full_sv_to_bundle <- get_manta_sv(
        these_samples_metadata = bundled_meta,
        projection = "hg38"
    )

annotated_sv_to_bundle <- annotate_sv(
    full_sv_to_bundle,
    genome_build = "hg38"
)
annotated_sv_to_bundle <- annotated_sv_to_bundle %>%
    filter(!is.na(partner)) %>%
    mutate(
        chrom1 = paste0("chr", chrom1),
        chrom2 = paste0("chr", chrom2)
    )

# drop all annotation columns to restore original data subset just to the putative driver SVs
annotated_sv_keep <- left_join(
    full_sv_to_bundle,
    annotated_sv_to_bundle,
    by = c(
        "CHROM_A" = "chrom1",
        "CHROM_B" = "chrom2",
        "START_A" = "start1",
        "tumour_sample_id")
    ) %>%
    dplyr::filter(!is.na(partner)) %>%
    select(c(1:16))

# Now same for the grch37 projection
full_sv_to_bundle_grch37 <- get_manta_sv(
    these_samples_metadata = bundled_meta
)

annotated_sv_to_bundle_grch37 <- annotate_sv(
    full_sv_to_bundle_grch37
)

annotated_sv_to_bundle_grch37 <- annotated_sv_to_bundle_grch37 %>%
    filter(!is.na(partner))

# drop all annotation columns to restore original data subset just to the putative driver SVs
annotated_sv_keep_grch37 <- left_join(
    full_sv_to_bundle_grch37,
    annotated_sv_to_bundle_grch37,
    by = c(
        "CHROM_A" = "chrom1",
        "CHROM_B" = "chrom2",
        "START_A" = "start1",
        "tumour_sample_id")
    ) %>%
    filter(!is.na(partner)) %>%
    select(c(1:16))

sample_data$grch37$bedpe <- annotated_sv_keep_grch37
sample_data$hg38$bedpe <- annotated_sv_keep

# --- copy number: GAMBL's segments for every bundled genome and capture sample -------------------------------
# One segmentation per sample from GAMBLR.results, chosen by its "preference" rule: purity-corrected pipelines first
# (capture: purecn, gatk_cnv, cnvkit; genomes: battenberg, sequenza, controlfreec), skipping a pipeline that fails the
# QC gates (no genome-wide baseline, contradictory deep loss, over-segmented). Relative-CN segments (gatk_cnv, cnvkit)
# are calibrated to absolute CN against the sample's purecn or battenberg segmentation where one passes QC
# (cn_type "absolute"; otherwise they stay "relative"). The grch37 choice is reused for hg38, so a sample has the same
# pipeline in both builds. Overlapping segments (present in some merges) are resolved. cn_pipeline records each
# sample's pipeline. This replaces the segments formerly read from the BL/FL/DLBCL papers' supplementary tables.
# dlbcl_reddy (a targeted panel) is left out: panel copy number isn't usable genome-wide
cn_meta <- get_gambl_metadata() %>%
    filter(sample_id %in% sample_data$meta$sample_id, seq_type %in% c("genome", "capture"),
           cohort != "dlbcl_reddy")
seg_cols <- c("ID", "chrom", "start", "end", "LOH_flag", "log.ratio", "CN", "seg_seq_type", "cn_pipeline", "cn_type")
pull_cn_segments <- function(projection, source_rule) {
    segs <- GAMBLR.results::get_cn_segments(these_samples_metadata = cn_meta, projection = projection,
                                            source_rule = source_rule, calibrate = TRUE)
    selection <- attr(segs, "selection")
    segs <- GAMBLR.utils::resolve_segment_overlaps(as.data.frame(segs))
    segs$cn_pipeline <- segs$pipeline
    if (!"cn_type" %in% names(segs)) segs$cn_type <- NA_character_
    list(seg = as.data.frame(segs)[, seg_cols], selection = selection)
}
cn_grch37 <- time_it("CN grch37 (preference, calibrated)", pull_cn_segments("grch37", "preference"))
cn_hg38 <- time_it("CN hg38 (grch37 selection, calibrated)", pull_cn_segments("hg38", cn_grch37$selection))
sample_data$grch37$seg <- cn_grch37$seg
sample_data$hg38$seg <- cn_hg38$seg
cn_summary <- unique(cn_grch37$seg[, c("ID", "seg_seq_type", "cn_pipeline", "cn_type")])
message(sprintf("[DIAG] CN segments for %d of %d genome/capture samples (grch37) and %d (hg38); by pipeline: %s; cn_type: %s",
                length(unique(cn_grch37$seg$ID)), nrow(distinct(cn_meta, sample_id)), length(unique(cn_hg38$seg$ID)),
                paste(names(table(cn_summary$cn_pipeline)), table(cn_summary$cn_pipeline), collapse = ", "),
                paste(names(table(cn_summary$cn_type, useNA = "ifany")), table(cn_summary$cn_type, useNA = "ifany"),
                      collapse = ", ")))


# ============================================================================
# Phase 3: Publication-pipeline SSM data. Genuinely distinct per-paper data
# (not a redundant SLMS-3 recall), kept as separate, un-deduplicated pulls --
# tagged Pipeline="Publication" only; cohort membership lives in
# sample_data$sample_study, not an inline Study column.
# ============================================================================

# Publication-pipeline data is read directly from each paper's own
# supplementary file, which isn't guaranteed to use GAMBL's own
# Tumor_Sample_Barcode convention -- Arthur's now-removed raw dump was the
# clearest example, using bare patient-style IDs instead of GAMBL's real
# per-sample naming. Defensive relabel: for any row whose
# Tumor_Sample_Barcode matches a study's own identifier
# (sample_study$study_id) rather than GAMBL's real sample_id, replace it
# with the real sample_id. A no-op wherever Tumor_Sample_Barcode already IS
# the real sample_id -- true for Thomas/Dreval/Hilton, where study_id
# mirrors sample_id (see thomas_bl_study above).
relabel_to_sample_id <- function(df, study_name) {
    lookup <- sample_data$sample_study %>%
        filter(study == study_name, !is.na(study_id)) %>%
        select(study_id, .gambl_sample_id = sample_id)
    df %>%
        left_join(lookup, by = c("Tumor_Sample_Barcode" = "study_id")) %>%
        mutate(Tumor_Sample_Barcode = coalesce(.gambl_sample_id, Tumor_Sample_Barcode)) %>%
        select(-.gambl_sample_id)
}

# This is needed for the proteinpainter compatibility. Previously read
# from the *installed* GAMBLR.data::sample_data rather than the
# locally-built sample_data above -- a stale-data risk (the installed copy
# could be out of sync with this run, and is the reason sample_data.rda
# was still shipped in the package at all) fixed by switching to the local
# object, which by this point (Phase 2 already ran) has every cohort this
# block needs.
sample_data$meta$study %>% table

selected_columns <- c(
        "Tumor_Sample_Barcode", "Hugo_Symbol",
        "NCBI_Build", "Chromosome", "Start_Position", "End_Position",
        "Tumor_Seq_Allele2", "RefSeq", "Protein_position"
        # Deliberately NOT maf_columns_to_keep (which now also carries
        # maf_seq_type) -- these are join-source columns for the
        # proteinpainter-compatibility enrichment below, not the final maf
        # table. Two of the three sources selected against this (the raw
        # BL_Thomas manuscript flat file, and the get_ssm_by_samples() FL
        # pull below) never carry maf_seq_type at all, so all_of() on the
        # full list would hard-error here every time.
)

these_samples <- sample_data$meta %>%
    filter(study %in% c("BL_Thomas")) %>%
    pull(sample_id)

these_samples_dlbcl <- sample_data$meta %>%
    filter(study %in% c("DLBCL_Thomas", "DLBCL_cell_lines")) %>%
    pull(sample_id)

message(sprintf("[DIAG] these_samples (BL_Thomas): %d ids", length(these_samples)))
message(sprintf("[DIAG] these_samples_dlbcl (DLBCL_Thomas + DLBCL_cell_lines): %d ids", length(these_samples_dlbcl)))

# Thomas BL manuscript's hg38 coding MAF: source of RefSeq/Protein_position for the BL publication calls (the
# proteinpainter-compatibility join below; the calls themselves come from the manuscript xlsx). On the GSC it's at the
# default path; elsewhere, copy it locally and point GAMBLR_BL_HG38_MAF at the copy.
bl_hg38_maf_path <- Sys.getenv("GAMBLR_BL_HG38_MAF",
                               unset = "/projects/adult_blgsp/results_manuscript/BL.hg38.CDS.maf")
if (!file.exists(bl_hg38_maf_path)) {
    stop("BL.hg38.CDS.maf not found at ", bl_hg38_maf_path, ". Copy it from ",
         "/projects/adult_blgsp/results_manuscript/BL.hg38.CDS.maf on the GSC and set the ",
         "GAMBLR_BL_HG38_MAF environment variable to the local copy.")
}
coding_maf <- read_tsv(bl_hg38_maf_path) %>% # get from flat maf file to show SSM in hg38 coordinates similar to the original manuscript
    filter(Tumor_Sample_Barcode %in% these_samples & # drop BL58 cell line
           ! str_detect(Tumor_Sample_Barcode, "^SP|^06")) %>% # drop ICGC and 1 LLMPP case
    select(
        all_of(selected_columns)
    )

coding_maf_dlbcl <- get_coding_ssm(
        these_samples_metadata =  get_gambl_metadata() %>%
            filter(sample_id %in% these_samples_dlbcl),
        this_seq_type = "genome",
        projection = "hg38",
        basic_columns = FALSE
    ) %>%
    select(
        all_of(selected_columns)
    )

coding_maf <- bind_rows(
    coding_maf,
    coding_maf_dlbcl
)

message(sprintf("[DIAG] coding_maf (BL+DLBCL Thomas, hg38 proteinpainter enrichment source): %d rows, %d distinct Tumor_Sample_Barcode", nrow(coding_maf), n_distinct(coding_maf$Tumor_Sample_Barcode)))

# hg38 Publication rows (Thomas BL + Thomas DLBCL), enriched via the
# proteinpainter-compatibility join above. This used to be applied directly
# to sample_data$hg38$maf once it existed early in the script; now it's
# applied to the Publication-only rows before Phase 6 combines them with the
# consolidated SLMS-3 pull.
hg38_publication_rows <- bind_rows(
    bl_data$ssm_to_bundle %>% mutate(Pipeline = "Publication"),
    dlbcl_data$ssm_to_bundle %>% mutate(Pipeline = "Publication")
) %>%
    relabel_to_sample_id("Thomas") %>%
    left_join(coding_maf)

diag_summary_maf(hg38_publication_rows, "hg38_publication_rows (Thomas BL+DLBCL, final)")

this_study_samples <- sample_data$meta %>%
    filter(study %in% c("FL_Dreval", "DLBCL_cell_lines")) %>%
    pull(sample_id)

message(sprintf("[DIAG] this_study_samples (FL_Dreval + DLBCL_cell_lines): %d ids", length(this_study_samples)))

# FLs in grch37. Only the SLMS-3 rows at the positions of Dreval's published calls can match the join below, so
# those positions (+/- 1 bp) are the regions: get_ssm_by_regions() pulls just them from the indexed merged MAFs
# with tabix, instead of get_ssm_by_samples() reading every sample's whole MAF (which, off the GSC, means fetching
# each one over ssh). Same defaults (augmented, min_read_support, blacklist) as get_ssm_by_samples().
fl_positions_bed <- fl_data$ssm_to_bundle %>%
    transmute(chrom = sub("^chr", "", as.character(Chromosome)),
              start = as.numeric(Start_Position) - 1,
              end = as.numeric(End_Position) + 1) %>%
    distinct() %>%
    arrange(chrom, start) %>%
    create_bed_data(genome_build = "grch37")
coding_maf <- time_it("coding_maf get_ssm_by_regions", {
    get_ssm_by_regions(
        regions_bed = fl_positions_bed,
        these_samples_metadata =  get_gambl_metadata() %>%
                filter(sample_id %in% this_study_samples),
        basic_columns = FALSE,
        projection = "grch37") %>%
        select(
            all_of(selected_columns)
        )
})

message(sprintf("[DIAG] coding_maf (FL_Dreval + DLBCL_cell_lines, grch37 proteinpainter enrichment source): %d rows, %d distinct Tumor_Sample_Barcode", nrow(coding_maf), n_distinct(coding_maf$Tumor_Sample_Barcode)))

diag_summary_maf(fl_data$ssm_to_bundle, "fl_data$ssm_to_bundle (pre relabel/enrichment)", study_lookup = data.frame(sample_id = fl_data$meta_to_bundle$sample_id, study = "FL_Dreval"))

fl_data$ssm_to_bundle <- fl_data$ssm_to_bundle %>%
    relabel_to_sample_id("Dreval") %>%
    dplyr::left_join(
        coding_maf
    ) %>%
    distinct()

diag_summary_maf(fl_data$ssm_to_bundle, "fl_data$ssm_to_bundle (post relabel/enrichment/distinct -- final)", study_lookup = data.frame(sample_id = fl_data$meta_to_bundle$sample_id, study = "FL_Dreval"))

# grch37 Publication rows (Dreval FL + Reddy's original variants).
grch37_publication_rows <- bind_rows(
    fl_data$ssm_to_bundle %>% mutate(Pipeline = "Publication"),
    reddy_original_maf %>% relabel_to_sample_id("Reddy") %>% mutate(Pipeline = "Publication")
)

diag_summary_maf(grch37_publication_rows, "grch37_publication_rows (Dreval FL + Reddy original, final)")

setwd(PKG_ROOT)


# ============================================================================
# Phase 4: one consolidated SLMS-3 pull for every sample in the bundle,
# instead of the previous per-cohort blocks (all-capture, cell lines, Hilton
# trios, Arthur) each independently deciding which samples to pull for --
# that pattern silently duplicated mutation rows whenever a sample belonged
# to more than one cohort block. Pulling once per (sample, genome_build),
# keyed off the now-complete deduplicated sample_data$meta, makes
# duplication structurally impossible regardless of how many cohorts a
# sample belongs to.
# ============================================================================
# Cell lines are excluded here -- they get their own separate, genome-wide
# pull below (not restricted to the lymphoma gene panel), so they must not
# also go through this panel-restricted pull or they'd be pulled twice.
#
# sample_data$meta is used ONLY to decide which sample_ids belong in this
# pull -- never passed directly to a GAMBLR.results call. Cohorts built by
# hand (BL_Thomas, DLBCL_Thomas, FL_Dreval, DLBCL_cell_lines) don't have
# every column a fresh get_gambl_metadata() pull would (e.g. unix_group is
# NA for all of them), which silently caused get_ssm_by_regions() to miss
# real coding-classified calls for those samples (confirmed: a raw pull for
# one such sample had real Missense_Mutation/Nonsense_Mutation/Silent rows
# that never made it into the assembled maf table). Re-fetching complete,
# live metadata for exactly this sample_id set avoids that entirely.
all_slms3_meta <- sample_data$meta %>%
    filter(seq_type %in% c("genome", "capture"),
           ! sample_id %in% cell_lines_data$meta$sample_id)

diag_summary(all_slms3_meta, "all_slms3_meta (pre live-metadata refetch)", study_col = "study")
pre_refetch_ids <- all_slms3_meta$sample_id

all_slms3_meta <- get_gambl_metadata() %>%
    filter(sample_id %in% all_slms3_meta$sample_id)

# The single most important check in this script: if get_gambl_metadata()'s
# live source is missing sample_ids that sample_data$meta has (e.g. an
# externally-integrated cohort not fully registered there), this filter
# silently drops them with no error -- every study's SLMS-3 coverage for
# those samples goes to zero downstream. diag_missing() catches this by name
# instead of leaving it to be inferred later from a low mutation count.
diag_missing(pre_refetch_ids, all_slms3_meta$sample_id, "all_slms3_meta live-metadata refetch (sample_ids dropped because live get_gambl_metadata() doesn't have them)")
# study isn't in all_slms3_meta itself -- join sample_study just for this
# diagnostic so the breakdown is by study, not left un-grouped. Drop the
# existing (unrelated) Tumor_Sample_Barcode column first: get_gambl_metadata()
# already returns one alongside sample_id, so renaming sample_id would
# otherwise collide with it.
diag_summary_maf(all_slms3_meta %>% select(-any_of("Tumor_Sample_Barcode")) %>% rename(Tumor_Sample_Barcode = sample_id), "all_slms3_meta (post live-metadata refetch -- what Phase 4 actually pulls for)")

slms3_grch37 <- bind_rows(
    time_it("SLMS-3 genome grch37", pull_data(all_slms3_meta %>% filter(seq_type == "genome"))),
    time_it("SLMS-3 capture grch37", pull_data(all_slms3_meta %>% filter(seq_type == "capture")))
) %>% mutate(Pipeline = "SLMS-3")
print("Done collecting grch37 SLMS-3")
diag_summary_maf(slms3_grch37, "slms3_grch37 (panel-restricted pull, pre cell-line union)")

slms3_hg38 <- bind_rows(
    time_it("SLMS-3 genome hg38", pull_data(all_slms3_meta %>% filter(seq_type == "genome"), "hg38")),
    time_it("SLMS-3 capture hg38", pull_data(all_slms3_meta %>% filter(seq_type == "capture"), "hg38"))
) %>% mutate(Pipeline = "SLMS-3")
print("Done collecting hg38 SLMS-3")
diag_summary_maf(slms3_hg38, "slms3_hg38 (panel-restricted pull, pre cell-line union)")

# Apply the gene scope (see full_body_genes above). Genes with no coding call in either build are non-coding genes and
# keep their whole window.
noncoding_genes <- setdiff(unique(c(slms3_grch37$Hugo_Symbol, slms3_hg38$Hugo_Symbol)),
                           c(slms3_grch37$Hugo_Symbol[slms3_grch37$Variant_Classification %in% diag_coding_class],
                             slms3_hg38$Hugo_Symbol[slms3_hg38$Variant_Classification %in% diag_coding_class]))
message("[DIAG] gene scope: whole window kept for genes without coding calls: ", paste(sort(noncoding_genes), collapse = ", "))
apply_gene_scope <- function(maf, build) {
    w <- tss_windows(build)
    chrom <- sub("^chr", "", as.character(maf$Chromosome))
    near_tss <- rep(FALSE, nrow(maf))
    for (i in seq_len(nrow(w))) {
        near_tss <- near_tss | (chrom == w$chrom[i] & maf$Start_Position >= w$start[i] & maf$Start_Position <= w$end[i])
    }
    keep <- maf$Variant_Classification %in% diag_coding_class | maf$Hugo_Symbol %in% c(full_body_genes, noncoding_genes) |
        near_tss
    message(sprintf("[DIAG] gene scope (%s): %d of %d SLMS-3 rows kept (%d by TSS window only)", build, sum(keep),
                    nrow(maf), sum(near_tss & !(maf$Variant_Classification %in% diag_coding_class |
                                                    maf$Hugo_Symbol %in% c(full_body_genes, noncoding_genes)))))
    maf[keep, , drop = FALSE]
}
slms3_grch37 <- apply_gene_scope(slms3_grch37, "grch37")
slms3_hg38 <- apply_gene_scope(slms3_hg38, "hg38")
diag_summary_maf(slms3_grch37, "slms3_grch37 (gene scope applied)")
diag_summary_maf(slms3_hg38, "slms3_hg38 (gene scope applied)")

# Cell lines get their own, separate, genome-WIDE SNV pull -- not restricted
# to the lymphoma gene panel like every other cohort above. This matches
# their original pre-refactor behaviour, which was lost when they were first
# folded into the panel-restricted consolidated pull above (confirmed via
# compare_bundle_changes.R: cell lines showed ~50-65k "lost" rows per sample
# against the old bundle, correctly diagnosed as a real scope reduction, not
# a bug worth working around).
cell_lines_ssm_grch37 <- time_it("cell lines get_ssm_by_samples grch37", {
    get_ssm_by_samples(
        these_samples_metadata = cell_lines_data$meta,
        basic_columns = FALSE
    ) %>%
        # get_ssm_by_samples() doesn't stamp maf_seq_type the way
        # get_ssm_by_regions() does (see all_slms3_meta pulls above) --
        # cell_lines_data$meta is unconditionally get_gambl_metadata(seq_type_filter
        # = "genome") (see its construction above), so "genome" is correct here,
        # not a guess.
        mutate(maf_seq_type = "genome") %>%
        select(all_of(all_cols)) %>% mutate(Pipeline = "SLMS-3")
})

cell_lines_ssm_hg38 <- time_it("cell lines get_ssm_by_samples hg38", {
    get_ssm_by_samples(
        these_samples_metadata = cell_lines_data$meta,
        projection = "hg38",
        basic_columns = FALSE
    ) %>%
        mutate(maf_seq_type = "genome") %>%
        select(all_of(all_cols)) %>% mutate(Pipeline = "SLMS-3")
})

message(sprintf("[DIAG] cell_lines_ssm_grch37: %d rows, %d distinct Tumor_Sample_Barcode (expect 5)", nrow(cell_lines_ssm_grch37), n_distinct(cell_lines_ssm_grch37$Tumor_Sample_Barcode)))
message(sprintf("[DIAG] cell_lines_ssm_hg38: %d rows, %d distinct Tumor_Sample_Barcode (expect 5)", nrow(cell_lines_ssm_hg38), n_distinct(cell_lines_ssm_hg38$Tumor_Sample_Barcode)))

slms3_grch37 <- bind_rows(slms3_grch37, cell_lines_ssm_grch37)
slms3_hg38 <- bind_rows(slms3_hg38, cell_lines_ssm_hg38)
print("Done collecting cell line SLMS-3 (genome-wide)")
diag_summary_maf(slms3_grch37, "slms3_grch37 (final, incl. cell lines)")
diag_summary_maf(slms3_hg38, "slms3_hg38 (final, incl. cell lines)")


# ============================================================================
# Phase 5: one consolidated aSHM pull, using the now-complete sample_data$meta
# (includes Arthur + Hilton from the start). This replaces both the old main
# aSHM block (which ran before Arthur/Hilton were added to sample_data$meta,
# so neither got any aSHM coverage from it) and Hilton's separate dedicated
# aSHM block (which existed only to compensate for that gap). Arthur gets
# aSHM coverage for the first time as a result.
# ============================================================================
# sample_data$meta is used only to fix the sample_id set -- see the same
# rationale next to all_slms3_meta above for why a fresh get_gambl_metadata()
# pull is used for the actual GAMBLR.results call instead of sample_data$meta
# directly.
ashm_pull_meta <- get_gambl_metadata() %>%
    filter(sample_id %in% sample_data$meta$sample_id)

diag_missing(sample_data$meta$sample_id, ashm_pull_meta$sample_id, "ashm_pull_meta live-metadata refetch (sample_ids dropped because live get_gambl_metadata() doesn't have them)")
diag_summary_maf(ashm_pull_meta %>% select(-any_of("Tumor_Sample_Barcode")) %>% rename(Tumor_Sample_Barcode = sample_id), "ashm_pull_meta (what Phase 5 actually pulls for)")

# aSHM regions: the curated LLMPP catalogue in this package's reference database (inst/extdata/gambl_reference.db,
# built by data-raw/build_reference_db.R -- rebuild that first after editing the LLMPP files). It's the table
# GAMBLR.chat and Lymphopedia report on, so the bundle has every mutation in every region they show. (The older
# grch37_ashm_regions / hg38_ashm_regions objects lacked 8 curated regions, e.g. PVT1's, and had FCRL3's TSS on chr2.)
curated_ashm <- local({
    con <- DBI::dbConnect(RSQLite::SQLite(), "inst/extdata/gambl_reference.db", flags = RSQLite::SQLITE_RO)
    on.exit(DBI::dbDisconnect(con))
    DBI::dbGetQuery(con, 'SELECT gene, region, chrom, start, "end", regulatory_comment, build FROM ashm_regions')
})
# in the shape of the old objects (chr_name, <build>_start, <build>_end, gene, region, regulatory_comment)
curated_ashm_regions <- function(build) {
    x <- curated_ashm[curated_ashm$build == build, ]
    stopifnot(nrow(x) > 0, !anyNA(x$chrom), !anyNA(x$start), !anyNA(x$end))
    prefix <- if (build == "grch37") "hg19" else "hg38"
    setNames(data.frame(x$chrom, x$start, x$end, x$gene, x$region, x$regulatory_comment),
             c("chr_name", paste0(prefix, "_start"), paste0(prefix, "_end"), "gene", "region", "regulatory_comment"))
}
message("[DIAG] curated aSHM regions: ", nrow(curated_ashm_regions("grch37")), " grch37, ",
        nrow(curated_ashm_regions("hg38")), " hg38")

regions_bed_grch37 <- create_bed_data(
    curated_ashm_regions("grch37"),
    genome_build = "grch37",
    fix_names = "concat",
    concat_cols = c("gene", "region"), sep = "-"
)

grch37_ashm <- time_it("grch37_ashm get_ssm_by_regions", {
    get_ssm_by_regions(
        these_samples_metadata = ashm_pull_meta,
        regions_bed = regions_bed_grch37,
        streamlined = FALSE,
        basic_columns = FALSE
    ) %>%
        select(any_of(all_cols))
})

grch37_ashm <- grch37_ashm %>%
    filter(Tumor_Sample_Barcode %in% sample_data$meta$Tumor_Sample_Barcode) %>%
    mutate(Pipeline = "SLMS-3")

regions_bed_hg38 <- create_bed_data(
    curated_ashm_regions("hg38"),
    genome_build = "hg38",
    fix_names = "concat",
    concat_cols = c("gene", "region"), sep = "-"
)

hg38_ashm <- time_it("hg38_ashm get_ssm_by_regions", {
    get_ssm_by_regions(
        these_samples_metadata = ashm_pull_meta,
        regions_bed = regions_bed_hg38,
        projection = "hg38",
        streamlined = FALSE,
        basic_columns = FALSE
    ) %>%
        select(any_of(all_cols))
})
hg38_ashm <- hg38_ashm %>%
    filter(Tumor_Sample_Barcode %in% sample_data$meta$Tumor_Sample_Barcode) %>%
    mutate(Pipeline = "SLMS-3")

grch37_ashm <- grch37_ashm %>% distinct()
hg38_ashm <- hg38_ashm %>% distinct()

diag_summary_maf(grch37_ashm, "grch37_ashm (final, pre-merge into maf)")
diag_summary_maf(hg38_ashm, "hg38_ashm (final, pre-merge into maf)")

print("done extracting aSHM mutations from GAMBLR.results")

# Where the bundle has every mutation of each genome: the curated aSHM regions and the padded lymphoma-gene windows
# pulled above. Written to gambl_mutations.db as genome_coverage, so tools can tell "no mutation" from "no data"
# (outside these, only coding calls and publication MAFs are present). Exomes are covered only where their capture
# kits reach, which isn't recorded here.
# scope: "full" where every mutation is present; "coding" for gene windows where only coding and splice calls were
# loaded (see full_body_genes above), so tools treat their non-coding parts as no data.
coverage_rows <- function(bed, build, source, scope = "full") {
    bed <- as.data.frame(bed)
    data.frame(genome_build = build, chrom = sub("^chr", "", as.character(bed[[1]])), start = as.integer(bed[[2]]),
               end = as.integer(bed[[3]]), source = source, name = as.character(bed[[4]]), scope = scope)
}
gene_window_rows <- function(bed, build) {
    x <- coverage_rows(bed, build, paste0("lymphoma gene +/- ", GENE_PAD_BP, " bp"))
    x$scope <- ifelse(x$name %in% c(full_body_genes, noncoding_genes), "full", "coding")
    w <- tss_windows(build)
    bind_rows(x, data.frame(genome_build = build, chrom = w$chrom, start = as.integer(w$start), end = as.integer(w$end),
                            source = paste0("LymphGen TSS +/- ", TSS_WINDOW_BP, " bp"), name = w$gene, scope = "full"))
}
sample_data$genome_coverage <- bind_rows(
    coverage_rows(regions_bed_grch37, "grch37", "aSHM region"),
    coverage_rows(regions_bed_hg38, "hg38", "aSHM region"),
    gene_window_rows(lymphoma_genes_bed_grch37, "grch37"),
    gene_window_rows(lymphoma_genes_bed_hg38, "hg38")
)
stopifnot(!anyNA(sample_data$genome_coverage$start), !anyNA(sample_data$genome_coverage$end))


# ============================================================================
# Phase 6: final maf assembly -- Publication rows + the consolidated SLMS-3
# pull + the aSHM-region pull, per genome build. No separate ashm table/slot
# -- maf and ashm had identical schemas, independent mutation_id sequences,
# and independent write-time dedup, with no code anywhere querying ashm in
# isolation (confirmed: GAMBLR.open's only reference is get_ssm_from_db()'s
# now-removed include_ashm toggle, which always merged it onto maf anyway).
# Pooled here unconditionally instead -- one table, one dedup pass in
# write_mutations_db.R. No `Study =` in any mutate() anywhere in this
# script; cohort membership lives entirely in sample_data$sample_study.
# ============================================================================
sample_data$grch37$maf <- bind_rows(
    grch37_publication_rows,
    slms3_grch37,
    grch37_ashm
)

sample_data$hg38$maf <- bind_rows(
    hg38_publication_rows,
    slms3_hg38,
    hg38_ashm
)

# grch37 rows of hg38_annotated_genes: the gene's SLMS-3 rows are replaced by its hg38 SLMS-3 rows lifted to grch37
# (GAMBLR.utils::liftover), keeping hg38's annotation; published rows (Pipeline "Publication") are left as published.
# Only samples with grch37 rows get lifted rows, and a row is kept only if it lifts to one interval of the same width.
lift_hg38_annotation <- function(grch37_maf, hg38_maf, genes) {
    for (g in genes) {
        symbols <- GAMBLR.utils::expand_gene_aliases(g)
        drop37 <- grch37_maf$Pipeline == "SLMS-3" & grch37_maf$Hugo_Symbol %in% symbols
        from38 <- hg38_maf %>%
            filter(Pipeline == "SLMS-3", Hugo_Symbol %in% symbols,
                   Tumor_Sample_Barcode %in% grch37_maf$Tumor_Sample_Barcode) %>%
            distinct() %>%
            mutate(.row = row_number(), .width = End_Position - Start_Position)
        lifted <- suppressMessages(GAMBLR.utils::liftover(from38, mode = "maf", target_build = "grch37")) %>%
            mutate(Chromosome = sub("^chr", "", as.character(Chromosome)), Strand = as.character(Strand),
                   Start_Position = as.integer(Start_Position), End_Position = as.integer(End_Position))
        one_piece <- lifted$.row %in% names(which(table(lifted$.row) == 1)) &
            (lifted$End_Position - lifted$Start_Position) == lifted$.width
        lifted <- lifted[one_piece, , drop = FALSE] %>% select(-.row, -.width)
        message(sprintf("[hg38 annotation] %s: %d grch37 SLMS-3 rows (%d coding) replaced by %d of %d hg38 rows lifted (%d coding)",
                        g, sum(drop37), sum(drop37 & grch37_maf$Variant_Classification %in% coding_classes),
                        nrow(lifted), nrow(from38), sum(lifted$Variant_Classification %in% coding_classes)))
        grch37_maf <- bind_rows(grch37_maf[!drop37, , drop = FALSE], lifted)
    }
    grch37_maf
}

# The other money diagnostic: per-study coding-classified counts, mirroring
# what get_all_coding_ssm() showed missing on the GSC -- printed at build
# time now instead of only being discoverable in a separate later session.
coding_classes <- c("Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del",
                     "Frame_Shift_Ins", "In_Frame_Del", "In_Frame_Ins",
                     "Splice_Site", "Splice_Region", "Nonstop_Mutation",
                     "Translation_Start_Site")
sample_data$grch37$maf <- lift_hg38_annotation(sample_data$grch37$maf, sample_data$hg38$maf, hg38_annotated_genes)
sample_data$build_notes <- c(hg38_annotated_genes = paste(hg38_annotated_genes, collapse = ","))
diag_summary_maf(sample_data$grch37$maf, "sample_data$grch37$maf (final, all Variant_Classifications)")
diag_summary_maf(sample_data$grch37$maf %>% filter(Variant_Classification %in% coding_classes), "sample_data$grch37$maf (final, coding-classified only)")
diag_summary_maf(sample_data$hg38$maf, "sample_data$hg38$maf (final, all Variant_Classifications)")
diag_summary_maf(sample_data$hg38$maf %>% filter(Variant_Classification %in% coding_classes), "sample_data$hg38$maf (final, coding-classified only)")

print("done extracting all mutations in lymphoma genes with GAMBLR.results")


# --- Persist the assembled data -------------------------------------------
# Previously this bundled the multi-GB `sample_data.rda`, and later a
# lightweight `sample_metadata` object shipped inside the package itself.
# That bundled-metadata object is retired: GAMBLR.open::get_gambl_metadata()
# (its only real consumer) now queries the sample_meta table in
# gambl_mutations.db directly instead, so metadata and mutation data always
# come from the same build with no separate reinstall-triggered refresh
# cadence to drift out of sync. This is built straight from the in-memory
# `sample_data` above, so there is no sample_data.rda round-trip.

print("Starting sqlite build")
source("data-raw/write_mutations_db.R")
write_mutations_db(
    sample_data,
    out_db = "gambl_mutations.db",
    source_desc = paste0("assemble_bundled_data.R @ ", format(Sys.Date()))
)


library(data.tree)

# genome_coverage is left out: data.tree reads its "name" column as the node name and stops
tree <- FromListSimple(sample_data[setdiff(names(sample_data), c("genome_coverage", "build_notes"))])
tree
