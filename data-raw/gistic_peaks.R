# gistic_peaks.R
#
# Builds inst/extdata/gistic_peaks.grch37.tsv and inst/extdata/gistic_runs.tsv:
# the significant focal peaks from GAMBL's own GISTIC2 runs, one table across
# all entities, plus the run each peak came from. Read by get_gistic_peaks().
# Run from the repository root:
#   Rscript data-raw/gistic_peaks.R
#
# WHAT IS AND IS NOT HERE
#
# Peak coordinates only -- no sample-level rows. A peak is a genomic interval
# plus the statistics of the cohort it was called on, so it combines with any
# segments you like for plotting (GAMBLR.viz::gistic_peak_plot() takes the
# peak table and seg_data as independent arguments). The per-sample manifest
# for each run -- which sample_id/seq_type went in, which CN caller each one
# resolved to, its baseline -- is deliberately NOT bundled here, because the
# cohorts include samples that are not public. It lives in the private gambl
# repo at data/metadata/gistic_run_samples.tsv, keyed by the same run_id.
#
# These are GAMBL's own calls, not published results. They are a source of
# CANDIDATE regions and of coordinates; they are never evidence for a tier in
# LLMPP resources/curated/cn_drivers.tsv, which takes published literature
# only. The chain is: peaks here -> decisions in LLMPP cn_peak_review.tsv ->
# curated features in GAMBLR.utils cnv_features.<build>.tsv.
#
# A peak's q_value and carrier fractions describe the cohort it was called on.
# Plotting an FL peak over DLBCL segments is fine -- the coordinates transfer --
# but those numbers do not. Always carry the entity column alongside them.
#
# RUNS ARE NOT VERSIONED HERE
#
# One run per (entity, projection) at a time. A new run replaces the old one on
# rebuild; git history of this script and gistic_runs.tsv is the audit trail.
# Because superseded runs disappear, anything that records a DECISION made
# against a run must store the run_id itself (cn_peak_review.run_id, the
# citation field of cnv_features): a run_id naming a run that is no longer
# bundled still says what the decision was made against, and input_md5 is how
# you confirm a re-run reproduces one that was dropped.
#
# INPUTS
#
# data-raw/gistic_runs.tsv  one row per run, hand-maintained. Parameters, the
#   mask and the generator are not recoverable from a GISTIC output directory,
#   so they have to be written down. lesions_dir, input_seg and cnv_mask are
#   local paths used at build time and are NOT written to inst/extdata; their
#   basenames and md5 sums are.
#
#   provenance_capture: "emitted" when the run wrote its own parameter record,
#   "reconstructed" when the row was assembled afterwards from what the
#   generator is known to emit. Reconstructed provenance is always quietly
#   incomplete -- prefer having prepare_GISTIC_inputs() write run_params.json
#   and run_manifest.tsv beside the seg file, and set "emitted".
#
# Each run's lesions_dir must hold GISTIC's all_lesions.conf_90.txt and, for
# the gene lists, amp_genes.conf_90.txt and del_genes.conf_90.txt.

suppressPackageStartupMessages(library(data.table))

runs_in    <- "data-raw/gistic_runs.tsv"
peaks_out  <- "inst/extdata/gistic_peaks.grch37.tsv"
runs_out   <- "inst/extdata/gistic_runs.tsv"
scores_out <- "inst/extdata/gistic_scores.grch37.tsv.gz"

stopifnot(file.exists(runs_in))
runs <- fread(runs_in, sep = "\t", colClasses = "character", na.strings = "NA")

# Local paths that must not ship: used to read and hash the inputs only.
local_cols <- c("lesions_dir", "input_seg", "cnv_mask")

md5_of <- function(path){
  if(is.na(path) || !nzchar(path)) return(NA_character_)
  path <- path.expand(path)
  if(!file.exists(path)) return(NA_character_)
  tools::md5sum(path)[[1]]
}

# "chr1:161354868-161740309(probes 1316:1326)" -> chrom/start/end. The probe
# range is dropped; GISTIC writes it only on all_lesions, not on amp_genes.
parse_locus <- function(x){
  x <- sub("\\(.*$", "", trimws(x))
  m <- regmatches(x, regexec("^chr?([0-9XYMT]+):([0-9]+)-([0-9]+)$", x))
  do.call(rbind, lapply(m, function(p){
    if(length(p) != 4) return(data.frame(chrom = NA_character_, start = NA_integer_, end = NA_integer_))
    data.frame(chrom = p[2], start = as.integer(p[3]), end = as.integer(p[4]))
  }))
}

# Genes per peak from amp_genes/del_genes.conf_90.txt. That file is TRANSPOSED
# relative to all_lesions -- one COLUMN per peak, genes running down the rows
# from "genes in wide peak" -- and its peaks are ordered by q value, not by
# peak number, so the two files are matched on the wide peak boundary string.
#
# A gene written [in brackets] is NOT a gene in the peak: GISTIC writes the
# NEAREST gene in brackets when the peak contains no genes at all. Verified on
# the FL run against grch37_gene_coordinates -- all four bracketed genes
# (ANKRD30BL, TUBB8, VIPR2, LINC00963) fall outside both the narrow and the
# wide peak. They are kept separately as nearest_gene and excluded from
# genes_wide_peak, whose peaks then correctly have no genes.
#
# This file lists genes of the WIDE peak only. For genes overlapping the
# narrow peak, intersect peak_start/peak_end with grch37_gene_coordinates --
# which is what GAMBLR.viz::gistic_peak_plot() does for its gene track.
read_gene_lists <- function(path){
  if(!file.exists(path)) return(NULL)
  g <- fread(path, sep = "\t", header = FALSE, colClasses = "character",
             na.strings = "", fill = TRUE)
  g <- as.data.frame(g)
  lab <- trimws(g[[1]])
  wide_row <- which(lab == "wide peak boundaries")
  first_gene <- which(lab == "genes in wide peak")
  if(!length(wide_row) || !length(first_gene)) return(NULL)
  out <- list()
  for(j in seq(2, ncol(g))){
    locus <- trimws(g[wide_row[1], j])
    if(is.na(locus) || !nzchar(locus)) next
    genes <- trimws(g[seq(first_gene[1], nrow(g)), j])
    genes <- genes[!is.na(genes) & nzchar(genes)]
    bracketed <- grepl("^\\[.*\\]$", genes)
    genes <- gsub("^\\[|\\]$", "", genes)
    out[[locus]] <- list(in_peak = genes[!bracketed], nearest = genes[bracketed])
  }
  out
}

# The genome-wide G-score curve, scores.gistic, is kept WHOLE rather than
# clipped to the significant peaks. It is far smaller than it looks: GISTIC
# writes one row per interval of constant G-score (median span 40 kb), not one
# per marker, so the FL run is 4,479 rows and 0.09 MB gzipped. Clipping to the
# wide peaks plus 2 Mb would drop 70% of the rows to save ~0.06 MB, and would
# cost the genome-wide amp/del qplot, give a silently truncated curve whenever
# `flank` exceeds the padding, and add a padding parameter to record per run.
read_scores <- function(path, run_id, entity){
  if(!file.exists(path)){
    message("  no scores.gistic for ", run_id, "; the G-score track will be unavailable")
    return(NULL)
  }
  s <- fread(path, sep = "\t", header = TRUE, check.names = FALSE)
  s <- as.data.frame(s)
  need <- c("Type", "Chromosome", "Start", "End", "G-score")
  missing <- setdiff(need, colnames(s))
  if(length(missing)) stop("run ", run_id, ": scores.gistic missing ", paste(missing, collapse = ", "))
  ty <- trimws(s$Type)
  out <- data.frame(
    run_id        = run_id,
    entity        = entity,
    direction     = ifelse(ty == "Amp", "gain", "loss"),
    chrom         = gsub("^chr", "", trimws(as.character(s$Chromosome))),
    start         = as.integer(s$Start),
    end           = as.integer(s$End),
    g_score       = as.numeric(s[["G-score"]]),
    neg_log10_q   = as.numeric(s[["-log10(q-value)"]]),
    avg_amplitude = as.numeric(s[["average amplitude"]]),
    frequency     = as.numeric(s[["frequency"]]),
    stringsAsFactors = FALSE)
  if(!all(out$direction %in% c("gain", "loss"))){
    stop("run ", run_id, ": unexpected Type value(s) in scores.gistic: ",
         paste(unique(ty[!ty %in% c("Amp", "Del")]), collapse = ", "))
  }
  out
}

all_peaks  <- list()
all_scores <- list()

for(i in seq_len(nrow(runs))){
  r <- as.list(runs[i, ])
  dir_i <- path.expand(r$lesions_dir)
  lesions_file <- file.path(dir_i, "all_lesions.conf_90.txt")
  if(!file.exists(lesions_file)){
    stop("run ", r$run_id, ": no all_lesions.conf_90.txt in ", dir_i)
  }

  les <- fread(lesions_file, sep = "\t", header = TRUE, colClasses = "character",
               na.strings = "", check.names = FALSE)
  les <- as.data.frame(les)
  # GISTIC writes a trailing tab, giving one all-NA column.
  if(all(is.na(les[[ncol(les)]]))) les[[ncol(les)]] <- NULL

  uname <- trimws(les[["Unique Name"]])
  # Each peak appears twice: the 0/1/2 threshold rows, then "- CN values" rows
  # carrying the actual copy change. The threshold rows are what carrier
  # counts come from; the CN rows are not used.
  is_cn <- grepl("- CN values$", uname)
  thr <- les[!is_cn, , drop = FALSE]

  meta_cols <- c("Unique Name", "Descriptor", "Wide Peak Limits", "Peak Limits",
                 "Region Limits", "q values",
                 "Residual q values after removing segments shared with higher peaks",
                 "Broad or Focal", "Amplitude Threshold")
  missing <- setdiff(meta_cols, colnames(thr))
  if(length(missing)) stop("run ", r$run_id, ": missing column(s) ", paste(missing, collapse = ", "))

  sample_cols <- setdiff(colnames(thr), meta_cols)
  n_samples <- length(sample_cols)

  vals <- suppressWarnings(
    matrix(as.integer(as.matrix(thr[, sample_cols, drop = FALSE])),
           nrow = nrow(thr), dimnames = list(NULL, sample_cols)))
  n_altered    <- rowSums(vals >= 1, na.rm = TRUE)
  n_high_level <- rowSums(vals >= 2, na.rm = TRUE)

  wide   <- parse_locus(thr[["Wide Peak Limits"]])
  narrow <- parse_locus(thr[["Peak Limits"]])
  region <- parse_locus(thr[["Region Limits"]])

  direction <- ifelse(grepl("^Amplification", trimws(thr[["Unique Name"]])), "gain", "loss")

  genes <- c(read_gene_lists(file.path(dir_i, "amp_genes.conf_90.txt")),
             read_gene_lists(file.path(dir_i, "del_genes.conf_90.txt")))
  wide_key <- paste0("chr", wide$chrom, ":", wide$start, "-", wide$end)
  gene_all <- vapply(wide_key, function(k){
    if(is.null(genes[[k]]) || !length(genes[[k]]$in_peak)) return(NA_character_)
    paste(genes[[k]]$in_peak, collapse = ";")
  }, character(1), USE.NAMES = FALSE)
  gene_nearest <- vapply(wide_key, function(k){
    if(is.null(genes[[k]]) || !length(genes[[k]]$nearest)) return(NA_character_)
    paste(genes[[k]]$nearest, collapse = ";")
  }, character(1), USE.NAMES = FALSE)

  p <- data.frame(
    run_id        = r$run_id,
    entity        = r$entity,
    projection    = r$projection,
    peak_id       = gsub("\\s+", " ", trimws(thr[["Unique Name"]])),
    direction     = direction,
    cytoband      = trimws(thr[["Descriptor"]]),
    chrom         = wide$chrom,
    wide_start    = wide$start,
    wide_end      = wide$end,
    peak_start    = narrow$start,
    peak_end      = narrow$end,
    region_start  = region$start,
    region_end    = region$end,
    q_value       = as.numeric(trimws(thr[["q values"]])),
    residual_q    = as.numeric(trimws(thr[["Residual q values after removing segments shared with higher peaks"]])),
    n_samples     = n_samples,
    n_altered     = n_altered,
    frac_altered  = round(n_altered / n_samples, 4),
    n_high_level  = n_high_level,
    genes_wide_peak   = gene_all,
    nearest_gene      = gene_nearest,
    stringsAsFactors = FALSE
  )

  if(any(is.na(p$chrom))) stop("run ", r$run_id, ": could not parse ", sum(is.na(p$chrom)), " locus string(s)")
  # Narrow peak must sit inside the wide peak, which is GISTIC's own invariant;
  # if it does not, the two blocks have been mis-paired.
  bad <- p$peak_start < p$wide_start | p$peak_end > p$wide_end
  if(any(bad)) stop("run ", r$run_id, ": narrow peak outside wide peak for ",
                    paste(p$peak_id[bad], collapse = ", "))

  # n_samples is computed, not declared; cross-check it only if the registry
  # happens to carry the column.
  stated <- suppressWarnings(as.integer(r$n_samples))
  if(length(stated) == 1L && !is.na(stated) && stated != n_samples){
    stop("run ", r$run_id, ": gistic_runs.tsv says n_samples = ", stated,
         " but all_lesions has ", n_samples)
  }

  message("run ", r$run_id, ": ", nrow(p), " peaks (", sum(direction == "gain"),
          " gain / ", sum(direction == "loss"), " loss), ", n_samples, " samples")
  all_peaks[[r$run_id]] <- p
  all_scores[[r$run_id]] <- read_scores(file.path(dir_i, "scores.gistic"),
                                        r$run_id, r$entity)
}

peaks <- do.call(rbind, all_peaks)
rownames(peaks) <- NULL
peaks <- peaks[order(peaks$entity, peaks$direction, peaks$q_value), ]

# Portable run table: local paths replaced by basename + md5.
runs_pub <- as.data.frame(runs)
runs_pub$input_md5    <- vapply(runs_pub$input_seg, md5_of, character(1), USE.NAMES = FALSE)
runs_pub$cnv_mask_md5 <- vapply(runs_pub$cnv_mask,  md5_of, character(1), USE.NAMES = FALSE)
runs_pub$input_seg    <- basename(path.expand(runs_pub$input_seg))
runs_pub$cnv_mask     <- ifelse(is.na(runs_pub$cnv_mask), NA_character_,
                                basename(path.expand(runs_pub$cnv_mask)))
runs_pub$n_samples <- vapply(runs_pub$run_id, function(id) all_peaks[[id]]$n_samples[1],
                             numeric(1), USE.NAMES = FALSE)
runs_pub$n_peaks   <- vapply(runs_pub$run_id, function(id) nrow(all_peaks[[id]]),
                             numeric(1), USE.NAMES = FALSE)
runs_pub <- runs_pub[, setdiff(colnames(runs_pub), "lesions_dir")]

# The command is long and reconstructed; keep it out of the hand-edited TSV and
# assemble it here from the parameters actually recorded, so the two cannot drift.
runs_pub$gistic_command <- with(runs_pub, paste0(
  "gistic2 -b <output_basedir> -seg ", input_seg, " -mk markers",
  " -refgene $CONDA_PREFIX/share/gistic2-", gistic_version, "-1/refgenefiles/", refgene_mat,
  ifelse(is.na(cnv_mask), "", paste0(" -cnv ", cnv_mask)),
  " -genegistic ", genegistic, " -broad ", broad, " -savegene 1",
  " -conf ", conf_level, " -v 30 -saveseg 0 -savedata 0",
  " -gcm ", gcm, " -maxseg ", maxseg, " -brlen ", brlen,
  " -js 1 -qvt ", qvt, " -td ", td, " -ta ", ta))

front <- c("run_id", "entity", "projection", "seq_type", "n_samples", "n_peaks",
           "input_md5", "cnv_mask_md5", "generator", "provenance_capture", "run_date")
runs_pub <- runs_pub[, c(front, setdiff(colnames(runs_pub), front))]

fwrite(peaks,    peaks_out, sep = "\t", na = "NA", quote = FALSE)
fwrite(runs_pub, runs_out,  sep = "\t", na = "NA", quote = TRUE)

message("\nwrote ", peaks_out, ": ", nrow(peaks), " peaks across ",
        length(unique(peaks$entity)), " entit(y/ies)")
message("wrote ", runs_out, ": ", nrow(runs_pub), " run(s)")

all_scores <- Filter(Negate(is.null), all_scores)
if(length(all_scores)){
  scores <- do.call(rbind, all_scores)
  rownames(scores) <- NULL
  scores <- scores[order(scores$entity, scores$direction,
                         suppressWarnings(as.numeric(scores$chrom)),
                         scores$chrom, scores$start), ]
  fwrite(scores, scores_out, sep = "\t", na = "NA", quote = FALSE, compress = "gzip")
  message("wrote ", scores_out, ": ", nrow(scores), " G-score intervals (",
          round(file.size(scores_out) / 1024), " KB gzipped)")
}
message("\nNOTE: the per-sample manifest is NOT built here. It is private; see the header.")
