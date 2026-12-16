#' @title Significant focal peaks from GAMBL's GISTIC2 runs
#'
#' @description The significant focal copy number peaks called by GISTIC2 on
#' GAMBL cohorts, one table across entities, with the narrow (minimal) and wide
#' peak limits for each. Use it to get coordinates for a peak without having to
#' keep a GISTIC output directory around: pair the peaks with any segments you
#' like, e.g. `GAMBLR.viz::gistic_peak_plot()`, which takes the peak table and
#' `seg_data` as independent arguments.
#'
#' @details Built by `data-raw/gistic_peaks.R` and shipped as
#' `inst/extdata/gistic_peaks.grch37.tsv`, with one row per run in
#' `inst/extdata/gistic_runs.tsv` ([gistic_runs]). The tables are read once per
#' session.
#'
#' These are GAMBL's own calls, not published results. They are a source of
#' candidate regions and of coordinates; they are not evidence that a region is
#' a driver, and the LLMPP curated `cn_drivers.tsv` takes published literature
#' only. The chain is: peaks here, decisions in `cn_peak_review.tsv`, curated
#' features in `GAMBLR.utils::get_cnv_features()`.
#'
#' A peak's `q_value`, `frac_altered` and related counts describe **the cohort
#' it was called on**. Plotting an FL peak over DLBCL segments is fine, since
#' the coordinates transfer, but those statistics do not: keep `entity` next to
#' them wherever they are shown.
#'
#' One run per entity and projection is bundled at a time; a new run replaces
#' the old one. Anything that records a decision made against a run should
#' therefore store `run_id`, which stays meaningful after the run's rows are
#' gone, and `gistic_runs()$input_md5` is how a re-run is checked against a
#' dropped one. The per-sample manifest of each run is not public and is not
#' bundled.
#'
#' @param entity Optional pathology to keep, e.g. "FL". Default NULL: all.
#' @param direction Optional "gain" or "loss". Default NULL: both.
#' @param cytoband Optional cytoband(s) to keep, e.g. "6q14.3".
#' @param run_id Optional run(s) to keep. Default NULL: all bundled runs.
#' @param max_q Optional q value cutoff. GISTIC reports peaks above the usual
#' thresholds, so the bundled table includes peaks you would not normally call
#' significant: set this to e.g. 0.1 or 0.25 to drop them.
#' @param projection Genome build. Only "grch37" is available so far; peaks are
#' never lifted between builds, so an hg38 table means a GISTIC run on hg38
#' segments.
#'
#' @return A data frame with run_id, entity, projection, peak_id, direction,
#' cytoband, chrom, the wide peak (wide_start, wide_end), the narrow peak
#' (peak_start, peak_end), the broad region (region_start, region_end),
#' q_value, residual_q, n_samples, n_altered, frac_altered, n_high_level,
#' genes_wide_peak and nearest_gene. `genes_wide_peak` lists genes of the wide
#' peak, and is NA where the peak contains none, in which case `nearest_gene`
#' gives GISTIC's nearest gene, which lies OUTSIDE the peak. For genes
#' overlapping the narrow peak, intersect peak_start/peak_end with
#' [grch37_gene_coordinates].
#'
#' @export
#'
#' @examples
#' # every FL deletion peak reaching q < 0.1
#' get_gistic_peaks("FL", direction = "loss", max_q = 0.1)
#'
#' # one peak's minimal region
#' get_gistic_peaks("FL", cytoband = "6q14.3")[, c("cytoband", "chrom",
#'                                                 "peak_start", "peak_end")]
get_gistic_peaks = function(entity = NULL,
                            direction = NULL,
                            cytoband = NULL,
                            run_id = NULL,
                            max_q = NULL,
                            projection = "grch37"){

    projection = match.arg(projection, c("grch37"))
    peaks = .gistic_table("gistic_peaks.grch37.tsv", "peaks")

    if(!is.null(entity)) peaks = peaks[peaks$entity %in% entity, , drop = FALSE]
    if(!is.null(direction)){
        direction = match.arg(direction, c("gain", "loss"), several.ok = TRUE)
        peaks = peaks[peaks$direction %in% direction, , drop = FALSE]
    }
    if(!is.null(cytoband)) peaks = peaks[peaks$cytoband %in% cytoband, , drop = FALSE]
    if(!is.null(run_id))   peaks = peaks[peaks$run_id %in% run_id, , drop = FALSE]
    if(!is.null(max_q))    peaks = peaks[peaks$q_value <= max_q, , drop = FALSE]

    rownames(peaks) = NULL
    peaks
}

#' @title Genome-wide G-score curves from GAMBL's GISTIC2 runs
#'
#' @description GISTIC's `scores.gistic` for each bundled run: the G-score, its
#' q value, mean amplitude and carrier frequency along the genome, separately
#' for gains and losses. Backs the G-score track of
#' `GAMBLR.viz::gistic_peak_plot()` and is enough on its own for a genome-wide
#' amplification/deletion plot.
#'
#' @details Kept whole rather than clipped to the significant peaks. GISTIC
#' writes one row per interval of constant G-score, not one per marker, so this
#' is far smaller than it sounds -- the FL run is 4,479 rows.
#'
#' The rows do not tile the genome: they are bounded by marker positions, so
#' with sparse markers much of the genome has no row. A stretch with no row is
#' NOT G-score zero; carry each row's value forward until the next one starts,
#' as `gistic_peak_plot()` does.
#'
#' @param entity Optional pathology to keep, e.g. "FL". Default NULL: all.
#' @param direction Optional "gain" or "loss". Default NULL: both.
#' @param chrom Optional chromosome(s), without the "chr" prefix.
#' @param run_id Optional run(s) to keep. Default NULL: all bundled runs.
#' @param projection Genome build. Only "grch37" is available so far.
#'
#' @return A data frame with run_id, entity, direction, chrom, start, end,
#' g_score, neg_log10_q, avg_amplitude and frequency.
#'
#' @export
#'
#' @examples
#' sc = get_gistic_scores("FL", direction = "loss", chrom = "6")
#' sc[which.max(sc$g_score), ]
get_gistic_scores = function(entity = NULL,
                             direction = NULL,
                             chrom = NULL,
                             run_id = NULL,
                             projection = "grch37"){

    projection = match.arg(projection, c("grch37"))
    sc = .gistic_table("gistic_scores.grch37.tsv.gz", "scores")

    if(!is.null(entity)) sc = sc[sc$entity %in% entity, , drop = FALSE]
    if(!is.null(direction)){
        direction = match.arg(direction, c("gain", "loss"), several.ok = TRUE)
        sc = sc[sc$direction %in% direction, , drop = FALSE]
    }
    if(!is.null(chrom)){
        chrom = gsub("^chr", "", as.character(chrom))
        sc = sc[sc$chrom %in% chrom, , drop = FALSE]
    }
    if(!is.null(run_id)) sc = sc[sc$run_id %in% run_id, , drop = FALSE]

    rownames(sc) = NULL
    sc
}

#' @title The GISTIC2 runs behind [get_gistic_peaks]
#'
#' @description One row per bundled GISTIC run: the cohort, the parameters, the
#' mask and the checksums of the inputs. The per-sample manifest (which
#' sample_id and seq_type went in, which CN caller each resolved to) is not
#' public and lives in the private gambl repository, keyed by `run_id`.
#'
#' @details `provenance_capture` says how the row was filled: "emitted" when
#' the run wrote its own parameter record, "reconstructed" when it was
#' assembled afterwards from what the generator is known to emit. Treat
#' `gistic_command` on a reconstructed row as the command that was followed,
#' not one captured verbatim.
#'
#' @return A data frame with run_id, entity, projection, seq_type, n_samples,
#' n_peaks, input_md5, cnv_mask_md5, generator, provenance_capture, run_date,
#' the GISTIC parameters and the `GAMBLR.utils::prepare_GISTIC_inputs()`
#' arguments where they apply.
#'
#' @export
#'
#' @examples
#' gistic_runs()[, c("run_id", "entity", "n_samples", "n_peaks", "input_md5")]
gistic_runs = function(){
    .gistic_table("gistic_runs.tsv", "runs")
}

.gistic_cache = new.env(parent = emptyenv())

.gistic_table = function(file, key){
    if(is.null(.gistic_cache[[key]])){
        path = system.file("extdata", file, package = "GAMBLR.data")
        if(!nzchar(path)) stop("GAMBLR.data is missing extdata/", file)
        d = utils::read.delim(
            path, sep = "\t", header = TRUE, stringsAsFactors = FALSE,
            na.strings = "NA", quote = "\"", comment.char = "")
        # chrom must be character, as it is in grch37_gene_coordinates,
        # cytobands_grch37 and the rest of GAMBLR's coordinate tables. Left to
        # read.delim it comes back integer, because autosome names are all
        # digits, and then every join against those tables fails on type.
        if("chrom" %in% colnames(d)) d$chrom = as.character(d$chrom)
        .gistic_cache[[key]] = d
    }
    .gistic_cache[[key]]
}
