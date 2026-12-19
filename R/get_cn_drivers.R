#' @title Curated copy number drivers
#'
#' @description The LLMPP curated recurrent copy number drivers, one row per
#' gene (or region) and entity, from the `cn_drivers` table of the bundled
#' reference database. Tiers rest on **published literature only**, never on
#' GAMBL's own calls: contrast [get_gistic_peaks()], which is GAMBL's GISTIC
#' output and nominates candidates rather than establishing drivers.
#'
#' @details Rows with an empty `gene` are region-only: a recurrent event with
#' no gene attributed to it, either because no study has attributed one or
#' because the event is arm-level. Those rows carry the cytoband in `region`
#' and are the ones with no gene page on Lymphopedia.
#'
#' `region` is a cytoband (`"2p16.1"`) or a cytoband range (`"10q23-q25"`).
#' `attribution` records how a gene was tied to the region, as
#' `type:pmid[,pmid]` pairs separated by `;`, where type is one of
#' `sole_gene`, `cis_expression`, `structural_variant`, `mutation` or
#' `functional`.
#'
#' @param entity Optional entity/entities to keep, e.g. "FL". Default NULL: all.
#' @param direction Optional "gain" or "loss". Default NULL: both.
#' @param genes Optional gene symbol(s) to keep.
#' @param tier Optional tier(s) to keep, 1 or 2.
#'
#' @return A data frame with gene, entity, region, direction, cn_level, tier,
#' citekey, pmid, confirmed_by_pmid, attribution, notes and source_version.
#'
#' @export
#'
#' @examples
#' get_cn_drivers("FL")
#' get_cn_drivers(genes = "FCGR2B")
get_cn_drivers = function(entity = NULL,
                          direction = NULL,
                          genes = NULL,
                          tier = NULL){

    con = gambl_reference_db()
    d = DBI::dbGetQuery(con, "select * from cn_drivers")

    if(!is.null(entity))    d = d[d$entity %in% entity, , drop = FALSE]
    if(!is.null(direction)){
        direction = match.arg(direction, c("gain", "loss"), several.ok = TRUE)
        d = d[d$direction %in% direction, , drop = FALSE]
    }
    if(!is.null(genes))     d = d[!is.na(d$gene) & d$gene %in% genes, , drop = FALSE]
    if(!is.null(tier))      d = d[d$tier %in% tier, , drop = FALSE]

    rownames(d) = NULL
    d
}
