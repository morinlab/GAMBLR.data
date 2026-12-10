#' @title Get the studies supporting the curated gene lists
#'
#' @description Returns the full reference for studies cited by the curated
#' lymphoma gene lists (the `citations` table of [gambl_reference_db()], built
#' from LLMPP's `misc/citations_details.tsv`).
#'
#' @details Citekeys are those of LLMPP's `morinlab.bib`. Use
#' [get_gene_evidence()] to see which study supports each gene.
#'
#' @param citekeys Optional citekeys to return. Default: every study.
#'
#' @return A data frame with one row per study: `citekey`, `pmid`, `date`,
#'   `methodology` (e.g. "WGS", "exome", "Sanger"), `n_tumour_normal`,
#'   `n_unpaired_tumours`, `n_cell_lines` (sample counts, where curated),
#'   `citation` (the full reference) and `source_version`.
#'
#' @export
#'
#' @examples
#' get_citations("chapuyMolecularSubtypesDiffuse2018")
#'
#' # every study, newest first
#' head(dplyr::arrange(get_citations(), dplyr::desc(date)))
get_citations <- function(citekeys = NULL) {
    con <- gambl_reference_db()
    out <- dplyr::tbl(con, "citations")
    if (!is.null(citekeys)) {
        out <- dplyr::filter(out, citekey %in% !!citekeys)
    }
    out <- as.data.frame(dplyr::collect(out))
    if (!is.null(citekeys)) {
        unknown <- setdiff(citekeys, out$citekey)
        if (length(unknown) > 0) {
            warning("no citation for: ", paste(unknown, collapse = ", "))
        }
    }
    out
}


#' @title Get the evidence behind curated lymphoma genes
#'
#' @description For each gene and lymphoma entity in the curated gene lists,
#' returns its confidence tier, curated mutation effect, the study supporting
#' its inclusion and the study supporting its mutation effect, with full
#' references.
#'
#' @details Reads the `gene_entity` and `citations` tables of
#' [gambl_reference_db()], the same curated lists [get_genes()] returns.
#' `mutation_effect` is LOF (loss of function), GOF (gain of function) or NEO
#' (neomorphic), where curated. MCL, MZL and PMBCL list a supporting study
#' (citekey) but no PMID; their PMIDs come from the citations table.
#'
#' @param genes Optional gene symbols. Default: every curated gene.
#' @param entities Optional lymphoma entities, e.g. `"DLBCL"`. Default: every
#'   entity.
#' @param curated_only When TRUE (default), drop retired Tier 3 genes. Ignored
#'   when `tier` is supplied.
#' @param tier Optional confidence tiers to keep, e.g. `1`.
#'
#' @return A data frame with one row per gene and entity: `gene`, `entity`,
#'   `tier`, `mutation_effect`, `citekey`, `pmid`, `citation` (the supporting
#'   study), `effect_citekey` and `effect_pmid` (the study supporting the
#'   mutation effect; it may not be in [get_citations()], and `effect_pmid` can
#'   list several PMIDs separated by "; ").
#'
#' @export
#'
#' @examples
#' get_gene_evidence(c("EZH2", "MEF2B"), entities = "DLBCL")
#'
#' # tier 1 DLBCL loss-of-function genes and the study supporting each
#' ev <- get_gene_evidence(entities = "DLBCL", tier = 1)
#' head(ev[ev$mutation_effect %in% "LOF", c("gene", "citekey", "pmid")])
get_gene_evidence <- function(genes = NULL,
                              entities = NULL,
                              curated_only = TRUE,
                              tier = NULL) {
    keep_tiers <- if (!is.null(tier)) {
        as.integer(tier)
    } else if (curated_only) {
        c(1L, 2L)
    } else {
        c(1L, 2L, 3L)
    }
    con <- gambl_reference_db()
    ge <- dplyr::tbl(con, "gene_entity") %>%
        dplyr::filter(tier %in% !!keep_tiers)
    if (!is.null(genes)) {
        ge <- dplyr::filter(ge, gene %in% !!genes)
    }
    if (!is.null(entities)) {
        # entity names match case-insensitively ("chl" and "CHL" both mean "cHL")
        ge <- dplyr::filter(ge, toupper(entity) %in% !!toupper(entities))
    }
    cites <- dplyr::tbl(con, "citations") %>%
        dplyr::select(citekey, citation)
    ge %>%
        dplyr::left_join(cites, by = "citekey") %>%
        dplyr::select(gene, entity, tier, mutation_effect, citekey, pmid, citation,
                      effect_citekey, effect_pmid) %>%
        dplyr::arrange(gene, entity) %>%
        dplyr::collect() %>%
        as.data.frame()
}
