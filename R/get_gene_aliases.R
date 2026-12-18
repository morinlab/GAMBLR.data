#' @title Gene aliases, Entrez IDs and current symbols
#'
#' @description Alias and retired gene symbols joined to their Entrez ID and
#' current HGNC symbol, from the bundled [gene_aliases] and [gene_symbols] maps.
#' Those are flattened snapshots of org.Hs.eg.db taken when the package data is
#' built, so resolving a symbol needs no annotation package at run time. For
#' symbol resolution rather than the table itself, see
#' [GAMBLR.utils::lookup_gene_ids()].
#'
#' @details The two maps mirror different org.Hs.eg.db relations and are kept
#' apart on purpose: around 0.4% of current symbols are also an alias of a
#' different gene (`RPS12` is an alias of MRPS12, `LRP10` of LRP4), so a single
#' merged table resolves those to the wrong gene. This function left-joins them
#' for convenience, which loses nothing, but a lookup that has to match
#' `mapIds()` exactly should go through [GAMBLR.utils::lookup_gene_ids()], which
#' picks the right map for the direction asked for.
#'
#' `alias_symbol` is not unique: every alias pair is kept, in the order
#' org.Hs.eg.db returns them, so the first row for an alias is the one
#' `mapIds(multiVals = "first")` would give. `symbol` is NA for an Entrez ID with
#' no current symbol. Matching is exact and case-sensitive, as through `mapIds()`.
#'
#' @param aliases Optional alias or symbol(s) to look up. Default NULL: all rows.
#' @param entrez_ids Optional Entrez ID(s) to look up, integer or character.
#'
#' @return A data frame with alias_symbol, entrez_id and symbol. Rows matching
#' either argument are returned when both are given.
#'
#' @export
#'
#' @examples
#' get_gene_aliases(aliases = c("WHSC1", "MLLT4", "HIST1H1B"))
#' get_gene_aliases(entrez_ids = 4609)
get_gene_aliases = function(aliases = NULL,
                            entrez_ids = NULL){

    d = GAMBLR.data::gene_aliases

    if(!is.null(aliases) || !is.null(entrez_ids)){
        keep = rep(FALSE, nrow(d))
        if(!is.null(aliases)){
            keep = keep | d$alias_symbol %in% as.character(aliases)
        }
        if(!is.null(entrez_ids)){
            ids = suppressWarnings(as.integer(entrez_ids))
            keep = keep | d$entrez_id %in% ids[!is.na(ids)]
        }
        d = d[keep, , drop = FALSE]
    }

    sym = GAMBLR.data::gene_symbols
    d$symbol = sym$symbol[match(d$entrez_id, sym$entrez_id)]

    rownames(d) = NULL
    d
}
