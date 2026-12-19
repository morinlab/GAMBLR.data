#!/usr/bin/env Rscript

library(usethis)
library(readr)
library(tidyr)
library(dplyr)

# Helper function to input the data objects
generate_data <- function(
    Row
    ){

    # What is the name of the object?
    data_object <- paste0(
            Row[["dataset"]],
            "_",
            Row[["focus"]],
            "_v",
            Row[["version"]]
        )

    # Where is it located?
    data_file <- paste0(
            getwd(),
            "/inst/extdata/",
            Row[["dataset"]],
            "/",
            Row[["version"]],
            "/",
            Row[["focus"]],
            ".tsv"
        )

    # Use the name of the object to store the associated data
    assign(
        data_object,
        read.delim(
            data_file
        )
    )
    # Generate .rda object with the data in it
    do.call(
        "use_data",
        list(as.name(data_object),
        overwrite = TRUE)
    )
}

# The latest aSHM catalogue comes from LLMPP (resources/curated/aSHM), its single source, so the package can't drift
# from the curated list that Lymphopedia, GAMBLR.chat and the mutations bundle use. LLMPP_DIR points at a local LLMPP
# checkout (e.g. to build from unpushed changes); otherwise main on GitHub is used. Columns are renamed to this
# package's conventions (chr_name, hg19_/hg38_start, hg19_/hg38_end). When the catalogue differs from the version
# `_latest` points to, it's written as the next version (e.g. 0.7) and `_latest` repointed, so earlier versions are
# never rewritten; that version's objects then need an entry in R/data.R.
llmpp_ashm <- function(file) {
    base <- Sys.getenv("LLMPP_DIR", "")
    src <- if (nzchar(base)) file.path(base, "resources/curated/aSHM", file) else
        paste0("https://raw.githubusercontent.com/morinlab/LLMPP/refs/heads/main/resources/curated/aSHM/", file)
    read.delim(src, colClasses = "character")
}
ashm_dir <- "inst/extdata/somatic_hypermutation_locations"
ashm_new <- list()
for (b in list(c("GRCh37", "somatic_hypermutation_locations_GRCh37.txt", "hg19"),
               c("GRCh38", "somatic_hypermutation_locations_hg38.txt", "hg38"))) {
    x <- llmpp_ashm(b[2])
    colnames(x)[1:3] <- c("chr_name", paste0(b[3], "_start"), paste0(b[3], "_end"))
    x[[2]] <- as.integer(x[[2]]); x[[3]] <- as.integer(x[[3]])
    stopifnot(identical(colnames(x), c("chr_name", paste0(b[3], c("_start", "_end")), "gene", "region", "regulatory_comment")),
              !anyNA(x[[2]]), !anyNA(x[[3]]), all(x[[3]] > x[[2]]))
    ashm_new[[b[1]]] <- x
}
ashm_current <- Sys.readlink(file.path(ashm_dir, "_latest"))
ashm_changed <- any(vapply(names(ashm_new), function(b) {
    old <- read.delim(file.path(ashm_dir, ashm_current, paste0(b, ".tsv")), colClasses = "character")
    new <- ashm_new[[b]]; new[] <- lapply(new, as.character); new[is.na(new)] <- "NA"; old[is.na(old)] <- "NA"
    !identical(unname(as.list(old)), unname(as.list(new)))
}, logical(1)))
if (ashm_changed) {
    ashm_next <- sprintf("%.1f", as.numeric(ashm_current) + 0.1)
    dir.create(file.path(ashm_dir, ashm_next), showWarnings = FALSE)
    for (b in names(ashm_new)) write_tsv(ashm_new[[b]], file.path(ashm_dir, ashm_next, paste0(b, ".tsv")), na = "NA")
    unlink(file.path(ashm_dir, "_latest"))
    file.symlink(ashm_next, file.path(ashm_dir, "_latest"))
    message("aSHM catalogue changed in LLMPP: written as version ", ashm_next, " (_latest -> ", ashm_next,
            "); document its objects in R/data.R")
}

# Coordinate-based data objects
# All possible names of datasets
datasets <- c(
    "somatic_hypermutation_locations"
)

# All possible genome builds
genome_builds <- c(
    "GRCh37",
    "GRCh38"
)

# All possible versions
# This will need to be modified with the release of new data
versions <- c(
    sort(setdiff(list.files("inst/extdata/somatic_hypermutation_locations"), "_latest")),
    "_latest"
)

# All possible combinations of data/genome build/version
all_coordinates <- expand.grid(
    dataset = datasets,
    focus = genome_builds,
    version = versions,
    stringsAsFactors = FALSE)


# Pathology-based data objects
# All possible names of datasets
datasets <- c(
    "lymphoma_genes"
)

# All possible genome builds
pathologies <- c(
    "bl",
    "dlbcl",
    "mcl"
)

# All possible versions
# This will need to be modified with the release of new data
versions <- c(
    "0.1",
    "0.2",
    "_latest"
)

# All possible combinations of data/pathology/version
all_pathologies <- expand.grid(
    dataset = datasets,
    focus = pathologies,
    version = versions,
    stringsAsFactors = FALSE)

all <- bind_rows(
    all_coordinates,
    all_pathologies
)

# Manually include legacy datasets
all <- bind_rows(
    all,
    tibble(
        dataset = c("lymphoma_genes"),
        focus = c("lymphoma_genes"),
        version = c("0.0")
    )
)

# For lymphoma genes v 0.2 add the LLMPP gene lists but only tier 1 and 2 genes
read_tsv("https://raw.githubusercontent.com/morinlab/LLMPP/refs/heads/main/resources/curated/bl_genes.tsv") %>%
    filter(Tier<3) %>%
    mutate(pathology = "BL") %>%
    write_tsv("inst/extdata/lymphoma_genes/0.2/bl.tsv")
read_tsv("https://raw.githubusercontent.com/morinlab/LLMPP/refs/heads/main/resources/curated/dlbcl_genes.tsv") %>%
    filter(Tier<3) %>%
    mutate(pathology = "DLBCL") %>%
    write_tsv("inst/extdata/lymphoma_genes/0.2/dlbcl.tsv")
read_tsv("https://raw.githubusercontent.com/morinlab/LLMPP/refs/heads/main/resources/curated/mcl_genes.tsv") %>%
    filter(Tier<3) %>%
    mutate(pathology = "MCL") %>%
    write_tsv("inst/extdata/lymphoma_genes/0.2/mcl.tsv")
read_tsv("https://raw.githubusercontent.com/morinlab/LLMPP/refs/heads/main/resources/curated/fl_genes.tsv") %>%
    filter(Tier<3) %>%
    mutate(pathology = "FL") %>%
    write_tsv("inst/extdata/lymphoma_genes/0.2/fl.tsv")
read_tsv("https://raw.githubusercontent.com/morinlab/LLMPP/refs/heads/main/resources/curated/mzl_genes.tsv") %>%
    filter(Tier<3) %>%
    mutate(pathology = "MZL") %>%
    write_tsv("inst/extdata/lymphoma_genes/0.2/mzl.tsv")
read_tsv("https://raw.githubusercontent.com/morinlab/LLMPP/refs/heads/main/resources/curated/cll_genes.csv") %>%
    mutate(pathology = "CLL", Tier = 1) %>%
    select("Gene" = "Hugo_Symbol", everything()) %>%
    write_tsv("inst/extdata/lymphoma_genes/0.2/cll.tsv")

# Generate the rdas for each object
apply(
    all,
    1,
    generate_data
)


grch37_ashm_regions <- read.delim(
    paste0(
                getwd(),
                "/inst/extdata/",
                "somatic_hypermutation_locations",
                "/",
                "_latest",
                "/",
                "GRCh37",
                ".tsv"
            )
)

hg38_ashm_regions <- read.delim(
    paste0(
                getwd(),
                "/inst/extdata/",
                "somatic_hypermutation_locations",
                "/",
                "_latest",
                "/",
                "GRCh38",
                ".tsv"
            )
)

#create alias for lymphoma genes
lymphoma_genes <- read.delim(
    paste0(
                getwd(),
                "/inst/extdata/",
                "lymphoma_genes",
                "/",
                "0.0",
                "/",
                "lymphoma_genes",
                ".tsv"
            )
)

use_data(grch37_ashm_regions, overwrite = TRUE)
use_data(hg38_ashm_regions, overwrite = TRUE)
use_data(lymphoma_genes, overwrite = TRUE)

#migrated resources
gene_blacklist = system.file("extdata", "gene_blacklist_with_IG.tsv", package = "GAMBLR.data") %>%
  read_tsv()

usethis::use_data(gene_blacklist, overwrite = TRUE)


hg38_oncogene = system.file("extdata", "oncogene_regions.hg38.tsv", package = "GAMBLR.data") %>%
  read_tsv(col_types="ciici")

usethis::use_data(hg38_oncogene, overwrite = TRUE)

grch37_oncogene = system.file("extdata", "oncogene_regions.grch37.tsv", package = "GAMBLR.data") %>%
  read_tsv(col_types="ciici")

usethis::use_data(grch37_oncogene, overwrite = TRUE)

hg38_partners = system.file("extdata","superenhancer_regions.hg38.tsv",package="GAMBLR.data") %>%
  read_tsv(col_types="ciici")

usethis::use_data(hg38_partners, overwrite = TRUE)

grch37_partners = system.file("extdata", "superenhancer_regions.grch37.tsv", package = "GAMBLR.data") %>%
  read_tsv(col_types="ciici")


#THis needs to be syncronized with the list above (it currently is out of sync!)
grch37_lymphoma_genes_bed = system.file("extdata","lymphoma_genes.grch37.bed",package="GAMBLR.data") %>%
  read_tsv()

usethis::use_data(grch37_lymphoma_genes_bed, overwrite = TRUE)

hg38_lymphoma_genes_bed = system.file("extdata","lymphoma_genes.hg38.bed",package="GAMBLR.data") %>%
  read_tsv()

usethis::use_data(hg38_lymphoma_genes_bed, overwrite = TRUE)


wright_genes_with_weights = system.file("extdata","WrightGenesWithWeights.txt",package="GAMBLR.data") %>%
  read.table(sep="\t",header=1) %>% rename(Ensembl_ID=EnsemblGeneID,Hugo_Symbol=GeneName)

usethis::use_data(wright_genes_with_weights, overwrite = TRUE)

dhitsig_genes_with_weights = system.file("extdata","DHITsigGenesWithWeights.txt",package="GAMBLR.data") %>%
  read.table(sep="\t",header=1) %>% rename(Ensembl_ID=ensembl_gene_id,Hugo_Symbol=GeneName)
usethis::use_data(dhitsig_genes_with_weights, overwrite = TRUE)

target_regions_hg38 = system.file("extdata","target_regions_hg38.txt",package="GAMBLR.data") %>%
  read.table(sep="\t",header=1)
usethis::use_data(target_regions_hg38, overwrite = TRUE)

target_regions_grch37 = system.file("extdata","target_regions_grch37.txt",package="GAMBLR.data") %>%
  read.table(sep="\t",header=1)
usethis::use_data(target_regions_grch37, overwrite = TRUE)

hotspot_regions_grch37 = system.file("extdata","hotspot_regions.grch37.tsv",package="GAMBLR.data") %>%
  read.table(sep="\t",header=1) %>%
  column_to_rownames("gene")
usethis::use_data(hotspot_regions_grch37, overwrite = TRUE)

hotspot_regions_hg38 = system.file("extdata","hotspot_regions.hg38.tsv",package="GAMBLR.data") %>%
  read.table(sep="\t",header=1) %>%
  column_to_rownames("gene")
usethis::use_data(hotspot_regions_hg38, overwrite = TRUE)

chromosome_arms_grch37 = system.file("extdata","chromosome_arms_grch37.tsv",package="GAMBLR.data") %>%
  read.table(sep="\t",header=1)
usethis::use_data(chromosome_arms_grch37, overwrite = TRUE)

chromosome_arms_hg38 = system.file("extdata","chromosome_arms_hg38.tsv",package="GAMBLR.data") %>%
  read.table(sep="\t",header=1)
usethis::use_data(chromosome_arms_hg38, overwrite = TRUE)

lymphgen_entrez = system.file("extdata","lymphgen_genes_entrez.txt",package="GAMBLR.data") %>%
  read_tsv()

entrez_map = system.file("extdata","hugo2entrez.tsv",package="GAMBLR.data") %>%
  read_tsv()

lymphgen_anno = left_join(lymphgen_entrez,entrez_map) %>% dplyr::rename("Hugo_Symbol"="Approved symbol") %>% dplyr::select(1:3)


library("biomaRt")

lymphoma_genes_pathologies <- c(
    "BL", "DLBCL", "MCL", "FL", "MCL"
)

lg_llmpp <- data.frame(Gene = NA)
for(p in lymphoma_genes_pathologies){
    this_p <- read_tsv(
        paste0(
            "inst/extdata/lymphoma_genes/0.2/",
            tolower(p),
            ".tsv")
    ) %>%
    dplyr::mutate(!!p := TRUE) %>%
    dplyr::rename(!!paste0(p, "_Tier") := Tier) %>%
    dplyr::select(Gene, starts_with(!!p))
    lg_llmpp <- full_join(this_p, lg_llmpp)
}
lg_llmpp <- lg_llmpp %>%
    drop_na(Gene) %>%
    mutate(across(where(is.logical), ~replace_na(., FALSE)))
lymphoma_genes <- lg_llmpp

ensembl = useMart(biomart="ENSEMBL_MART_ENSEMBL", host="https://grch37.ensembl.org", path="/biomart/martservice" ,dataset="hsapiens_gene_ensembl")
#need to get entrezgene_id, ensembl_gene_id using hgnc_symbol
gene_detail = getBM(attributes=c( 'ensembl_gene_id','entrezgene_id','hgnc_symbol'),
      filters = 'hgnc_symbol',
      values = lymphoma_genes$Gene,
      mart = ensembl,useCache = FALSE)
gene_detail <- gene_detail %>%
    distinct(hgnc_symbol, .keep_all = TRUE) %>%
    mutate(Gene = hgnc_symbol)

lymphoma_genes = left_join(lymphoma_genes,gene_detail)
lymphoma_genes$LymphGen=FALSE
lymphoma_genes[lymphoma_genes$entrezgene_id %in% lymphgen_anno$NCBI_Gene_ID,"LymphGen"] = TRUE

#load the Reddy gene list
reddy_genes = system.file("extdata","reddy_genes.tsv",package="GAMBLR.data") %>%
  read_tsv() %>% dplyr::rename("hgnc_symbol"="Approved symbol")

usethis::use_data(reddy_genes, overwrite = TRUE)

lymphoma_genes$Reddy = FALSE
lymphoma_genes[lymphoma_genes$hgnc_symbol %in% reddy_genes$hgnc_symbol,"Reddy"]=TRUE

reddy_only = reddy_genes[which(!reddy_genes$hgnc_symbol %in% lymphoma_genes$hgnc_symbol),"hgnc_symbol"]

ensembl = useMart("ensembl",dataset="hsapiens_gene_ensembl")

reddy_detail = getBM(attributes=c( 'ensembl_gene_id','entrezgene_id','hgnc_symbol'),
                    filters = 'hgnc_symbol',
                    values = reddy_only$hgnc_symbol,
                    mart = ensembl,useCache = FALSE)

#update any based on mapping to Ensembl ID
lymphoma_genes[lymphoma_genes$ensembl_gene_id %in% reddy_detail$ensembl_gene_id,"Reddy"]=TRUE

#reddy_only = dplyr::filter(reddy_detail,!ensembl_gene_id %in% lymphoma_genes$ensembl_gene_id ) %>%
#  group_by(ensembl_gene_id,hgnc_symbol) %>% slice_head() %>% ungroup() %>% dplyr::select(-entrezgene_id) %>% dplyr::rename("Gene"="hgnc_symbol") %>%
#  mutate(Reddy=TRUE)
#lymphoma_genes_comprehensive = bind_rows(reddy_only,lymphoma_genes) %>% dplyr::select(ensembl_gene_id,Gene,Reddy,LymphGen,Chapuy)



chapuy_genes = system.file("extdata","chapuy_genes.tsv",package="GAMBLR.data") %>%
  read_tsv() %>% dplyr::rename("hgnc_symbol"="gene")

lymphoma_genes$Chapuy = FALSE
lymphoma_genes[lymphoma_genes$hgnc_symbol %in% chapuy_genes$hgnc_symbol,"Chapuy"]=TRUE

#lymphoma_genes_comprehensive[lymphoma_genes_comprehensive$Gene %in% chapuy_genes$hgnc_symbol,"Chapuy"]=TRUE
#lymphoma_genes_comprehensive[!lymphoma_genes_comprehensive$Gene %in% chapuy_genes$hgnc_symbol,"Chapuy"]=FALSE


lymphoma_genes_comprehensive = read_tsv("inst/extdata/lymphoma_genes_comprehensive.tsv")

lacy = read_tsv("inst/extdata/lacy_genes.tsv") %>% dplyr::filter(`Included in statistical analysis`=='Yes',Feature!="Amplification")
lacy_genes = pull(lacy,Gene)
lymphoma_genes$Lacy = FALSE
lymphoma_genes[lymphoma_genes$hgnc_symbol %in% lacy_genes,"Lacy"]=TRUE

lymphoma_genes_comprehensive$Lacy = FALSE
lymphoma_genes_comprehensive[lymphoma_genes_comprehensive$Gene %in% lacy_genes,"Lacy"]=TRUE

lacy_ashm = dplyr::filter(lacy,!is.na(`Annotation as aSHM`)) %>% pull(Gene)
lymphoma_genes_comprehensive$aSHM = FALSE
lymphoma_genes_comprehensive[lymphoma_genes_comprehensive$Gene %in% lacy_ashm,"aSHM"]=TRUE
lymphoma_genes_comprehensive[lymphoma_genes_comprehensive$Gene %in% grch37_ashm_regions$gene,"aSHM"]=TRUE
lymphoma_genes_comprehensive = mutate(lymphoma_genes_comprehensive,aSHM=ifelse(grepl("HIST",Gene),TRUE,aSHM))
usethis::use_data(lymphoma_genes_comprehensive, overwrite = TRUE)



#ensembl = useMart(biomart="ENSEMBL_MART_ENSEMBL", host="https://grch37.ensembl.org", path="/biomart/martservice" ,dataset="hsapiens_gene_ensembl")
#need to get entrezgene_id, hgnc_symbol using ensembl_gene_id
#gene_detail = getBM(attributes=c( 'ensembl_gene_id','hgnc_symbol','chromosome_name'),
#                    filters = 'hgnc_symbol',
#                    values = chapuy_only$hgnc_symbol,
#                    mart = ensembl,useCache = FALSE) %>% dplyr::filter(chromosome_name %in% c(c(1:22),"X","Y")) %>%
#  dplyr::select(-chromosome_name) %>% dplyr::rename("Gene"="hgnc_symbol") %>%
#  mutate(Chapuy=TRUE) %>% dplyr:: filter(!Gene %in% lymphoma_genes_comprehensive$Gene)

#lymphoma_genes_comprehensive = bind_rows(gene_detail,lymphoma_genes_comprehensive) %>%
#  mutate(Reddy=ifelse(is.na(Reddy),FALSE,Reddy))

#lymphoma_genes_comprehensive[lymphoma_genes_comprehensive$Gene %in% lymphgen_anno$Hugo_Symbol,"LymphGen"] = TRUE
#lymphoma_genes_comprehensive[!lymphoma_genes_comprehensive$Gene %in% lymphgen_anno$Hugo_Symbol,"LymphGen"] = FALSE

#lymphoma_genes_comprehensive %>% dplyr::filter(Chapuy ==FALSE, Reddy==FALSE, LymphGen == FALSE)

lymphoma_genes = dplyr::select(lymphoma_genes,-entrezgene_id) %>% group_by(Gene,ensembl_gene_id) %>% slice_head() %>% ungroup()
usethis::use_data(lymphoma_genes, overwrite = TRUE)
#DLBCL_curated_genes = lymphoma_genes %>% dplyr::filter(DLBCL==TRUE) %>% pull(Gene)

#lymphoma_genes_comprehensive$curated = FALSE
#lymphoma_genes_comprehensive[lymphoma_genes_comprehensive$Gene %in% DLBCL_curated_genes,]$curated = TRUE
#lymphoma_genes_comprehensive = dplyr::filter(lymphoma_genes_comprehensive,Reddy==TRUE | Chapuy == TRUE | LymphGen == TRUE | curated == TRUE)
#lymphoma_genes_comprehensive$other_support = ""

#download gene annotations
#load library
library(curl)

#get data
curl::curl_download(url = "ftp://ftp.ensembl.org/pub/release-86/gtf/homo_sapiens/Homo_sapiens.GRCh38.86.gtf.gz",
                    destfile = "../gene_ann/Homo_sapiens.GRCh38.86.gtf.gz",
                    quiet = FALSE)

#read gtf into R
gtf_hg38 = rtracklayer::import('../gene_ann/Homo_sapiens.GRCh38.86.gtf.gz')

#tidy
gene_annotations_hg38 = as.data.frame(gtf_hg38) %>% #convert to data frame
  dplyr::filter(type == "gene") %>% #only keep genes
  dplyr::select(gene_id, seqnames, start, end, gene_name) %>% #select relevant columns
  dplyr::distinct(gene_id, .keep_all = TRUE) %>% #only keep unique elements (based on gene_id column)
  dplyr::mutate(seqnames = paste0("chr", seqnames)) %>% #add chromosome (seqnames) prefix
  dplyr::mutate(seqnames = as.factor(seqnames)) %>% #convert chromosome ( seqnames) variable to factor
  dplyr::rename(ensembl_gene_id = gene_id, chromosome = seqnames) %>% #rename columns to amtch expected format
  dplyr::mutate(hugo_symbol = gene_name) %>% #duplicate gene_name and rename it to hugo_symbol
  dplyr::arrange(chromosome, start) #sort data frame on chromosom, then start coordinates

#save gene coordinates to file (rda)
save(gene_annotations_hg38, file = "data/hg38_gene_coordinates.rda")



# Add QC data from the MIRAGE paper supplement
library(readr)
mirage_metrics <- read_tsv("inst/extdata/studies/mirage.csv")
mirage_metrics <- mirage_metrics %>%
    select(-c(TissuePreservation, SeqType, genome_build))

mirage_metrics <- mirage_metrics %>%
    left_join(
        .,
        read_tsv("inst/extdata/studies/mirage_ProportionCoverage30x.tsv"),
        by = "UID"
    ) %>%
    dplyr::rename("sample_id" = "UID")

colnames(mirage_metrics)
usethis::use_data(mirage_metrics, overwrite = TRUE)


hotspots_annotations <- system.file(
        "extdata",
        "hotspots_annotations.tsv",
        package = "GAMBLR.data"
    ) %>%
    read_tsv() %>%
    mutate(
        Chromosome = as.character(Chromosome)
    )
usethis::use_data(hotspots_annotations, overwrite = TRUE)


mirna_targetscan <- system.file(
        "extdata",
        "Predicted_Target_Locations.default_predictions.hg19.bed.gz",
        package = "GAMBLR.data"
    ) %>%
    read_tsv(
      col_names = c(
        "Chromosome",
        "Start_Position",
        "End_Position",
        "Gene:miRNA",
        "context++_score_percentile",
        "Strand",
        "SP",
        "EP",
        "color",
        "block_count",
        "sites",
        "block"
      )
    ) %>%
    select(
      "Chromosome",
      "Start_Position",
      "End_Position",
      "Gene:miRNA",
      "sites"
    ) %>%
    separate(
      "Gene:miRNA",
      into = c("Hugo_Symbol", "miRNA"),
      sep = ":"
    )
usethis::use_data(mirna_targetscan, overwrite = TRUE)


protein_domains <- system.file(
        "extdata",
        "protein_domains.tsv.gz",
        package = "GAMBLR.data"
    ) %>%
    read_tsv()
usethis::use_data(protein_domains, overwrite = TRUE)

# Cytobands
cytobands_grch37 <- system.file(
        "extdata",
        "cytobands_grch37.tsv",
        package = "GAMBLR.data"
    ) %>%
    read_tsv()
usethis::use_data(cytobands_grch37, overwrite = TRUE)

cytobands_hg38 <- system.file(
        "extdata",
        "cytobands_hg38.tsv",
        package = "GAMBLR.data"
    ) %>%
    read_tsv()
usethis::use_data(cytobands_hg38, overwrite = TRUE)

# DLBCL90 genes
dlbcl90_genes <- system.file(
        "extdata",
        "DLBCL90.txt",
        package = "GAMBLR.data"
    ) %>%
    read_tsv()
usethis::use_data(dlbcl90_genes, overwrite = TRUE)

# ENSG to Hugo_Symbol converter
gencode_to_symbol <- system.file(
        "extdata",
        "gencode_to_symbol.hg38.tsv",
        package = "GAMBLR.data"
    ) %>%
    read_tsv()
usethis::use_data(gencode_to_symbol, overwrite = TRUE)

# Gene identifier maps, flattened out of org.Hs.eg.db so that nothing needs that
# package at run time -- it is a build-time requirement of this script only,
# against a 456 MB recursive dependency tree for the live lookup. Served by
# get_gene_aliases() and used by GAMBLR.utils::lookup_gene_ids().
#
# Two objects, one per org.Hs.eg.db relation, deliberately NOT merged into one.
# ALIAS2EG and SYMBOL are different relations: about 0.4% of current symbols are
# also an alias of a different gene (RPS12 is an alias of MRPS12, LRP10 of LRP4,
# TRPM2 of CLU). Collapsing them into a single table with a unique alias column
# resolves those symbols to the wrong gene, or drops them, depending on which
# column you key on. Kept separate, each reproduces mapIds() exactly.
#
# Every alias pair is kept, in toTable()'s own row order, so that a match() on
# alias_symbol is mapIds(multiVals = "first") with no dedup needed.
if (!requireNamespace("org.Hs.eg.db", quietly = TRUE) ||
    !requireNamespace("AnnotationDbi", quietly = TRUE)) {
  stop("Building the gene identifier maps needs org.Hs.eg.db and AnnotationDbi.\n",
       '  BiocManager::install(c("AnnotationDbi", "org.Hs.eg.db"))\n',
       "  or: mamba install -c bioconda bioconductor-org.hs.eg.db",
       call. = FALSE)
}
gene_aliases <- local({
  al <- AnnotationDbi::toTable(org.Hs.eg.db::org.Hs.egALIAS2EG)
  data.frame(alias_symbol = al$alias_symbol,
             entrez_id    = as.integer(al$gene_id),
             stringsAsFactors = FALSE)
})
gene_symbols <- local({
  sy <- AnnotationDbi::toTable(org.Hs.eg.db::org.Hs.egSYMBOL)
  data.frame(entrez_id = as.integer(sy$gene_id),
             symbol    = sy$symbol,
             stringsAsFactors = FALSE)
})
# entrez_id is unique; symbol is not quite -- 17 symbols are shared by more than
# one Entrez id (DEL11P13 and other deletion-syndrome entries, plus HBD, MMD2,
# RNR1). match() on symbol takes the first row, as mapIds(multiVals = "first")
# does, so the shared ones resolve identically either way.
stopifnot(!anyDuplicated(gene_symbols$entrez_id))
message("gene_aliases: ", nrow(gene_aliases), " alias pairs; ",
        "gene_symbols: ", nrow(gene_symbols), " Entrez ids")
usethis::use_data(gene_aliases, overwrite = TRUE, compress = "xz")
usethis::use_data(gene_symbols, overwrite = TRUE, compress = "xz")

# BED panel of adaptive sampling targets
grch37_adaptive_sampling_targets = system.file("extdata","adaptive_sampling_targets.grch37.bed",package="GAMBLR.data") %>%
  read_tsv()
usethis::use_data(grch37_adaptive_sampling_targets, overwrite = TRUE)

hg38_adaptive_sampling_targets = system.file("extdata","adaptive_sampling_targets.hg38.bed",package="GAMBLR.data") %>%
  read_tsv()
usethis::use_data(hg38_adaptive_sampling_targets, overwrite = TRUE)