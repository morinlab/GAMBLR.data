#!/usr/bin/env Rscript

# Fail if DESCRIPTION declares a dependency the conda environment file does not
# install. Nothing else keeps the two in step: the environment list is written
# by hand, which is how a Suggests entry once reached CI as the opaque
# "Package suggested but not available: 'seqminer'".
#
# Usage: Rscript .github/scripts/check_env_deps.R [DESCRIPTION] [env.yaml]
#
# Base R only, so it runs in any environment that has R at all.

args <- commandArgs(trailingOnly = TRUE)
desc_file <- if (length(args) > 0) args[1] else "DESCRIPTION"
yaml_file <- if (length(args) > 1) args[2] else "envs/gamblr_data.yaml"

# Every package DESCRIPTION asks for, with version constraints stripped. R
# itself is not a conda package under the r- naming scheme, so it drops out.
fields <- read.dcf(desc_file, fields = c("Depends", "Imports", "Suggests"))
declared <- unlist(strsplit(paste(na.omit(as.vector(fields)), collapse = ","), ","))
declared <- trimws(sub("[(].*", "", declared))
declared <- setdiff(declared[nzchar(declared)], "R")

# The dependencies: block of the environment file, and only that block --
# channels are a list of the same shape.
lines <- readLines(yaml_file, warn = FALSE)
start <- grep("^dependencies:\\s*$", lines)
if (length(start) != 1) {
  stop(yaml_file, " has no single dependencies: block", call. = FALSE)
}
rest <- lines[seq.int(start + 1, length(lines))]
ends <- grep("^[^[:space:]#]", rest)
if (length(ends)) rest <- rest[seq_len(ends[1] - 1)]
installed <- grep("^\\s+-\\s+\\S", rest, value = TRUE)
installed <- trimws(sub("^\\s*-\\s*", "", installed))
installed <- trimws(sub("[=<>].*", "", installed))

# conda-forge names R packages r-<lowercase>; Bioconductor ones carry a
# bioconductor- prefix instead, so accept either spelling.
candidates <- function(p) c(paste0("r-", tolower(p)), paste0("bioconductor-", tolower(p)))
missing <- declared[!vapply(declared, function(p) any(candidates(p) %in% installed), logical(1))]

if (length(missing)) {
  cat(sprintf("::error::%s does not install: %s (declared in %s)\n",
              yaml_file,
              paste(sprintf("%s -> %s", missing, vapply(missing, function(p) candidates(p)[1], "")),
                    collapse = ", "),
              desc_file))
  quit(status = 1)
}

cat(sprintf("%s covers all %d dependencies declared in %s\n",
            yaml_file, length(declared), desc_file))
