# Why is library(<package>) slow on this host?
#
#   Rscript --vanilla tools/check_load_time.R [package] [--bioc-check]
#
# Reports the R and library paths, a CPU baseline, the installed dependency set with the R each package was built
# against, and a profile of library() that attributes time to S4 method-table rebuilding -- the term that dominated
# GAMBLR.utils before its Bioconductor imports were dropped, and the measurement the whole dependency-lightening
# effort came out of. Paste the output whole.
#
# --bioc-check adds BiocManager::valid(), which needs the network.

args <- commandArgs(trailingOnly = TRUE)
flags <- grep("^--", args, value = TRUE)
named <- setdiff(args, flags)
pkg <- if (length(named)) named[1] else "GAMBLR.data"
bioc_check <- "--bioc-check" %in% flags

if (!nzchar(system.file(package = pkg))) stop(pkg, " is not installed in ", paste(.libPaths(), collapse = ", "))

cat("== R and library paths\n")
cat(R.version.string, "|", R.version$platform, "\n")
print(.libPaths())
print(Sys.getenv(c("R_LIBS", "R_LIBS_USER", "R_LIBS_SITE")))

cat("\n== CPU baseline (a modern laptop ~0.05 s; a busy shared host, several times that)\n")
print(system.time(for (i in 1:1e7) NULL)[["elapsed"]])

cat("\n== Installed dependency set\n")
db <- installed.packages()
deps <- tools::package_dependencies(pkg, db = db, recursive = TRUE,
                                    which = c("Depends", "Imports", "LinkingTo"))[[pkg]]
deps <- sort(unique(c(pkg, deps)))
info <- do.call(rbind, lapply(deps, function(p) {
  path <- system.file(package = p)
  if (!nzchar(path)) return(data.frame(pkg = p, version = NA, built = "NOT INSTALLED", lib = NA))
  d <- packageDescription(p)
  data.frame(pkg = p, version = d$Version, built = sub(";.*", "", d$Built), lib = dirname(path))
}))
libs <- unique(stats::na.omit(info$lib))
# Patch-level build differences (4.3.0 vs 4.3.3) are harmless and several library folders are normal. The case worth
# catching is a library carried across a MINOR R version, which leaves S4 method tables to be rebuilt on every load.
minor <- sub("^R ([0-9]+\\.[0-9]+).*", "\\1", info$built)
cat(sprintf("%d packages | %d library folder%s | built under R %s\n",
            nrow(info), length(libs), if (length(libs) == 1) "" else "s",
            paste(sort(unique(stats::na.omit(minor))), collapse = ", ")))
missing <- info[info$built == "NOT INSTALLED", ]
if (nrow(missing)) {
  cat("\nNot installed:", paste(missing$pkg, collapse = ", "), "\n")
}
majority <- names(sort(table(minor), decreasing = TRUE))[1]
odd <- info[!is.na(minor) & minor != majority, ]
if (nrow(odd)) {
  cat("\n", nrow(odd), " package(s) built under a different minor R than ", majority,
      " -- this is what makes S4 loading thrash:\n", sep = "")
  print(head(odd[order(odd$built), ], 20), row.names = FALSE)
  if (nrow(odd) > 20) cat("... and", nrow(odd) - 20, "more\n")
  cat("Reinstall those against R ", majority, ".\n", sep = "")
} else {
  cat("Every dependency was built under R ", majority, ". Nothing anomalous.\n", sep = "")
}

if (bioc_check && requireNamespace("BiocManager", quietly = TRUE)) {
  cat("\n== BiocManager::valid()\n")
  print(tryCatch(BiocManager::valid(), error = function(e) conditionMessage(e)))
}

cat("\n== Profiling library(", pkg, ")\n", sep = "")
prof <- tempfile(fileext = ".prof")
Rprof(prof, interval = 0.02)
elapsed <- system.time(suppressMessages(library(pkg, character.only = TRUE)))[["elapsed"]]
Rprof(NULL)
by_total <- summaryRprof(prof)$by.total
pick <- function(names_) max(c(0, by_total[rownames(by_total) %in% names_, "total.time"]))
s4 <- pick(c("\"methods::cacheMetaData\"", "\"cacheMetaData\""))
cpu <- pick("\"library\"")
cat(sprintf("%.1f s elapsed, %.1f s CPU, %.1f s rebuilding S4 method tables (cacheMetaData), %d namespaces\n",
            elapsed, cpu, s4, length(loadedNamespaces())))
print(head(by_total, 12))

cat("\n== Verdict\n")
if (elapsed < 15) {
  cat("Normal.\n")
} else if (cpu < 0.5 * elapsed) {
  cat("Slow, but mostly waiting on storage rather than computing. Run it again: if the second pass is fast,\n",
      "it was a cold file cache on a networked filesystem.\n", sep = "")
} else if (s4 > 0.4 * cpu) {
  cat("Slow, and mostly S4 method-table rebuilding. Some is normal -- it grows with the number of S4 packages\n",
      "attached and is ~4x slower on Bioconductor 3.20 than 3.22. Far more suggests a mixed library; re-run\n",
      "with --bioc-check.\n", sep = "")
} else {
  cat("Slow, but not mainly S4 method tables. Send the profile above to Ryan.\n")
}