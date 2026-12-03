#!/usr/bin/env Rscript
# Explicit setup only. Does not run analyses or update unrelated user packages.
if (.Platform$OS.type == 'windows') invisible(Sys.setlocale('LC_CTYPE', 'English_United States.utf8'))
options(stringsAsFactors = FALSE)
set.seed(20260901)
script <- sub('^--file=', '', grep('^--file=', commandArgs(), value = TRUE)[1])
root <- normalizePath(file.path(dirname(script), '..'), winslash = '/', mustWork = TRUE)
setwd(root)
dir.create('env/library', recursive = TRUE, showWarnings = FALSE)
.libPaths(c(normalizePath('env/library'), .libPaths()))
options(repos = c(CRAN = 'https://cloud.r-project.org'))
if (!requireNamespace('renv', quietly = TRUE)) install.packages('renv', lib = 'env/library')
lock <- file.path(root, 'env/renv.lock')
if (file.exists(lock)) {
  renv::restore(project = root, lockfile = lock, library = file.path(root, 'env/library'), prompt = FALSE)
} else {
  renv::install(c('bioc::edgeR', 'bioc::limma', 'statmod', 'yaml'), project = root,
                library = file.path(root, 'env/library'))
  renv::snapshot(project = root, lockfile = lock, library = file.path(root, 'env/library'),
                 packages = c('edgeR','limma','statmod','yaml','renv'), prompt = FALSE)
}
dir.create('provenance/setup', recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path('provenance/setup',
            paste0('sessionInfo_', format(Sys.time(), '%Y%m%dT%H%M%S'), '.txt')))
