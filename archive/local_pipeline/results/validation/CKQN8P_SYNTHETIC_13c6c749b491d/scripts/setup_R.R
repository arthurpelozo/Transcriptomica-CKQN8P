#!/usr/bin/env Rscript
# Explicit setup only. Does not run analyses or update unrelated user packages.
if (.Platform$OS.type == 'windows') {
  # Package installers spawn R subprocesses, which must inherit a valid Windows locale.
  Sys.setenv(LC_ALL = 'English_United States.utf8', LC_CTYPE = 'English_United States.utf8', LANG = 'English_United States.utf8')
  invisible(Sys.setlocale('LC_ALL', 'English_United States.utf8'))
}
options(stringsAsFactors = FALSE)
set.seed(20260901)
script <- sub('^--file=', '', grep('^--file=', commandArgs(), value = TRUE)[1])
root <- normalizePath(file.path(dirname(script), '..'), winslash = '/', mustWork = TRUE)
setwd(root)
source(file.path(root, 'scripts/R/common.R'), encoding = 'UTF-8')
args <- commandArgs(trailingOnly = TRUE)
if (length(args) && !identical(args, '--capture-installed')) stop('Uso: Rscript scripts/setup_R.R [--capture-installed]')
run_id <- paste0('setup_', format(Sys.time(), '%Y%m%dT%H%M%S'), '_', Sys.getpid())
run_stage(root, 'setup', run_id, function(out, prov) {
dir.create('env/library', recursive = TRUE, showWarnings = FALSE)
.libPaths(c(normalizePath('env/library'), .libPaths()))
options(repos = c(CRAN = 'https://cloud.r-project.org'))
if (!requireNamespace('renv', quietly = TRUE)) install.packages('renv', lib = 'env/library')
lock <- file.path(root, 'env/renv.lock')
capture <- identical(commandArgs(trailingOnly = TRUE), '--capture-installed')
if (capture) {
  if (file.exists(lock)) stop('Lockfile ja existe; nao sera substituido.')
  renv::snapshot(project = root, lockfile = lock, library = .libPaths(),
                 packages = c('edgeR','limma','statmod','yaml','renv'), prompt = FALSE)
} else if (file.exists(lock)) {
  # Reuse only installed versions matching the lock; do not update the user's library.
  source_libraries <- setdiff(.libPaths(), normalizePath(file.path(root, 'env/library')))
  installed <- installed.packages(lib.loc = source_libraries)
  installed <- installed[!duplicated(rownames(installed)), , drop = FALSE]
  locked <- renv::lockfile_read(lock)$Packages
  candidates <- intersect(rownames(installed), names(locked))
  matches <- candidates[vapply(candidates, function(p) installed[p, 'Version'] == locked[[p]]$Version, logical(1))]
  if (length(matches)) renv::hydrate(packages = matches, sources = source_libraries,
     library = file.path(root, 'env/library'), project = root, prompt = FALSE)
  renv::restore(project = root, lockfile = lock, library = file.path(root, 'env/library'), prompt = FALSE)
} else {
  renv::install(c('bioc::edgeR', 'bioc::limma', 'statmod', 'yaml'), project = root,
                library = file.path(root, 'env/library'), prompt = FALSE)
  renv::snapshot(project = root, lockfile = lock, library = file.path(root, 'env/library'),
                 packages = c('edgeR','limma','statmod','yaml','renv'), prompt = FALSE)
}
writeLines('Dependencias registradas/restauradas; nenhuma analise biologica executada.', file.path(out, 'setup_report.txt'))
})
