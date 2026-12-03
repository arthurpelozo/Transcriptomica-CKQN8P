# Shared statistical functions; no vendor data are read here.
options(stringsAsFactors = FALSE)
set.seed(20260901)
if (exists('root') && dir.exists(file.path(root, 'env/library'))) {
  .libPaths(c(normalizePath(file.path(root, 'env/library')), .libPaths()))
}

read_tsv <- function(path) {
  if (!file.exists(path)) stop('Arquivo ausente: ', path, call. = FALSE)
  read.delim(path, check.names = FALSE, quote = '', comment.char = '',
             fileEncoding = 'UTF-8', na.strings = 'NA')
}

write_tsv <- function(x, path) {
  if (file.exists(path)) stop('Output ja existe: ', path)
  write.table(x, path, sep = '\t', quote = FALSE, row.names = FALSE, na = 'NA',
              fileEncoding = 'UTF-8')
}

write_matrix <- function(x, path, id = 'gene_id') {
  d <- data.frame(rownames(x), x, check.names = FALSE)
  names(d)[1] <- id
  write_tsv(d, path)
}

need_packages <- function() {
  packages <- c('edgeR', 'limma', 'statmod', 'yaml')
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop('Instale os pacotes com scripts/setup_R.R: ', paste(missing, collapse = ', '))
  if (utils::packageVersion('edgeR') < '4.2.0') stop('Este workflow requer edgeR >= 4.2 (QL v4).')
}

read_config <- function(root) {
  cfg <- yaml::read_yaml(file.path(root, 'config/analysis.yaml'))
  groups <- c('shCT_CT','shCT_DOX','shBclaf1_CT','shBclaf1_DOX')
  if (!identical(cfg$design, '~ 0 + group') || !identical(cfg$group_levels, groups)) {
    stop('Este workflow implementa ~ 0 + group e os quatro grupos pre-especificados; revisar codigo/testes para outro design.')
  }
  if (!isTRUE(all.equal(cfg$fdr, 0.05)) || cfg$normalization != 'TMM' ||
      !isTRUE(cfg$robust) || !identical(cfg$ql_legacy, FALSE)) {
    stop('A analise v1 requer FDR 0.05, TMM e QL v4 robusto. Alteracoes exigem uma versao de analise explicitamente revisada.')
  }
  cfg
}

validate_samples <- function(metadata) {
  groups <- c('shCT_CT', 'shCT_DOX', 'shBclaf1_CT', 'shBclaf1_DOX')
  required <- c('sample_id', 'vendor_sample_id', 'construct', 'dox', 'group', 'replicate', 'batch')
  if (!all(required %in% names(metadata))) stop('Colunas de metadata ausentes.')
  if (nrow(metadata) != 16L || anyNA(metadata[, required]) ||
      anyDuplicated(metadata$sample_id) || any(!nzchar(metadata$sample_id)) ||
      anyDuplicated(metadata$vendor_sample_id) || any(!nzchar(metadata$vendor_sample_id))) {
    stop('Esperadas 16 amostras com identificadores unicos e metadata completa.')
  }
  if (!setequal(metadata$group, groups) || any(table(metadata$group) != 4L)) stop('Esperadas 4 amostras por grupo.')
  if (any(paste(metadata$construct, metadata$dox, sep = '_') != metadata$group)) stop('Fatores incompativeis com group.')
  for (group in groups) {
    if (!identical(sort(as.integer(metadata$replicate[metadata$group == group])), 1:4)) stop('Replicas invalidas: ', group)
  }
  metadata$group <- factor(metadata$group, levels = groups)
  rownames(metadata) <- metadata$sample_id
  metadata
}

build_design <- function(metadata, contrast_table) {
  design <- model.matrix(~ 0 + group, data = metadata)
  colnames(design) <- levels(metadata$group)
  if (qr(design)$rank != ncol(design)) stop('Design sem posto completo.')
  required <- c('contrast', colnames(design), 'contrast_formula', 'positive_direction', 'negative_direction')
  if (!all(required %in% names(contrast_table)) || nrow(contrast_table) != 5L ||
      anyNA(contrast_table[, required]) || anyDuplicated(contrast_table$contrast)) stop('Tabela de contrastes invalida.')
  expected_names <- c('DOX_in_shCT', 'shBclaf1_minus_shCT_at_CT', 'shBclaf1_minus_shCT_at_DOX',
                      'DOX_in_shBclaf1', 'interaction_shBclaf1_minus_shCT_DOX_response')
  if (!identical(contrast_table$contrast, expected_names)) stop('Nomes/ordem dos cinco contrastes alterados.')
  contrasts <- t(as.matrix(contrast_table[, colnames(design), drop = FALSE]))
  storage.mode(contrasts) <- 'double'
  colnames(contrasts) <- contrast_table$contrast
  expected <- cbind(c(-1,1,0,0), c(-1,0,1,0), c(0,-1,0,1), c(0,0,-1,1), c(1,-1,-1,1))
  if (!isTRUE(all.equal(unname(contrasts), expected))) stop('Pesos/direcoes dos contrastes incorretos.')
  from_formula <- limma::makeContrasts(contrasts = contrast_table$contrast_formula, levels = colnames(design))
  if (!isTRUE(all.equal(unname(from_formula), expected))) stop('Formulas nao correspondem aos pesos dos contrastes.')
  list(design = design, contrasts = contrasts)
}

read_counts <- function(path, metadata) {
  d <- read_tsv(path)
  if (names(d)[1] != 'gene_id' || anyDuplicated(d$gene_id) || anyNA(d$gene_id) ||
      any(!nzchar(d$gene_id)) || nrow(d) < 2L) stop('gene_id deve ser unico, presente e nao vazio.')
  if (anyDuplicated(names(d)) || !setequal(names(d)[-1], metadata$sample_id)) {
    stop('Colunas de contagens devem corresponder exatamente a samples.tsv; CPM/vendor nao sao entradas validas.')
  }
  if (!all(vapply(d[-1], is.numeric, logical(1)))) stop('Contagens nao numericas.')
  counts <- as.matrix(d[, metadata$sample_id, drop = FALSE])
  rownames(counts) <- d$gene_id
  if (any(!is.finite(counts)) || any(counts < 0) || any(colSums(counts) <= 0)) stop('Contagens invalidas ou biblioteca vazia.')
  counts # Keep fractional featureCounts assignments; never round.
}

read_annotation <- function(path, ids) {
  annotation <- read_tsv(path)
  required <- c('gene_id', 'gene_symbol', 'gene_biotype')
  if (!all(required %in% names(annotation)) || anyDuplicated(annotation$gene_id) ||
      anyNA(annotation$gene_id) || !all(ids %in% annotation$gene_id)) stop('Anotacao incompleta ou gene_id duplicado.')
  annotation <- annotation[match(ids, annotation$gene_id), required, drop = FALSE]
  rownames(annotation) <- annotation$gene_id
  annotation
}

assert_primary_input <- function(root, cfg) {
  expected_paths <- c(counts_path = 'results/07_counts/count_matrix.tsv',
                      annotation_path = 'results/07_counts/gene_annotation.tsv',
                      count_provenance_path = 'results/07_counts/count_provenance.tsv')
  for (key in names(expected_paths)) {
    if (!identical(cfg[[key]], unname(expected_paths[key]))) stop('Entrada primaria deve permanecer em ', expected_paths[key])
    if (!file.exists(file.path(root, cfg[[key]]))) stop('Entrada independente ainda ausente: ', cfg[[key]],
      '. Concluir FASTQ -> contagens; a matriz vendor nao pode substitui-la.')
  }
  review <- read_tsv(file.path(root, 'metadata/review_status.tsv'))
  required <- c('sample_mapping', 'biological_independence', 'reference_and_umi', 'technical_benchmark')
  if (!all(c('item','status','reviewer') %in% names(review)) || anyDuplicated(review$item) ||
      !all(required %in% review$item)) stop('review_status.tsv invalido.')
  review <- review[match(required, review$item), ]
  if (anyNA(review[, c('status','reviewer')]) || any(review$status != 'PASS') || any(!nzchar(review$reviewer))) {
    stop('Revisoes experimentais/tecnicas pendentes em metadata/review_status.tsv. Ver README.')
  }
  provenance <- read_tsv(file.path(root, cfg$count_provenance_path))
  fields <- c('source', 'matrix_md5', 'annotation_md5', 'sample_manifest_md5', 'assembly', 'gtf_release', 'umi_deduplicated')
  if (nrow(provenance) != 1L || !all(fields %in% names(provenance)) || anyNA(provenance[,fields])) stop('Provenance incompleta.')
  if (provenance$source != 'independent_fastq' || provenance$umi_deduplicated != 'true' ||
      any(provenance[,fields] == 'TO_CONFIRM') || any(provenance[,fields] == '')) stop('Origem independente/deduplicacao nao confirmada.')
  paths <- c(matrix_md5 = cfg$counts_path, annotation_md5 = cfg$annotation_path,
             sample_manifest_md5 = 'config/samples.tsv')
  for (field in names(paths)) {
    if (tolower(provenance[[field]]) != unname(tools::md5sum(file.path(root, paths[field])))) {
      stop('Checksum nao corresponde: ', field)
    }
  }
  invisible(provenance)
}

prepare_edger <- function(counts, metadata, annotation, design, cfg) {
  auxiliary <- grepl(cfg$exclude_gene_id_regex, rownames(counts))
  if (all(auxiliary) || any(colSums(counts[!auxiliary, , drop = FALSE]) <= 0)) stop('Biblioteca sem contagens endogenas.')
  y0 <- edgeR::DGEList(counts = counts[!auxiliary, , drop = FALSE],
                       genes = annotation[!auxiliary, , drop = FALSE], group = metadata$group)
  keep <- edgeR::filterByExpr(y0, design = design)
  if (sum(keep) < 2L) stop('Menos de dois genes passam filterByExpr.')
  y <- y0[keep, , keep.lib.sizes = FALSE]
  if (any(y$samples$lib.size <= 0)) stop('Biblioteca vazia apos filtragem.')
  y <- edgeR::calcNormFactors(y, method = cfg$normalization)
  status <- rep('auxiliary_reference_excluded', nrow(counts))
  status[!auxiliary] <- ifelse(keep, 'retained', 'low_expression')
  list(y = y, filter = data.frame(gene_id = rownames(counts), status = status),
       raw_library_size = colSums(counts), endogenous_library_size = colSums(y0$counts),
       logcpm = edgeR::cpm(y, log = TRUE, prior.count = cfg$prior_count_logcpm))
}

fit_edger <- function(y, design, cfg) {
  y <- edgeR::estimateDisp(y, design, robust = cfg$robust)
  fit <- edgeR::glmQLFit(y, design, robust = cfg$robust, legacy = cfg$ql_legacy)
  list(y = y, fit = fit)
}

test_contrasts <- function(fit, contrasts, contrast_table, cfg) {
  tables <- lapply(seq_len(ncol(contrasts)), function(i) {
    test <- edgeR::glmQLFTest(fit, contrast = contrasts[, i])
    tab <- edgeR::topTags(test, n = Inf, sort.by = 'PValue', adjust.method = 'BH')$table
    tab$contrast <- colnames(contrasts)[i]
    tab$contrast_formula <- contrast_table$contrast_formula[i]
    tab$positive_direction <- contrast_table$positive_direction[i]
    tab$negative_direction <- contrast_table$negative_direction[i]
    tab$analysis_version <- cfg$analysis_version
    tab$significant <- tab$FDR < cfg$fdr
    tab$direction <- ifelse(tab$logFC > 0, 'positive', ifelse(tab$logFC < 0, 'negative', 'zero'))
    tab$signed_sqrt_F <- sign(tab$logFC) * sqrt(pmax(tab$F, 0))
    tab
  })
  names(tables) <- colnames(contrasts)
  tables
}

parse_run_id <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 2L || args[1] != '--run-id' || !grepl('^[A-Za-z0-9_-]+$', args[2])) {
    stop('Uso: Rscript scripts/<etapa>.R --run-id <identificador_novo>')
  }
  args[2]
}

run_stage <- function(root, stage, run_id, action) {
  out <- file.path(root, 'results', stage, run_id)
  if (dir.exists(out)) stop('Diretorio de output ja existe: ', out, '. Use outro run-id.')
  dir.create(out, recursive = TRUE)
  prov <- file.path(root, 'provenance', run_id)
  logdir <- file.path(root, 'logs', run_id)
  dir.create(prov, recursive = TRUE, showWarnings = FALSE)
  dir.create(logdir, recursive = TRUE, showWarnings = FALSE)
  logpath <- file.path(logdir, paste0(stage, '.log'))
  if (file.exists(logpath)) stop('Log ja existe: ', logpath)
  log <- file(logpath, open = 'wt')
  sink(log, split = TRUE)
  sink(log, type = 'message')
  on.exit({
    writeLines(capture.output(sessionInfo()), file.path(prov, paste0('sessionInfo_', stage, '.txt')))
    sink(type = 'message'); sink(); close(log)
  }, add = TRUE)
  cat('Inicio ', stage, ': ', format(Sys.time(), tz = 'UTC'), ' UTC\n', sep = '')
  git <- if (nzchar(Sys.which('git'))) suppressWarnings(system2('git', c('-C', shQuote(root), 'rev-parse', 'HEAD'), stdout = TRUE, stderr = FALSE)) else character()
  if (!length(git) || !is.null(attr(git, 'status'))) git <- 'NOT_A_GIT_REPOSITORY_OR_NO_COMMIT'
  writeLines(git, file.path(prov, paste0('git_commit_', stage, '.txt')))
  tryCatch({
    action(out, prov)
    writeLines('COMPLETE', file.path(out, 'STATUS.txt'))
    cat('Concluido: ', out, '\n', sep = '')
  }, error = function(e) {
    writeLines(c('FAILED', conditionMessage(e)), file.path(out, 'STATUS.txt'))
    cat('ERRO: ', conditionMessage(e), '\nLog: ', logpath, '\n', sep = '')
    stop(e)
  })
}

config_snapshot <- function(root) {
  paths <- c('config/samples.tsv', 'config/contrasts.tsv', 'config/analysis.yaml',
             'metadata/experiment_metadata.yaml', 'metadata/review_status.tsv',
             'results/07_counts/count_matrix.tsv', 'results/07_counts/gene_annotation.tsv',
             'results/07_counts/count_provenance.tsv')
  paths <- c(paths, paste0('scripts/', list.files(file.path(root, 'scripts'), '[.]R$', recursive = TRUE)))
  setNames(unname(tools::md5sum(file.path(root, paths))), paths)
}

save_pdf <- function(path, draw, width = 10, height = 8) {
  grDevices::pdf(path, width = width, height = height, onefile = TRUE)
  on.exit(grDevices::dev.off(), add = TRUE)
  draw()
}

group_colors <- c(shCT_CT = '#0072B2', shCT_DOX = '#56B4E9',
                  shBclaf1_CT = '#D55E00', shBclaf1_DOX = '#E69F00')
