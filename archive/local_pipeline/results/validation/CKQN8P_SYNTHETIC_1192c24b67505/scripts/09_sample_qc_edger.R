#!/usr/bin/env Rscript
# Independent counts -> filterByExpr -> TMM -> sample QC. No automatic exclusions.
if (.Platform$OS.type == 'windows') invisible(Sys.setlocale('LC_CTYPE', 'English_United States.utf8'))
script <- sub('^--file=', '', grep('^--file=', commandArgs(), value = TRUE)[1])
root <- normalizePath(file.path(dirname(script), '..'), winslash = '/', mustWork = TRUE)
source(file.path(root, 'scripts/R/common.R'), encoding = 'UTF-8')
run_id <- parse_run_id()

run_stage(root, '09_sample_qc', run_id, function(out, prov) {
  need_packages()
  cfg <- yaml::read_yaml(file.path(root, 'config/analysis.yaml'))
  set.seed(cfg$seed)
  assert_primary_input(root, cfg)
  metadata <- validate_samples(read_tsv(file.path(root, 'config/samples.tsv')))
  ct <- read_tsv(file.path(root, 'config/contrasts.tsv'))
  model <- build_design(metadata, ct)
  counts <- read_counts(file.path(root, cfg$counts_path), metadata)
  annotation <- read_annotation(file.path(root, cfg$annotation_path), rownames(counts))
  prep <- prepare_edger(counts, metadata, annotation, model$design, cfg)
  y <- prep$y
  write_tsv(metadata, file.path(out, 'samples_used.tsv'))
  write_matrix(model$design, file.path(out, 'design_matrix.tsv'), 'sample_id')
  write_matrix(model$contrasts, file.path(out, 'contrast_matrix.tsv'), 'coefficient')
  write_tsv(prep$filter, file.path(out, 'gene_filter.tsv'))
  write_matrix(y$counts, file.path(out, 'filtered_counts.tsv'))
  write_matrix(edgeR::cpm(y), file.path(out, 'normalized_CPM.tsv'))
  write_matrix(prep$logcpm, file.path(out, 'logCPM.tsv'))
  libs <- data.frame(sample_id = metadata$sample_id, group = metadata$group,
                     raw_library_size = prep$raw_library_size,
                     endogenous_library_size = prep$endogenous_library_size,
                     lib_size = y$samples$lib.size, norm_factor = y$samples$norm.factors,
                     effective_lib_size = y$samples$lib.size * y$samples$norm.factors)
  write_tsv(libs, file.path(out, 'normalization_factors.tsv'))
  pearson <- cor(prep$logcpm, method = 'pearson')
  spearman <- cor(prep$logcpm, method = 'spearman')
  write_matrix(pearson, file.path(out, 'sample_correlation_pearson.tsv'), 'sample_id')
  write_matrix(spearman, file.path(out, 'sample_correlation_spearman.tsv'), 'sample_id')
  pca <- prcomp(t(prep$logcpm), center = TRUE, scale. = FALSE)
  variance <- pca$sdev^2 / sum(pca$sdev^2)
  write_tsv(data.frame(PC = seq_along(variance), variance_explained = variance), file.path(out, 'pca_variance.tsv'))
  write_tsv(data.frame(sample_id = metadata$sample_id, group = metadata$group, pca$x), file.path(out, 'pca_scores.tsv'))
  colors <- unname(group_colors[as.character(metadata$group)])
  save_pdf(file.path(out, 'sample_qc.pdf'), function() {
    par(mar = c(8, 4, 4, 1))
    barplot(libs$lib_size / 1e6, names.arg = metadata$sample_id, las = 2, col = colors,
            ylab = 'Contagens retidas (milhoes)', main = 'Tamanho das bibliotecas apos filtragem')
    barplot(libs$norm_factor, names.arg = metadata$sample_id, las = 2, col = colors,
            ylab = 'Fator TMM', main = 'Fatores de normalizacao'); abline(h = 1, lty = 2)
    par(mar = c(5, 4, 4, 2))
    limma::plotMDS(y, labels = metadata$sample_id, col = colors, main = 'MDS: leading logFC')
    plot(pca$x[,1:2], col = colors, pch = 19,
         xlab = sprintf('PC1 (%.1f%%)', 100*variance[1]), ylab = sprintf('PC2 (%.1f%%)', 100*variance[2]),
         main = 'PCA de logCPM TMM; genes sem padronizacao de variancia')
    text(pca$x[,1:2], labels = metadata$sample_id, pos = 3, cex = .6)
    legend('topright', legend = names(group_colors), col = group_colors, pch = 19, cex = .8)
    densities <- lapply(seq_len(ncol(prep$logcpm)), function(i) density(prep$logcpm[,i]))
    plot(densities[[1]], xlim = range(sapply(densities, function(d) range(d$x))),
         ylim = c(0, max(sapply(densities, function(d) max(d$y)))),
         col = colors[1], main = 'Densidade de logCPM (genes retidos)', xlab = 'log2 CPM')
    for (i in 2:length(densities)) lines(densities[[i]], col = colors[i])
    hc <- hclust(as.dist(1 - pearson))
    heatmap(pearson, Rowv = as.dendrogram(hc), Colv = as.dendrogram(hc), scale = 'none',
            symm = TRUE, col = hcl.colors(50, 'Blues 3'), margins = c(8,8),
            RowSideColors = colors, ColSideColors = colors, main = 'Correlacao Pearson de logCPM')
  })
  snapshot <- config_snapshot(root)
  write_tsv(data.frame(path = names(snapshot), md5 = unname(snapshot)), file.path(prov, '09_input_checksums.tsv'))
  saveRDS(list(y = y, metadata = metadata, model = model, contrast_table = ct,
               cfg = cfg, logcpm = prep$logcpm, input_checksums = snapshot,
               run_id = run_id, source = 'independent_fastq'), file.path(out, 'edger_input.rds'))
  writeLines(c('# QC entre amostras', '',
    paste('Genes antes da filtragem:', nrow(counts)), paste('Genes retidos:', nrow(y)),
    'ERCC foram separados do universo de genes endogenos antes de filterByExpr/TMM.',
    'PCA usa todos os genes retidos, com centragem e sem escalar variancias.',
    'Nenhuma amostra foi excluida e nenhuma covariavel foi adicionada.',
    'Revisar as figuras antes de interpretar os cinco testes; separacao dos grupos nao e requisito de validade.'),
    file.path(out, 'sample_qc_report.md'))
})
