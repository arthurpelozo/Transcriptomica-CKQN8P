#!/usr/bin/env Rscript
# The only statistical-workflow entrypoint that reads the vendor expression matrix.
# With no independent counts, produces a descriptive technical baseline only.
if (.Platform$OS.type == 'windows') invisible(Sys.setlocale('LC_CTYPE', 'English_United States.utf8'))
script <- sub('^--file=', '', grep('^--file=', commandArgs(), value = TRUE)[1])
root <- normalizePath(file.path(dirname(script), '..'), winslash = '/', mustWork = TRUE)
source(file.path(root, 'scripts/R/common.R'), encoding = 'UTF-8')
run_id <- parse_run_id()

run_stage(root, '08_vendor_benchmark', run_id, function(out, prov) {
  metadata <- validate_samples(read_tsv(file.path(root, 'config/samples.tsv')))
  vendor_path <- file.path(root, 'Raw_Data/CKQN8P_results/CKQN8P-expression-matrix.tsv')
  vendor <- read_tsv(vendor_path)
  columns <- paste0(metadata$vendor_sample_id, '_count')
  if (!all(c('gene_id', columns) %in% names(vendor)) || anyDuplicated(vendor$gene_id)) stop('Matriz vendor inesperada.')
  vc <- as.matrix(vendor[, columns, drop = FALSE])
  rownames(vc) <- vendor$gene_id; colnames(vc) <- metadata$sample_id
  if (!is.numeric(vc) || any(!is.finite(vc)) || any(vc < 0)) stop('Contagens vendor invalidas.')
  mapping_path <- file.path(root, 'Raw_Data/CKQN8P_results/CKQN8P-mapping-stats-reads.csv')
  mapping <- read.csv(mapping_path, check.names = FALSE)
  labels <- paste0(sub('^CKQN8P_', '', metadata$vendor_sample_id), '__', metadata$construct, '_',
                    metadata$dox, '_rep_', metadata$replicate, '_')
  if (anyDuplicated(mapping[[1]]) || !setequal(labels, mapping[[1]])) stop('Mapeamento vendor nao corresponde a metadata.')
  mapping <- mapping[match(labels, mapping[[1]]), ]
  total <- mapping[['Uniquely Mapped']] + mapping[['Multi-mapped']] + mapping[['Unmapped']]
  baseline <- data.frame(sample_id = metadata$sample_id, group = metadata$group,
    vendor_alignment_input_reads = total, vendor_unique_pct = 100 * mapping[['Uniquely Mapped']] / total,
    vendor_multi_pct = 100 * mapping[['Multi-mapped']] / total,
    vendor_mapped_pct = 100 * (total - mapping[['Unmapped']]) / total,
    vendor_unmapped_pct = 100 * mapping[['Unmapped']] / total,
    vendor_count_sum = colSums(vc), vendor_genes_count_ge5 = colSums(vc >= 5))
  write_tsv(baseline, file.path(out, 'vendor_technical_baseline.tsv'))
  # Do not call these totals raw FASTQ reads: their denominator is the vendor alignment report.
  group_summary <- aggregate(baseline[, c('vendor_mapped_pct', 'vendor_unmapped_pct')],
                              list(group = baseline$group), mean)
  write_tsv(group_summary, file.path(out, 'vendor_mapping_by_group.tsv'))
  our_path <- file.path(root, 'results/07_counts/count_matrix.tsv')
  report <- c('# Benchmark tecnico Plasmidsaurus', '',
    'As contagens vendor sao usadas apenas nesta etapa; nenhuma expressao diferencial foi calculada.',
    'Percentuais de mapping usam como denominador a soma das categorias do CSV do fornecedor.',
    'Nao comparar esse denominador diretamente a reads brutas sem considerar trimming e filtros.')
  status <- data.frame(item = c('raw_qc','mapping','umi_dedup','assignment','count_concordance'),
                        status = rep('NOT_COMPARABLE', 5), note = rep('Metricas independentes ainda nao fornecidas.', 5))
  if (file.exists(our_path)) {
    ours <- read_counts(our_path, metadata)
    ids <- intersect(rownames(ours), rownames(vc))
    if (length(ids) < 3) stop('Menos de 3 gene IDs em comum com vendor.')
    compare <- lapply(seq_len(ncol(ours)), function(i) {
      x <- log2(ours[ids, i] + 1); v <- log2(vc[ids, i] + 1)
      if (sd(x) == 0 || sd(v) == 0) stop('Sem variacao para correlacao.')
      line <- lm(v ~ x)
      data.frame(sample_id = colnames(ours)[i], common_genes = length(ids),
        ours_only = sum(!rownames(ours) %in% rownames(vc)), vendor_only = sum(!rownames(vc) %in% rownames(ours)),
        pearson_log_counts = cor(x,v), spearman_log_counts = cor(x,v,method='spearman'),
        slope_vendor_on_ours = unname(coef(line)[2]), intercept = unname(coef(line)[1]),
        median_absolute_log_difference = median(abs(x-v)))
    })
    compare <- do.call(rbind, compare)
    write_tsv(compare, file.path(out, 'count_concordance.tsv'))
    status$status[5] <- 'REVIEW'
    status$note[5] <- 'Concordancia calculada; revisar junto com QC/UMI/assignment. Correlacao isolada nao aprova o pipeline.'
    save_pdf(file.path(out, 'counts_ours_vs_vendor.pdf'), function() {
      for (i in seq_len(ncol(ours))) {
        plot(log2(ours[ids,i]+1), log2(vc[ids,i]+1), pch=16, cex=.25, col='#00000030',
             xlab='log2(contagem independente + 1)', ylab='log2(contagem vendor + 1)', main=colnames(ours)[i])
        abline(0,1,col='red')
      }
    })
    report <- c(report, 'Concordancia calculada sobre gene_ids comuns, incluindo contagens zero; consultar cobertura de IDs.')
  } else {
    report <- c(report, 'Matriz independente ausente: somente baseline tecnico; nenhum PASS de reproducao foi emitido.')
  }
  write_tsv(status, file.path(out, 'benchmark_summary.tsv'))
  writeLines(report, file.path(out, 'benchmark_report.md'))
  sources <- c(vendor_path, mapping_path, file.path(root, 'config/samples.tsv'))
  if (file.exists(our_path)) sources <- c(sources, our_path)
  write_tsv(data.frame(path=sources, md5=unname(tools::md5sum(sources))), file.path(prov, '08_input_checksums.tsv'))
})
