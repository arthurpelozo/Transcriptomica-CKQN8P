#!/usr/bin/env Rscript
# One robust edgeR QL fit; four simple contrasts and one difference of differences.
if (.Platform$OS.type == 'windows') invisible(Sys.setlocale('LC_CTYPE', 'English_United States.utf8'))
script <- sub('^--file=', '', grep('^--file=', commandArgs(), value = TRUE)[1])
root <- normalizePath(file.path(dirname(script), '..'), winslash = '/', mustWork = TRUE)
source(file.path(root, 'scripts/R/common.R'), encoding = 'UTF-8')
run_id <- parse_run_id()

run_stage(root, '10_edger', run_id, function(out, prov) {
  need_packages()
  qcdir <- file.path(root, 'results/09_sample_qc', run_id)
  if (!file.exists(file.path(qcdir, 'STATUS.txt')) || readLines(file.path(qcdir, 'STATUS.txt'))[1] != 'COMPLETE') {
    stop('Execute primeiro 09_sample_qc_edger.R com o mesmo run-id e resolva os erros.')
  }
  obj <- readRDS(file.path(qcdir, 'edger_input.rds'))
  cfg <- obj$cfg
  set.seed(cfg$seed)
  assert_primary_input(root, cfg)
  if (!identical(obj$source, 'independent_fastq') || !identical(obj$input_checksums, config_snapshot(root))) {
    stop('Inputs/metadata mudaram desde o QC. Gere um novo QC com outro run-id.')
  }
  fitted <- fit_edger(obj$y, obj$model$design, cfg)
  tables <- test_contrasts(fitted$fit, obj$model$contrasts, obj$contrast_table, cfg)
  summaries <- list()
  for (name in names(tables)) {
    tab <- tables[[name]]
    write_tsv(tab, file.path(out, paste0(name, '_all_genes.tsv')))
    write_tsv(tab[tab$significant, ], file.path(out, paste0(name, '_FDR05.tsv')))
    for (lfc in cfg$effect_size_subsets) {
      fold <- round(2^lfc, 1)
      write_tsv(tab[tab$significant & abs(tab$logFC) >= lfc, ],
                file.path(out, paste0(name, '_FDR05_FC', fold, '_descriptive.tsv')))
    }
    summaries[[name]] <- data.frame(contrast = name, genes_tested = nrow(tab),
      significant = sum(tab$significant), positive = sum(tab$significant & tab$logFC > 0),
      negative = sum(tab$significant & tab$logFC < 0), contrast_formula = tab$contrast_formula[1])
    save_pdf(file.path(out, paste0(name, '_plots.pdf')), function() {
      cols <- ifelse(tab$significant, ifelse(tab$logFC > 0, '#D55E00', '#0072B2'), 'grey70')
      par(mar = c(5,4,6,1))
      for (kind in c('MD','volcano')) {
        if (kind == 'MD') {
          plot(tab$logCPM, tab$logFC, pch = 16, cex = .35, col = cols,
               xlab = 'Abundancia media (logCPM)', ylab = 'log2 fold change', main = name)
          abline(h = 0, lty = 2)
        } else {
          plot(tab$logFC, -log10(pmax(tab$PValue, .Machine$double.xmin)), pch = 16, cex = .35,
               col = cols, xlab = 'log2 fold change', ylab = '-log10(P nominal)', main = name)
          abline(v = 0, lty = 2)
        }
        mtext(paste('+ :', tab$positive_direction[1]), side = 3, line = 1, cex = .7)
        mtext(paste('- :', tab$negative_direction[1]), side = 3, line = 2, cex = .7)
        legend('topright', c('FDR < 0.05; positivo','FDR < 0.05; negativo','FDR >= 0.05'),
               col = c('#D55E00','#0072B2','grey70'), pch = 16, cex = .6)
      }
      ids <- head(tab$gene_id, 40)
      z <- obj$logcpm[ids, , drop = FALSE]
      z <- z[apply(z, 1, sd) > 0, , drop = FALSE]
      if (nrow(z) >= 2) {
        z <- t(scale(t(z)))
        heatmap(z, Colv = NA, scale = 'none', col = hcl.colors(60, 'Blue-Red 3'),
                ColSideColors = unname(group_colors[as.character(obj$metadata$group)]),
                margins = c(8,10), main = paste('Top 40 por P; z-score visual; inclui nao significativos\n', name))
        mtext(paste('logFC positivo:', tab$positive_direction[1]), side = 1, line = 6, cex = .6)
      }
    }, width = 12, height = 9)
  }
  write_tsv(do.call(rbind, summaries), file.path(out, 'contrast_summary.tsv'))
  # Align by gene_id, never by significance-sorted row position.
  ids <- rownames(obj$y)
  response <- data.frame(gene_id = ids)
  for (i in c(1,4,5)) {
    tab <- tables[[i]][match(ids, tables[[i]]$gene_id), ]
    response[[paste0(names(tables)[i], '_logFC')]] <- tab$logFC
    response[[paste0(names(tables)[i], '_FDR')]] <- tab$FDR
  }
  if (max(abs(response[[6]] - (response[[4]] - response[[2]]))) > 1e-6) stop('Identidade dos logFC de interacao falhou.')
  write_tsv(response, file.path(out, 'dox_response_and_interaction.tsv'))
  save_pdf(file.path(out, 'dispersion_diagnostics.pdf'), function() {
    edgeR::plotBCV(fitted$y)
    edgeR::plotQLDisp(fitted$fit)
  })
  target <- cfg$bclaf1_gene_id
  if (is.null(target) || target == 'TO_CONFIRM') {
    writeLines('Bclaf1: gene_id ainda nao confirmado por GTF/coordenadas/alvo do shRNA. Nao inferido por simbolo.',
               file.path(out, 'bclaf1_target_PENDING.txt'))
  } else if (!(target %in% rownames(obj$y))) {
    writeLines(paste('Gene alvo ausente ou filtrado:', target, '; consultar gene_filter.tsv.'),
               file.path(out, 'bclaf1_target_NOT_TESTED.txt'))
  } else {
    expression <- data.frame(sample_id = obj$metadata$sample_id, group = obj$metadata$group, gene_id = target,
       raw_count = obj$y$counts[target, ], normalized_CPM = edgeR::cpm(obj$y)[target, ], logCPM = obj$logcpm[target, ])
    write_tsv(expression, file.path(out, 'bclaf1_expression_by_sample.tsv'))
    write_tsv(do.call(rbind, lapply(tables, function(tab) tab[tab$gene_id == target, ])),
              file.path(out, 'bclaf1_target_validation.tsv'))
    save_pdf(file.path(out, 'bclaf1_expression_by_group.pdf'), function() {
      stripchart(logCPM ~ group, data = expression, method = 'jitter', vertical = TRUE, pch = 19,
                  col = group_colors, main = target, ylab = 'TMM logCPM', xlab = '')
    })
  }
  saveRDS(list(fit = fitted$fit, y = fitted$y, design = obj$model$design, contrasts = obj$model$contrasts,
               cfg = cfg, input_checksums = obj$input_checksums), file.path(out, 'edger_fit.rds'))
  writeLines(c('# Expressao diferencial: quatro contrastes e interacao', '',
    'Um ajuste edgeR quasi-likelihood robusto; cinco testes de 1 grau de liberdade.',
    'FDR BH calculado separadamente em cada contraste; criterio primario FDR < 0.05.',
    'As tabelas all_genes incluem todos os genes testados (nao os removidos por filtragem).',
    'Os subconjuntos de magnitude sao descritivos e nao substituem os testes principais.',
    'Interacao positiva significa efeito de DOX mais positivo/menos negativo em shBclaf1.',
    'Interacao nao significativa nao demonstra equivalencia ou resposta preservada.',
    'Significancia em um background e ausencia no outro nao comprovam interacao.',
    'DOX e identidade/validacao do alvo precisam estar documentados antes de conclusoes mecanisticas.'),
    file.path(out, 'differential_expression_report.md'))
})
