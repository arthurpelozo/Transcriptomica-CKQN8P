# ============================================================
# CKQN8P - ETAPA 4
# Validação do alvo Bclaf1 + concordância da resposta à DOX
# + inspeção do contraste de interação C5
#
# Versão LOCAL - Windows / RStudio
#
# Requer:
# meta
# dge
# results
# BCLAF1_ID
#
# Se o R tiver sido reiniciado, o código tenta restaurar:
#
# step3_edgeR/CKQN8P_step3_state.rds
#
# ============================================================


# ============================================================
# 4.0 DIRETÓRIO DE TRABALHO
# ============================================================

cat("\n========================================\n")
cat("CKQN8P - ETAPA 4\n")
cat("BCLAF1 + DOX RESPONSE + C5\n")
cat("========================================\n")

# ============================================================
# 4.1 CARREGAR edgeR
# ============================================================

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  
  install.packages(
    "BiocManager",
    repos = "https://cloud.r-project.org"
  )
}


if (!requireNamespace("edgeR", quietly = TRUE)) {
  
  BiocManager::install(
    "edgeR",
    ask = FALSE,
    update = FALSE
  )
}


suppressPackageStartupMessages({
  library(edgeR)
})


cat("\n========================================\n")
cat("=== SOFTWARE ===\n")
cat("========================================\n")


cat(
  "R:",
  R.version.string,
  "\n"
)


cat(
  "edgeR:",
  as.character(
    packageVersion("edgeR")
  ),
  "\n"
)


# ============================================================
# 4.2 RESTAURAR ESTADO DA ETAPA 3, SE NECESSÁRIO
# ============================================================

required_objects <- c(
  "meta",
  "dge",
  "results"
)


objects_available <- all(
  vapply(
    required_objects,
    exists,
    logical(1),
    inherits = TRUE
  )
)


if (!objects_available) {
  
  cat(
    "\nObjetos da Etapa 3 não estão na memória.\n"
  )
  
  cat(
    "Tentando restaurar step3_edgeR/CKQN8P_step3_state.rds...\n"
  )
  
  
  state_file <- file.path(
    getwd(),
    "step3_edgeR",
    "CKQN8P_step3_state.rds"
  )
  
  
  if (!file.exists(state_file)) {
    
    stop(
      "Arquivo de estado não encontrado:\n",
      state_file,
      "\n\nExecute a Etapa 3 antes desta etapa."
    )
  }
  
  
  step3_state <- readRDS(
    state_file
  )
  
  
  meta <-
    step3_state$meta
  
  dge <-
    step3_state$dge
  
  results <-
    step3_state$results
  
  
  if (!is.null(step3_state$BCLAF1_ID)) {
    
    BCLAF1_ID <-
      step3_state$BCLAF1_ID
    
  } else {
    
    BCLAF1_ID <-
      "ENSRNOG00000058050"
  }
  
  
  cat(
    "Estado da Etapa 3 restaurado com sucesso.\n"
  )
}


if (!exists("BCLAF1_ID")) {
  
  BCLAF1_ID <-
    "ENSRNOG00000058050"
}


# ============================================================
# 4.3 VALIDAR OBJETOS
# ============================================================

required_contrasts <- c(
  "C1_DOX_in_shCT",
  "C2_shBclaf1_vs_shCT_at_CT",
  "C3_shBclaf1_vs_shCT_at_DOX",
  "C4_DOX_in_shBclaf1",
  "C5_interaction"
)


missing_contrasts <- setdiff(
  required_contrasts,
  names(results)
)


if (length(missing_contrasts) > 0) {
  
  stop(
    "Contrastes ausentes de results: ",
    paste(
      missing_contrasts,
      collapse = ", "
    )
  )
}


stopifnot(
  nrow(meta) == 16,
  ncol(dge) == 16,
  nrow(dge) == 12232
)


cat("\n========================================\n")
cat("=== INPUT VALIDATION ===\n")
cat("========================================\n")


cat(
  "Samples:",
  ncol(dge),
  "\n"
)


cat(
  "Genes:",
  nrow(dge),
  "\n"
)


cat(
  "Contrasts:",
  length(results),
  "\n"
)


cat(
  "BCLAF1 ID:",
  BCLAF1_ID,
  "\n"
)


# ============================================================
# 4.4 OUTPUT DIRECTORY
# ============================================================

outdir_step4 <- file.path(
  getwd(),
  "step4_Bclaf1_DOX_C5"
)


dir.create(
  outdir_step4,
  recursive = TRUE,
  showWarnings = FALSE
)


cat(
  "\nOutputs serão salvos em:\n",
  outdir_step4,
  "\n"
)


# ============================================================
# 4A. VALIDAÇÃO DO ALVO BCLAF1
#
# IMPORTANTE:
#
# O alvo é identificado por:
#
# ENSRNOG00000058050
#
# Na anotação atual:
#
# gene_name = Mtfr2
#
# Não procurar apenas por gene_name == "Bclaf1".
# ============================================================


# ============================================================
# 4.5 LOCALIZAR BCLAF1 PELO gene_id
# ============================================================

idx_bclaf1 <- which(
  dge$genes$gene_id ==
    BCLAF1_ID
)


cat("\n========================================\n")
cat("=== BCLAF1 TARGET VALIDATION ===\n")
cat("========================================\n")


cat(
  "Gene ID procurado:",
  BCLAF1_ID,
  "\n"
)


cat(
  "Genes encontrados:",
  length(
    idx_bclaf1
  ),
  "\n"
)


if (length(idx_bclaf1) != 1) {
  
  stop(
    "Esperava encontrar exatamente uma linha para Bclaf1. ",
    "Encontradas: ",
    length(idx_bclaf1)
  )
}


cat("\n=== ANOTAÇÃO DO ALVO ===\n")


print(
  dge$genes[
    idx_bclaf1,
    ,
    drop = FALSE
  ]
)


# ============================================================
# 4.6 COUNTS E CPM POR AMOSTRA
# ============================================================

bclaf1_counts <- as.numeric(
  dge$counts[
    idx_bclaf1,
  ]
)


bclaf1_cpm <- as.numeric(
  cpm(
    dge,
    normalized.lib.sizes = TRUE
  )[
    idx_bclaf1,
  ]
)


bclaf1_logcpm <- as.numeric(
  cpm(
    dge,
    log = TRUE,
    prior.count = 2,
    normalized.lib.sizes = TRUE
  )[
    idx_bclaf1,
  ]
)


bclaf1_sample_table <- data.frame(
  
  sample_id =
    meta$sample_id,
  
  group =
    meta$group,
  
  construct =
    meta$construct,
  
  dox =
    meta$dox,
  
  mycoplasma =
    meta$mycoplasma,
  
  Bclaf1_raw_count =
    bclaf1_counts,
  
  Bclaf1_CPM =
    bclaf1_cpm,
  
  Bclaf1_logCPM =
    bclaf1_logcpm,
  
  stringsAsFactors = FALSE
)


cat("\n========================================\n")
cat("=== BCLAF1 POR AMOSTRA ===\n")
cat("========================================\n")


print(
  bclaf1_sample_table,
  row.names = FALSE
)


# ============================================================
# 4.7 MÉDIAS E SD POR GRUPO
# ============================================================

bclaf1_group_mean <- aggregate(
  
  cbind(
    Bclaf1_raw_count,
    Bclaf1_CPM,
    Bclaf1_logCPM
  ) ~ group,
  
  data =
    bclaf1_sample_table,
  
  FUN =
    mean
)


bclaf1_group_sd <- aggregate(
  
  Bclaf1_CPM ~ group,
  
  data =
    bclaf1_sample_table,
  
  FUN =
    sd
)


names(
  bclaf1_group_sd
)[2] <- "Bclaf1_CPM_SD"


bclaf1_group_summary <- merge(
  
  bclaf1_group_mean,
  
  bclaf1_group_sd,
  
  by = "group",
  
  sort = FALSE
)


# restaurar ordem experimental explícita

group_order <- c(
  "shCT_CT",
  "shCT_DOX",
  "shBclaf1_CT",
  "shBclaf1_DOX"
)


bclaf1_group_summary$group <- factor(
  bclaf1_group_summary$group,
  levels = group_order
)


bclaf1_group_summary <- bclaf1_group_summary[
  order(
    bclaf1_group_summary$group
  ),
  ,
  drop = FALSE
]


rownames(
  bclaf1_group_summary
) <- NULL


cat("\n========================================\n")
cat("=== MÉDIA DE BCLAF1 POR GRUPO ===\n")
cat("========================================\n")


print(
  bclaf1_group_summary,
  row.names = FALSE
)


# ============================================================
# 4.8 REDUÇÃO APARENTE DO ALVO
# ============================================================

get_group_mean_cpm <- function(
    group_name
) {
  
  x <- bclaf1_group_summary$Bclaf1_CPM[
    as.character(
      bclaf1_group_summary$group
    ) == group_name
  ]
  
  
  if (length(x) != 1) {
    
    stop(
      "Grupo não encontrado exatamente uma vez: ",
      group_name
    )
  }
  
  
  x
}


shCT_CT_mean <- get_group_mean_cpm(
  "shCT_CT"
)


shCT_DOX_mean <- get_group_mean_cpm(
  "shCT_DOX"
)


shBclaf1_CT_mean <- get_group_mean_cpm(
  "shBclaf1_CT"
)


shBclaf1_DOX_mean <- get_group_mean_cpm(
  "shBclaf1_DOX"
)


ratio_CT <- (
  shBclaf1_CT_mean /
    shCT_CT_mean
)


ratio_DOX <- (
  shBclaf1_DOX_mean /
    shCT_DOX_mean
)


reduction_CT <- (
  100 *
    (
      1 -
        ratio_CT
    )
)


reduction_DOX <- (
  100 *
    (
      1 -
        ratio_DOX
    )
)


cat("\n========================================\n")
cat("=== REDUÇÃO APARENTE DE BCLAF1 ===\n")
cat("========================================\n")


cat(
  "CT: shBclaf1 / shCT =",
  round(
    ratio_CT,
    4
  ),
  "\n"
)


cat(
  "CT: redução relativa =",
  round(
    reduction_CT,
    2
  ),
  "%\n"
)


cat(
  "DOX: shBclaf1 / shCT =",
  round(
    ratio_DOX,
    4
  ),
  "\n"
)


cat(
  "DOX: redução relativa =",
  round(
    reduction_DOX,
    2
  ),
  "%\n"
)


# ============================================================
# 4.9 BCLAF1 NOS CINCO CONTRASTES
# ============================================================

bclaf1_contrast_list <- list()


cat("\n========================================\n")
cat("=== BCLAF1 NOS CINCO CONTRASTES ===\n")
cat("========================================\n")


for (
  nm in required_contrasts
) {
  
  tab <- results[[
    nm
  ]]$table
  
  
  hit <- tab[
    tab$gene_id ==
      BCLAF1_ID,
    c(
      "gene_id",
      "gene_name",
      "gene_biotype",
      "logFC",
      "logCPM",
      "F",
      "PValue",
      "FDR"
    ),
    drop = FALSE
  ]
  
  
  if (nrow(hit) != 1) {
    
    stop(
      "Bclaf1 não encontrado exatamente uma vez em ",
      nm
    )
  }
  
  
  hit$contrast <- nm
  
  
  hit <- hit[
    ,
    c(
      "contrast",
      "gene_id",
      "gene_name",
      "gene_biotype",
      "logFC",
      "logCPM",
      "F",
      "PValue",
      "FDR"
    ),
    drop = FALSE
  ]
  
  
  bclaf1_contrast_list[[
    nm
  ]] <- hit
  
  
  cat(
    "\n",
    nm,
    "\n",
    sep = ""
  )
  
  
  print(
    hit,
    row.names = FALSE
  )
}


bclaf1_contrasts <- do.call(
  rbind,
  bclaf1_contrast_list
)


rownames(
  bclaf1_contrasts
) <- NULL


# ============================================================
# 4.10 IDENTIDADE MATEMÁTICA DO C5 PARA BCLAF1
# ============================================================

bclaf1_C1 <- bclaf1_contrasts$logFC[
  bclaf1_contrasts$contrast ==
    "C1_DOX_in_shCT"
]


bclaf1_C2 <- bclaf1_contrasts$logFC[
  bclaf1_contrasts$contrast ==
    "C2_shBclaf1_vs_shCT_at_CT"
]


bclaf1_C3 <- bclaf1_contrasts$logFC[
  bclaf1_contrasts$contrast ==
    "C3_shBclaf1_vs_shCT_at_DOX"
]


bclaf1_C4 <- bclaf1_contrasts$logFC[
  bclaf1_contrasts$contrast ==
    "C4_DOX_in_shBclaf1"
]


bclaf1_C5 <- bclaf1_contrasts$logFC[
  bclaf1_contrasts$contrast ==
    "C5_interaction"
]


bclaf1_C5_from_C4_C1 <- (
  bclaf1_C4 -
    bclaf1_C1
)


bclaf1_C5_from_C3_C2 <- (
  bclaf1_C3 -
    bclaf1_C2
)


cat("\n========================================\n")
cat("=== CHECK DA INTERAÇÃO PARA BCLAF1 ===\n")
cat("========================================\n")


cat(
  "C4 - C1 =",
  bclaf1_C5_from_C4_C1,
  "\n"
)


cat(
  "C3 - C2 =",
  bclaf1_C5_from_C3_C2,
  "\n"
)


cat(
  "C5 direto =",
  bclaf1_C5,
  "\n"
)


cat(
  "Erro C5 - (C4-C1) =",
  bclaf1_C5 -
    bclaf1_C5_from_C4_C1,
  "\n"
)


cat(
  "Erro C5 - (C3-C2) =",
  bclaf1_C5 -
    bclaf1_C5_from_C3_C2,
  "\n"
)


# ============================================================
# 4.11 PLOT DE EXPRESSÃO DE BCLAF1
# ============================================================

png(
  file.path(
    outdir_step4,
    "Bclaf1_expression_CPM_by_group.png"
  ),
  width = 1800,
  height = 1600,
  res = 200
)


boxplot(
  
  Bclaf1_CPM ~ group,
  
  data =
    bclaf1_sample_table,
  
  ylab =
    "Bclaf1 normalized CPM",
  
  xlab =
    "",
  
  main =
    "Bclaf1 / ENSRNOG00000058050",
  
  las = 2,
  
  outline = FALSE
)


stripchart(
  
  Bclaf1_CPM ~ group,
  
  data =
    bclaf1_sample_table,
  
  method =
    "jitter",
  
  vertical =
    TRUE,
  
  add =
    TRUE,
  
  pch =
    19,
  
  cex =
    1.1
)


dev.off()


# ============================================================
# 4B. CONCORDÂNCIA DA RESPOSTA À DOX
#
# C1 = DOX em shCT
# C4 = DOX em shBclaf1
# ============================================================


# ============================================================
# 4.12 EXTRAIR C1, C4 E C5
# ============================================================

c1 <- results[[
  "C1_DOX_in_shCT"
]]$table


c4 <- results[[
  "C4_DOX_in_shBclaf1"
]]$table


c5 <- results[[
  "C5_interaction"
]]$table


# ============================================================
# 4.13 MERGE C1 VS C4
# ============================================================

dox_compare <- merge(
  
  c1[
    ,
    c(
      "gene_id",
      "gene_name",
      "logFC",
      "FDR"
    ),
    drop = FALSE
  ],
  
  c4[
    ,
    c(
      "gene_id",
      "logFC",
      "FDR"
    ),
    drop = FALSE
  ],
  
  by =
    "gene_id",
  
  suffixes =
    c(
      "_shCT",
      "_shBclaf1"
    )
)


cat("\n========================================\n")
cat("=== DOX RESPONSE CONCORDANCE ===\n")
cat("========================================\n")


# ============================================================
# 4.14 CORRELAÇÃO DE logFC
# ============================================================

pearson_dox <- cor(
  
  dox_compare$logFC_shCT,
  
  dox_compare$logFC_shBclaf1,
  
  method = "pearson"
)


spearman_dox <- cor(
  
  dox_compare$logFC_shCT,
  
  dox_compare$logFC_shBclaf1,
  
  method = "spearman"
)


cat(
  "Pearson logFC C1 vs C4:",
  pearson_dox,
  "\n"
)


cat(
  "Spearman logFC C1 vs C4:",
  spearman_dox,
  "\n"
)


# ============================================================
# 4.15 SIGNIFICÂNCIA EM AMBOS
# ============================================================

sig_C1 <- (
  !is.na(
    dox_compare$FDR_shCT
  ) &
    dox_compare$FDR_shCT < 0.05
)


sig_C4 <- (
  !is.na(
    dox_compare$FDR_shBclaf1
  ) &
    dox_compare$FDR_shBclaf1 < 0.05
)


sig_both <- (
  sig_C1 &
    sig_C4
)


same_direction <- (
  sign(
    dox_compare$logFC_shCT
  ) ==
    sign(
      dox_compare$logFC_shBclaf1
    )
)


n_sig_C1 <- sum(
  sig_C1
)


n_sig_C4 <- sum(
  sig_C4
)


n_sig_both <- sum(
  sig_both
)


n_same <- sum(
  sig_both &
    same_direction
)


n_opposite <- sum(
  sig_both &
    !same_direction
)


cat(
  "Significativos C1:",
  n_sig_C1,
  "\n"
)


cat(
  "Significativos C4:",
  n_sig_C4,
  "\n"
)


cat(
  "Significativos em ambos:",
  n_sig_both,
  "\n"
)


cat(
  "Significativos em ambos e mesma direção:",
  n_same,
  "\n"
)


cat(
  "Significativos em ambos e direção oposta:",
  n_opposite,
  "\n"
)


cat(
  "% mesma direção entre significativos em ambos:",
  round(
    100 *
      n_same /
      n_sig_both,
    2
  ),
  "%\n"
)


cat(
  "% direção oposta entre significativos em ambos:",
  round(
    100 *
      n_opposite /
      n_sig_both,
    2
  ),
  "%\n"
)


cat(
  "% dos C1 significativos também significativos em C4:",
  round(
    100 *
      n_sig_both /
      n_sig_C1,
    2
  ),
  "%\n"
)


cat(
  "% dos C4 significativos também significativos em C1:",
  round(
    100 *
      n_sig_both /
      n_sig_C4,
    2
  ),
  "%\n"
)


# ============================================================
# 4.16 SCATTER C1 VS C4
# ============================================================

png(
  file.path(
    outdir_step4,
    "DOX_response_C1_vs_C4.png"
  ),
  width = 1800,
  height = 1800,
  res = 200
)


plot(
  
  dox_compare$logFC_shCT,
  
  dox_compare$logFC_shBclaf1,
  
  pch = 16,
  
  cex = 0.45,
  
  xlab =
    "DOX effect in shCT (log2FC)",
  
  ylab =
    "DOX effect in shBclaf1 (log2FC)",
  
  main = paste0(
    "DOX response: C1 vs C4\n",
    "Pearson r = ",
    round(
      pearson_dox,
      3
    )
  )
)


abline(
  a = 0,
  b = 1,
  lty = 2
)


abline(
  h = 0,
  lty = 3
)


abline(
  v = 0,
  lty = 3
)


dev.off()


# ============================================================
# 4C. INTERAÇÃO C5
# ============================================================


# ============================================================
# 4.17 RANQUEAR C5 POR FDR
# ============================================================

top_c5 <- c5[
  order(
    c5$FDR,
    -abs(c5$logFC)
  ),
  c(
    "gene_id",
    "gene_name",
    "gene_biotype",
    "logFC",
    "logCPM",
    "F",
    "PValue",
    "FDR"
  ),
  drop = FALSE
]


rownames(
  top_c5
) <- NULL


cat("\n========================================\n")
cat("=== TOP 30 INTERACTION GENES ===\n")
cat("========================================\n")


print(
  head(
    top_c5,
    30
  ),
  row.names = FALSE
)


# ============================================================
# 4.18 RANK DE BCLAF1 NO C5
# ============================================================

bclaf1_rank_C5 <- which(
  top_c5$gene_id ==
    BCLAF1_ID
)


cat("\n========================================\n")
cat("=== BCLAF1 RANK NO C5 ===\n")
cat("========================================\n")


cat(
  "Rank por FDR:",
  bclaf1_rank_C5,
  "de",
  nrow(top_c5),
  "\n"
)


print(
  top_c5[
    top_c5$gene_id ==
      BCLAF1_ID,
    ,
    drop = FALSE
  ],
  row.names = FALSE
)


# ============================================================
# 4.19 RESUMO C5
# ============================================================

sig_c5 <- (
  !is.na(
    c5$FDR
  ) &
    c5$FDR < 0.05
)


sig_c5_fc2 <- (
  sig_c5 &
    abs(
      c5$logFC
    ) >= 1
)


cat("\n========================================\n")
cat("=== C5 SUMMARY ===\n")
cat("========================================\n")


cat(
  "Genes testados:",
  nrow(c5),
  "\n"
)


cat(
  "C5 FDR < 0.05:",
  sum(sig_c5),
  "\n"
)


cat(
  "C5 FDR < 0.05 (%):",
  round(
    100 *
      sum(sig_c5) /
      nrow(c5),
    2
  ),
  "%\n"
)


cat(
  "C5 FDR < 0.05 & |log2FC| >= 1:",
  sum(sig_c5_fc2),
  "\n"
)


cat(
  "% dos C5 significativos com |log2FC| >= 1:",
  round(
    100 *
      sum(sig_c5_fc2) /
      sum(sig_c5),
    2
  ),
  "%\n"
)


# ============================================================
# 4.20 EXPORTAR BCLAF1
# ============================================================

write.csv(
  
  bclaf1_sample_table,
  
  file.path(
    outdir_step4,
    "Bclaf1_expression_by_sample.csv"
  ),
  
  row.names = FALSE
)


write.csv(
  
  bclaf1_group_summary,
  
  file.path(
    outdir_step4,
    "Bclaf1_expression_by_group.csv"
  ),
  
  row.names = FALSE
)


write.csv(
  
  bclaf1_contrasts,
  
  file.path(
    outdir_step4,
    "Bclaf1_five_contrasts.csv"
  ),
  
  row.names = FALSE
)


# ============================================================
# 4.21 EXPORTAR DOX CONCORDANCE
# ============================================================

write.csv(
  
  dox_compare,
  
  file.path(
    outdir_step4,
    "DOX_response_C1_vs_C4.csv"
  ),
  
  row.names = FALSE
)


# ============================================================
# 4.22 EXPORTAR C5
# ============================================================

write.csv(
  
  top_c5,
  
  file.path(
    outdir_step4,
    "C5_interaction_ranked.csv"
  ),
  
  row.names = FALSE
)


# ============================================================
# 4.23 RESUMO NUMÉRICO DA ETAPA
# ============================================================

step4_summary <- data.frame(
  
  metric = c(
    
    "Bclaf1_CPM_shCT_CT",
    "Bclaf1_CPM_shCT_DOX",
    "Bclaf1_CPM_shBclaf1_CT",
    "Bclaf1_CPM_shBclaf1_DOX",
    
    "Bclaf1_reduction_CT_percent",
    "Bclaf1_reduction_DOX_percent",
    
    "Pearson_C1_vs_C4",
    "Spearman_C1_vs_C4",
    
    "sig_both_C1_C4",
    "sig_both_same_direction",
    "sig_both_opposite_direction",
    
    "C5_FDR05",
    "C5_FDR05_FC2",
    
    "Bclaf1_rank_C5"
  ),
  
  value = c(
    
    shCT_CT_mean,
    shCT_DOX_mean,
    shBclaf1_CT_mean,
    shBclaf1_DOX_mean,
    
    reduction_CT,
    reduction_DOX,
    
    pearson_dox,
    spearman_dox,
    
    n_sig_both,
    n_same,
    n_opposite,
    
    sum(sig_c5),
    sum(sig_c5_fc2),
    
    bclaf1_rank_C5
  ),
  
  stringsAsFactors = FALSE
)


write.table(
  
  step4_summary,
  
  file.path(
    outdir_step4,
    "CKQN8P_step4_summary.tsv"
  ),
  
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)


# ============================================================
# 4.24 SALVAR ESTADO DA ETAPA 4
#
# Isso permite continuar para Etapa 5 sem rerodar tudo.
# ============================================================

saveRDS(
  
  list(
    
    meta =
      meta,
    
    dge =
      dge,
    
    results =
      results,
    
    BCLAF1_ID =
      BCLAF1_ID,
    
    bclaf1_sample_table =
      bclaf1_sample_table,
    
    bclaf1_group_summary =
      bclaf1_group_summary,
    
    bclaf1_contrasts =
      bclaf1_contrasts,
    
    dox_compare =
      dox_compare,
    
    top_c5 =
      top_c5,
    
    step4_summary =
      step4_summary,
    
    outdir_step4 =
      outdir_step4
    
  ),
  
  file.path(
    outdir_step4,
    "CKQN8P_step4_state.rds"
  )
)


# ============================================================
# 4.25 SESSION INFO
# ============================================================

writeLines(
  
  capture.output(
    sessionInfo()
  ),
  
  file.path(
    outdir_step4,
    "sessionInfo.txt"
  )
)


# ============================================================
# 4.26 RESUMO FINAL
# ============================================================

cat("\n========================================\n")
cat("=== STEP 4 SUMMARY ===\n")
cat("========================================\n")


cat(
  "Bclaf1 ID:",
  BCLAF1_ID,
  "\n"
)


cat(
  "Bclaf1 annotation:",
  as.character(
    dge$genes$gene_name[
      idx_bclaf1
    ]
  ),
  "\n"
)


cat(
  "Bclaf1 reduction CT:",
  round(
    reduction_CT,
    2
  ),
  "%\n"
)


cat(
  "Bclaf1 reduction DOX:",
  round(
    reduction_DOX,
    2
  ),
  "%\n"
)


cat(
  "Pearson C1 vs C4:",
  pearson_dox,
  "\n"
)


cat(
  "Spearman C1 vs C4:",
  spearman_dox,
  "\n"
)


cat(
  "Significant in C1 & C4:",
  n_sig_both,
  "\n"
)


cat(
  "Same direction:",
  n_same,
  "\n"
)


cat(
  "Opposite direction:",
  n_opposite,
  "\n"
)


cat(
  "Bclaf1 rank in C5:",
  bclaf1_rank_C5,
  "/",
  nrow(top_c5),
  "\n"
)


cat(
  "C5 FDR < 0.05:",
  sum(sig_c5),
  "\n"
)


cat(
  "C5 FDR < 0.05 & |log2FC| >= 1:",
  sum(sig_c5_fc2),
  "\n"
)


cat(
  "Output directory:",
  outdir_step4,
  "\n"
)


cat("\nObjects available for next step:\n")


cat(
  "meta\n",
  "dge\n",
  "results\n",
  "BCLAF1_ID\n",
  "bclaf1_sample_table\n",
  "bclaf1_group_summary\n",
  "bclaf1_contrasts\n",
  "dox_compare\n",
  "top_c5\n",
  "step4_summary\n",
  sep = ""
)