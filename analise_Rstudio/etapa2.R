# ============================================================
# CKQN8P - ETAPA 2
# QC estatístico, TMM, PCA, MDS e correlação
#
# Requer os objetos criados na ETAPA 1:
# meta
# mapping
# expr
# counts
# BCLAF1_ID
# ============================================================


# ============================================================
# 2.0 GARANTIR DIRETÓRIO CORRETO
# ============================================================

setwd(
  "C:/Users/arthu/Downloads/Biofísica_lab_Transcriptômica/analise_Rstudio"
)

cat("\n========================================\n")
cat("CKQN8P - ETAPA 2\n")
cat("QC estatístico / TMM / PCA / MDS\n")
cat("========================================\n")

cat(
  "Working directory:",
  getwd(),
  "\n"
)


# ============================================================
# 2.1 VERIFICAR OBJETOS DA ETAPA 1
# ============================================================

required_objects <- c(
  "meta",
  "mapping",
  "expr",
  "counts"
)

missing_objects <- required_objects[
  !vapply(
    required_objects,
    exists,
    logical(1),
    inherits = TRUE
  )
]

if (length(missing_objects) > 0) {
  
  stop(
    "Objetos da Etapa 1 ausentes: ",
    paste(
      missing_objects,
      collapse = ", "
    ),
    "\nRode a Etapa 1 antes desta etapa."
  )
}


stopifnot(
  nrow(meta) == 16,
  ncol(counts) == 16,
  nrow(counts) == 43452
)


# ============================================================
# 2.2 INSTALAR / CARREGAR edgeR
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

cat(
  "Bioconductor:",
  as.character(
    BiocManager::version()
  ),
  "\n"
)


# ============================================================
# 2.3 DIRETÓRIO DE OUTPUT
# ============================================================

outdir_step2 <- file.path(
  getwd(),
  "step2_QC"
)


dir.create(
  outdir_step2,
  recursive = TRUE,
  showWarnings = FALSE
)


cat(
  "\nOutputs serão salvos em:\n",
  outdir_step2,
  "\n"
)


# ============================================================
# 2.4 ANOTAÇÕES DE PROJETO JÁ CONHECIDAS
#
# Estas informações NÃO vêm dos 3 arquivos da Etapa 1.
# Foram determinadas posteriormente por:
#
# - portal da Plasmidsaurus: Mycoplasma
# - auditoria dos headers FASTQ: sequenciamento
#
# Elas são adicionadas apenas como metadata descritiva.
# NÃO serão usadas como covariáveis nesta etapa.
# ============================================================

meta$mycoplasma <- ifelse(
  meta$construct == "shCT",
  "M_hyorhinis_detected",
  "not_detected"
)


meta$sequencing_batch <-
  "LH01042_run182_23N2CCLT3_lane4"


cat("\n========================================\n")
cat("=== PROJECT ANNOTATIONS ===\n")
cat("========================================\n")


print(
  meta[
    ,
    c(
      "sample_id",
      "group",
      "construct",
      "dox",
      "mycoplasma",
      "sequencing_batch"
    )
  ],
  row.names = FALSE
)


# ============================================================
# 2.5 RECONSTRUIR MAPPING STATS POR AMOSTRA
# ============================================================

# Primeira coluna do CSV contém nomes como:
#
# 1__shCT_CT_rep_1_
# 2__shCT_CT_rep_2_
# ...
#
# O nome da coluna está vazio no arquivo original,
# então usamos mapping[[1]] diretamente.

mapping_label <- as.character(
  mapping[[1]]
)


mapping_sample_number <- sub(
  "__.*$",
  "",
  mapping_label
)


mapping$sample_id <- paste0(
  "CKQN8P_",
  mapping_sample_number
)


# ------------------------------------------------------------
# Counts de mapping
# ------------------------------------------------------------

mapping$uniquely_mapped <- as.numeric(
  mapping[["Uniquely Mapped"]]
)

mapping$multi_mapped <- as.numeric(
  mapping[["Multi-mapped"]]
)

mapping$unmapped <- as.numeric(
  mapping[["Unmapped"]]
)


mapping$total_reads_mapping <- (
  mapping$uniquely_mapped +
    mapping$multi_mapped +
    mapping$unmapped
)


mapping$mapped_reads <- (
  mapping$uniquely_mapped +
    mapping$multi_mapped
)


mapping$mapped_pct <- (
  100 *
    mapping$mapped_reads /
    mapping$total_reads_mapping
)


mapping$unmapped_pct <- (
  100 *
    mapping$unmapped /
    mapping$total_reads_mapping
)


# ============================================================
# 2.6 JUNTAR MAPPING COM METADATA
# ============================================================

mapping_qc <- merge(
  meta,
  mapping[
    ,
    c(
      "sample_id",
      "uniquely_mapped",
      "multi_mapped",
      "unmapped",
      "total_reads_mapping",
      "mapped_reads",
      "mapped_pct",
      "unmapped_pct"
    )
  ],
  by = "sample_id",
  sort = FALSE
)


# restaurar ordem CKQN8P_1 -> CKQN8P_16

mapping_qc <- mapping_qc[
  match(
    meta$sample_id,
    mapping_qc$sample_id
  ),
  ,
  drop = FALSE
]


rownames(
  mapping_qc
) <- NULL


stopifnot(
  identical(
    mapping_qc$sample_id,
    meta$sample_id
  )
)


cat("\n========================================\n")
cat("=== MAPPING BY SAMPLE ===\n")
cat("========================================\n")


print(
  mapping_qc[
    ,
    c(
      "sample_id",
      "group",
      "mapped_pct",
      "unmapped_pct"
    )
  ],
  row.names = FALSE
)


# ============================================================
# 2.7 MAPPING MÉDIO POR GRUPO
# ============================================================

mapping_group_summary <- aggregate(
  cbind(
    mapped_pct,
    unmapped_pct
  ) ~ group,
  data = mapping_qc,
  FUN = mean
)


cat("\n========================================\n")
cat("=== MAPPING BY GROUP ===\n")
cat("========================================\n")


print(
  mapping_group_summary,
  row.names = FALSE
)


# ============================================================
# 2.8 CONSTRUIR DGEList PARA QC
#
# Nesta etapa:
#
# 43.452 elementos
# =
# 43.360 genes de rato
# +
# 92 ERCC
#
# ERCC serão removidos na Etapa 3.
# ============================================================

genes_qc <- expr[
  ,
  c(
    "gene_id",
    "gene_name",
    "gene_biotype"
  ),
  drop = FALSE
]


dge_qc_full <- DGEList(
  counts = counts,
  genes = genes_qc,
  group = meta$group
)


cat("\n========================================\n")
cat("=== DGEList BEFORE FILTER ===\n")
cat("========================================\n")


cat(
  "Genes/elements:",
  nrow(dge_qc_full),
  "\n"
)

cat(
  "Samples:",
  ncol(dge_qc_full),
  "\n"
)


# ============================================================
# 2.9 DESIGN APENAS PARA filterByExpr / QC
# ============================================================

design_qc <- model.matrix(
  ~ 0 + group,
  data = meta
)


colnames(design_qc) <- levels(
  meta$group
)


rownames(design_qc) <- meta$sample_id


cat("\n========================================\n")
cat("=== QC DESIGN ===\n")
cat("========================================\n")


print(
  design_qc
)


cat(
  "\nDesign rank:",
  qr(design_qc)$rank,
  "of",
  ncol(design_qc),
  "\n"
)


# ============================================================
# 2.10 filterByExpr
# ============================================================

keep_qc <- filterByExpr(
  dge_qc_full,
  design = design_qc
)


cat("\n========================================\n")
cat("=== filterByExpr ===\n")
cat("========================================\n")


cat(
  "Before:",
  nrow(dge_qc_full),
  "\n"
)


cat(
  "Kept:",
  sum(keep_qc),
  "\n"
)


cat(
  "Removed:",
  sum(!keep_qc),
  "\n"
)


# Esperado da análise anterior:
#
# Before  = 43452
# Kept    = 12236
# Removed = 31216


if (sum(keep_qc) != 12236) {
  
  warning(
    "Na análise anterior, filterByExpr manteve 12.236 elementos. ",
    "Agora foram mantidos ",
    sum(keep_qc),
    ". Verifique versão do edgeR e objetos de entrada."
  )
}


# ============================================================
# 2.11 SUBSET E RECALCULAR LIBRARY SIZES
# ============================================================

dge_qc <- dge_qc_full[
  keep_qc,
  ,
  keep.lib.sizes = FALSE
]


cat(
  "\nGenes/elements após filtro:",
  nrow(dge_qc),
  "\n"
)


# ============================================================
# 2.12 NORMALIZAÇÃO TMM
# ============================================================

dge_qc <- calcNormFactors(
  dge_qc,
  method = "TMM"
)


tmm_table <- data.frame(
  sample_id = meta$sample_id,
  group = meta$group,
  lib_size = dge_qc$samples$lib.size,
  norm_factor = dge_qc$samples$norm.factors,
  effective_lib_size = (
    dge_qc$samples$lib.size *
      dge_qc$samples$norm.factors
  ),
  stringsAsFactors = FALSE
)


cat("\n========================================\n")
cat("=== TMM NORMALIZATION ===\n")
cat("========================================\n")


print(
  tmm_table,
  row.names = FALSE
)


cat(
  "\nGeometric mean of TMM factors:",
  exp(
    mean(
      log(
        dge_qc$samples$norm.factors
      )
    )
  ),
  "\n"
)


# ============================================================
# 2.13 LOG-CPM NORMALIZADO
# ============================================================

logCPM_qc <- cpm(
  dge_qc,
  log = TRUE,
  prior.count = 2,
  normalized.lib.sizes = TRUE
)


cat("\n========================================\n")
cat("=== NORMALIZED logCPM ===\n")
cat("========================================\n")


cat(
  "Dimensions:",
  nrow(logCPM_qc),
  "genes x",
  ncol(logCPM_qc),
  "samples\n"
)


cat(
  "Any NA:",
  anyNA(logCPM_qc),
  "\n"
)


cat(
  "All finite:",
  all(
    is.finite(logCPM_qc)
  ),
  "\n"
)


# ============================================================
# 2.14 PCA
# ============================================================

pca_qc <- prcomp(
  t(logCPM_qc),
  center = TRUE,
  scale. = FALSE
)


pca_variance <- (
  100 *
    pca_qc$sdev^2 /
    sum(
      pca_qc$sdev^2
    )
)


pca_df <- data.frame(
  sample_id = meta$sample_id,
  group = meta$group,
  construct = meta$construct,
  dox = meta$dox,
  mycoplasma = meta$mycoplasma,
  mapped_pct = mapping_qc$mapped_pct,
  PC1 = pca_qc$x[, 1],
  PC2 = pca_qc$x[, 2],
  stringsAsFactors = FALSE
)


cat("\n========================================\n")
cat("=== PCA ===\n")
cat("========================================\n")


cat(
  "PC1 variance:",
  round(
    pca_variance[1],
    2
  ),
  "%\n"
)


cat(
  "PC2 variance:",
  round(
    pca_variance[2],
    2
  ),
  "%\n"
)


cat(
  "PC1 + PC2:",
  round(
    sum(
      pca_variance[1:2]
    ),
    2
  ),
  "%\n"
)


print(
  pca_df,
  row.names = FALSE
)


# ============================================================
# 2.15 PCA PLOT
# ============================================================

png(
  file.path(
    outdir_step2,
    "PCA_TMM_logCPM.png"
  ),
  width = 2000,
  height = 1700,
  res = 200
)


plot(
  pca_df$PC1,
  pca_df$PC2,
  pch = 19,
  cex = 1.5,
  col = as.integer(
    pca_df$group
  ),
  xlab = paste0(
    "PC1 (",
    round(
      pca_variance[1],
      2
    ),
    "%)"
  ),
  ylab = paste0(
    "PC2 (",
    round(
      pca_variance[2],
      2
    ),
    "%)"
  ),
  main = "CKQN8P - PCA"
)


text(
  pca_df$PC1,
  pca_df$PC2,
  labels = sub(
    "CKQN8P_",
    "",
    pca_df$sample_id
  ),
  pos = 3,
  cex = 0.8
)


legend(
  "topright",
  legend = levels(
    meta$group
  ),
  col = seq_along(
    levels(
      meta$group
    )
  ),
  pch = 19,
  bty = "n"
)


dev.off()


# ============================================================
# 2.16 MDS edgeR
# ============================================================

mds_qc <- plotMDS(
  dge_qc,
  top = 500,
  gene.selection = "common",
  plot = FALSE
)


mds_df <- data.frame(
  sample_id = meta$sample_id,
  group = meta$group,
  construct = meta$construct,
  dox = meta$dox,
  mycoplasma = meta$mycoplasma,
  mapped_pct = mapping_qc$mapped_pct,
  MDS1 = mds_qc$x,
  MDS2 = mds_qc$y,
  stringsAsFactors = FALSE
)


cat("\n========================================\n")
cat("=== MDS ===\n")
cat("========================================\n")


print(
  mds_df,
  row.names = FALSE
)


# ============================================================
# 2.17 MDS PLOT
# ============================================================

png(
  file.path(
    outdir_step2,
    "MDS_edgeR.png"
  ),
  width = 2000,
  height = 1700,
  res = 200
)


plot(
  mds_df$MDS1,
  mds_df$MDS2,
  pch = 19,
  cex = 1.5,
  col = as.integer(
    mds_df$group
  ),
  xlab = "Leading logFC dimension 1",
  ylab = "Leading logFC dimension 2",
  main = "CKQN8P - edgeR MDS"
)


text(
  mds_df$MDS1,
  mds_df$MDS2,
  labels = sub(
    "CKQN8P_",
    "",
    mds_df$sample_id
  ),
  pos = 3,
  cex = 0.8
)


legend(
  "topright",
  legend = levels(
    meta$group
  ),
  col = seq_along(
    levels(
      meta$group
    )
  ),
  pch = 19,
  bty = "n"
)


dev.off()


# ============================================================
# 2.18 CORRELAÇÃO ENTRE AMOSTRAS
# ============================================================

sample_cor <- cor(
  logCPM_qc,
  method = "pearson"
)


cat("\n========================================\n")
cat("=== SAMPLE CORRELATION ===\n")
cat("========================================\n")


print(
  round(
    sample_cor,
    4
  )
)


# ============================================================
# 2.19 CORRELAÇÃO DENTRO DE CADA GRUPO
# ============================================================

within_group_cor <- do.call(
  rbind,
  lapply(
    levels(
      meta$group
    ),
    function(g) {
      
      idx <- which(
        meta$group == g
      )
      
      
      pair_idx <- combn(
        idx,
        2
      )
      
      
      vals <- sample_cor[
        cbind(
          pair_idx[1, ],
          pair_idx[2, ]
        )
      ]
      
      
      data.frame(
        group = g,
        n_pairs = length(vals),
        mean_cor = mean(vals),
        min_cor = min(vals),
        max_cor = max(vals),
        stringsAsFactors = FALSE
      )
    }
  )
)


cat("\n========================================\n")
cat("=== WITHIN-GROUP CORRELATION ===\n")
cat("========================================\n")


print(
  within_group_cor,
  row.names = FALSE
)


# ============================================================
# 2.20 HEATMAP DE CORRELAÇÃO
# ============================================================

png(
  file.path(
    outdir_step2,
    "sample_correlation_heatmap.png"
  ),
  width = 2200,
  height = 2000,
  res = 200
)


heatmap(
  sample_cor,
  Rowv = NA,
  Colv = NA,
  scale = "none",
  margins = c(
    10,
    10
  ),
  main = "CKQN8P - sample correlation"
)


dev.off()


# ============================================================
# 2.21 CORRELAÇÃO DE MAPPING COM PCA
#
# IMPORTANTE:
# O sinal de um PC é matematicamente arbitrário.
# PC2 pode aparecer com sinal invertido em outra execução,
# sem mudar a biologia.
#
# Por isso mostramos:
# correlação com sinal
# e valor absoluto.
# ============================================================

cor_PC1_mapping <- cor(
  pca_df$PC1,
  pca_df$mapped_pct,
  method = "pearson"
)


cor_PC2_mapping <- cor(
  pca_df$PC2,
  pca_df$mapped_pct,
  method = "pearson"
)


cat("\n========================================\n")
cat("=== MAPPING vs PCA ===\n")
cat("========================================\n")


cat(
  "cor(PC1, mapped_pct) =",
  cor_PC1_mapping,
  "\n"
)


cat(
  "cor(PC2, mapped_pct) =",
  cor_PC2_mapping,
  "\n"
)


cat(
  "|cor(PC1, mapped_pct)| =",
  abs(
    cor_PC1_mapping
  ),
  "\n"
)


cat(
  "|cor(PC2, mapped_pct)| =",
  abs(
    cor_PC2_mapping
  ),
  "\n"
)


# ============================================================
# 2.22 CORRELAÇÃO DE MAPPING COM MDS
#
# Assim como PCA, o sinal dos eixos pode inverter.
# ============================================================

cor_MDS1_mapping <- cor(
  mds_df$MDS1,
  mds_df$mapped_pct,
  method = "pearson"
)


cor_MDS2_mapping <- cor(
  mds_df$MDS2,
  mds_df$mapped_pct,
  method = "pearson"
)


cat("\n========================================\n")
cat("=== MAPPING vs MDS ===\n")
cat("========================================\n")


cat(
  "cor(MDS1, mapped_pct) =",
  cor_MDS1_mapping,
  "\n"
)


cat(
  "cor(MDS2, mapped_pct) =",
  cor_MDS2_mapping,
  "\n"
)


cat(
  "|cor(MDS1, mapped_pct)| =",
  abs(
    cor_MDS1_mapping
  ),
  "\n"
)


cat(
  "|cor(MDS2, mapped_pct)| =",
  abs(
    cor_MDS2_mapping
  ),
  "\n"
)


# ============================================================
# 2.23 MAPPING vs PC2 PLOT
# ============================================================

png(
  file.path(
    outdir_step2,
    "mapping_vs_PC2.png"
  ),
  width = 1800,
  height = 1600,
  res = 200
)


plot(
  pca_df$mapped_pct,
  pca_df$PC2,
  pch = 19,
  cex = 1.4,
  col = as.integer(
    pca_df$group
  ),
  xlab = "Mapped reads (%)",
  ylab = "PC2",
  main = paste0(
    "Mapping vs PC2 | r = ",
    round(
      cor_PC2_mapping,
      3
    )
  )
)


text(
  pca_df$mapped_pct,
  pca_df$PC2,
  labels = sub(
    "CKQN8P_",
    "",
    pca_df$sample_id
  ),
  pos = 3,
  cex = 0.8
)


dev.off()


# ============================================================
# 2.24 MAPPING vs MDS2 PLOT
# ============================================================

png(
  file.path(
    outdir_step2,
    "mapping_vs_MDS2.png"
  ),
  width = 1800,
  height = 1600,
  res = 200
)


plot(
  mds_df$mapped_pct,
  mds_df$MDS2,
  pch = 19,
  cex = 1.4,
  col = as.integer(
    mds_df$group
  ),
  xlab = "Mapped reads (%)",
  ylab = "MDS2",
  main = paste0(
    "Mapping vs MDS2 | r = ",
    round(
      cor_MDS2_mapping,
      3
    )
  )
)


text(
  mds_df$mapped_pct,
  mds_df$MDS2,
  labels = sub(
    "CKQN8P_",
    "",
    mds_df$sample_id
  ),
  pos = 3,
  cex = 0.8
)


dev.off()


# ============================================================
# 2.25 RESUMO DO FILTER
# ============================================================

filter_summary <- data.frame(
  stage = c(
    "before_filter",
    "after_filter",
    "removed"
  ),
  n = c(
    nrow(dge_qc_full),
    nrow(dge_qc),
    sum(!keep_qc)
  )
)


# ============================================================
# 2.26 EXPORTAR TABELAS
# ============================================================

write.csv(
  mapping_qc,
  file.path(
    outdir_step2,
    "mapping_QC_by_sample.csv"
  ),
  row.names = FALSE
)


write.csv(
  mapping_group_summary,
  file.path(
    outdir_step2,
    "mapping_QC_by_group.csv"
  ),
  row.names = FALSE
)


write.csv(
  tmm_table,
  file.path(
    outdir_step2,
    "TMM_normalization_factors.csv"
  ),
  row.names = FALSE
)


write.csv(
  pca_df,
  file.path(
    outdir_step2,
    "PCA_coordinates.csv"
  ),
  row.names = FALSE
)


write.csv(
  mds_df,
  file.path(
    outdir_step2,
    "MDS_coordinates.csv"
  ),
  row.names = FALSE
)


write.csv(
  sample_cor,
  file.path(
    outdir_step2,
    "sample_correlation_matrix.csv"
  )
)


write.csv(
  within_group_cor,
  file.path(
    outdir_step2,
    "within_group_correlations.csv"
  ),
  row.names = FALSE
)


write.csv(
  filter_summary,
  file.path(
    outdir_step2,
    "filterByExpr_summary.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 2.27 SALVAR OBJETOS PARA PODER REINICIAR O R
#
# Muito útil agora que estamos trabalhando localmente.
# ============================================================

saveRDS(
  dge_qc,
  file.path(
    outdir_step2,
    "dge_QC_filtered_TMM.rds"
  )
)


saveRDS(
  logCPM_qc,
  file.path(
    outdir_step2,
    "logCPM_QC.rds"
  )
)


saveRDS(
  pca_qc,
  file.path(
    outdir_step2,
    "PCA_QC.rds"
  )
)


saveRDS(
  list(
    meta = meta,
    mapping_qc = mapping_qc,
    expr = expr,
    counts = counts,
    dge_qc = dge_qc,
    logCPM_qc = logCPM_qc,
    pca_df = pca_df,
    mds_df = mds_df,
    sample_cor = sample_cor,
    BCLAF1_ID = BCLAF1_ID
  ),
  file.path(
    outdir_step2,
    "CKQN8P_step2_state.rds"
  )
)


# ============================================================
# 2.28 SESSION INFO
# ============================================================

writeLines(
  capture.output(
    sessionInfo()
  ),
  file.path(
    outdir_step2,
    "sessionInfo.txt"
  )
)


# ============================================================
# 2.29 COMPATIBILIDADE COM CÓDIGOS ANTIGOS
#
# O antigo workflow usava frequentemente "dge".
#
# Criamos esse alias apenas para compatibilidade.
# ATENÇÃO:
# este ainda é o objeto de QC com ERCC.
#
# A ETAPA 3 DEVE RECONSTRUIR dge SOMENTE COM GENES DE RATO.
# ============================================================

dge <- dge_qc


# ============================================================
# 2.30 RESUMO FINAL
# ============================================================

cat("\n========================================\n")
cat("=== STEP 2 SUMMARY ===\n")
cat("========================================\n")


cat(
  "Elements before filter:",
  nrow(dge_qc_full),
  "\n"
)


cat(
  "Elements after filter:",
  nrow(dge_qc),
  "\n"
)


cat(
  "Elements removed:",
  sum(!keep_qc),
  "\n"
)


cat(
  "PC1 variance:",
  round(
    pca_variance[1],
    2
  ),
  "%\n"
)


cat(
  "PC2 variance:",
  round(
    pca_variance[2],
    2
  ),
  "%\n"
)


cat(
  "PC1 + PC2 variance:",
  round(
    sum(
      pca_variance[1:2]
    ),
    2
  ),
  "%\n"
)


cat(
  "Pearson mapping vs PC1:",
  cor_PC1_mapping,
  "\n"
)


cat(
  "Pearson mapping vs PC2:",
  cor_PC2_mapping,
  "\n"
)


cat(
  "Pearson mapping vs MDS1:",
  cor_MDS1_mapping,
  "\n"
)


cat(
  "Pearson mapping vs MDS2:",
  cor_MDS2_mapping,
  "\n"
)


cat(
  "Output directory:",
  outdir_step2,
  "\n"
)


cat("\nObjects available for next step:\n")

cat(
  "meta\n",
  "mapping_qc\n",
  "dge_qc_full\n",
  "dge_qc\n",
  "dge\n",
  "keep_qc\n",
  "design_qc\n",
  "logCPM_qc\n",
  "pca_qc\n",
  "pca_df\n",
  "mds_qc\n",
  "mds_df\n",
  "sample_cor\n",
  sep = ""
)