# ============================================================
# CKQN8P - ETAPA 3
# Expressão diferencial final com edgeR QL
# Versão LOCAL - Windows / RStudio
#
# Objetivos:
#
# 1. Recuperar objetos da Etapa 1/2.
# 2. Remover ERCC.
# 3. Manter apenas genes endógenos de rato.
# 4. Aplicar filterByExpr novamente.
# 5. Normalizar com TMM.
# 6. Ajustar edgeR quasi-likelihood robusto.
# 7. Testar os cinco contrastes.
# 8. Exportar resultados completos.
# 9. Salvar estado do R para etapas posteriores.
#
# IMPORTANTE:
#
# shCT = M. hyorhinis detectado
# shBclaf1 = Mycoplasma não detectado
#
# Mycoplasma NÃO entra no design:
# está perfeitamente confundido com constructo.
#
# sequencing_batch NÃO entra no design:
# todas as amostras auditadas pertencem a:
# LH01042 / run182 / flowcell23N2CCLT3 / lane4
#
# O modelo final é:
#
# ~ 0 + group
#
# ============================================================

# ============================================================
# 3.1 INSTALAR / CARREGAR PACOTES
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


if (!requireNamespace("limma", quietly = TRUE)) {
  
  BiocManager::install(
    "limma",
    ask = FALSE,
    update = FALSE
  )
}


suppressPackageStartupMessages({
  
  library(edgeR)
  library(limma)
  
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
  "limma:",
  as.character(
    packageVersion("limma")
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
# 3.2 RECUPERAR OBJETOS DAS ETAPAS ANTERIORES
#
# Se a sessão ainda estiver aberta:
# usa meta / expr / counts já existentes.
#
# Se o R foi reiniciado:
# carrega automaticamente o state salvo pela Etapa 2.
# ============================================================

objects_available <- all(
  vapply(
    c(
      "meta",
      "expr",
      "counts"
    ),
    exists,
    logical(1),
    inherits = TRUE
  )
)


if (!objects_available) {
  
  cat(
    "\nObjetos da Etapa 1/2 não estão na memória.\n"
  )
  
  cat(
    "Tentando restaurar step2_QC/CKQN8P_step2_state.rds...\n"
  )
  
  
  state_file <- file.path(
    getwd(),
    "step2_QC",
    "CKQN8P_step2_state.rds"
  )
  
  
  if (!file.exists(state_file)) {
    
    stop(
      "Não foi possível encontrar:\n",
      state_file,
      "\n\nExecute novamente as Etapas 1 e 2."
    )
  }
  
  
  step2_state <- readRDS(
    state_file
  )
  
  
  meta <-
    step2_state$meta
  
  expr <-
    step2_state$expr
  
  counts <-
    step2_state$counts
  
  
  if (!is.null(step2_state$BCLAF1_ID)) {
    
    BCLAF1_ID <-
      step2_state$BCLAF1_ID
    
  } else {
    
    BCLAF1_ID <-
      "ENSRNOG00000058050"
  }
  
  
  cat(
    "Estado da Etapa 2 restaurado com sucesso.\n"
  )
}


if (!exists("BCLAF1_ID")) {
  
  BCLAF1_ID <-
    "ENSRNOG00000058050"
}


# ============================================================
# 3.3 VALIDAR INPUTS
# ============================================================

stopifnot(
  nrow(meta) == 16,
  ncol(counts) == 16,
  nrow(counts) == 43452,
  nrow(expr) == 43452
)


if (!identical(
  colnames(counts),
  as.character(meta$sample_id)
)) {
  
  stop(
    "A ordem das amostras em counts e meta não é idêntica."
  )
}


if (!identical(
  rownames(counts),
  as.character(expr$gene_id)
)) {
  
  stop(
    "A ordem dos gene_ids entre counts e expr não é idêntica."
  )
}


cat("\n========================================\n")
cat("=== INPUT VALIDATION ===\n")
cat("========================================\n")


cat(
  "Samples:",
  ncol(counts),
  "\n"
)


cat(
  "Expression rows:",
  nrow(counts),
  "\n"
)


cat(
  "Sample order OK:",
  identical(
    colnames(counts),
    as.character(meta$sample_id)
  ),
  "\n"
)


cat(
  "Gene order OK:",
  identical(
    rownames(counts),
    as.character(expr$gene_id)
  ),
  "\n"
)


# ============================================================
# 3.4 GARANTIR METADATA FINAL
# ============================================================

expected_groups <- c(
  "shCT_CT",
  "shCT_DOX",
  "shBclaf1_CT",
  "shBclaf1_DOX"
)


meta$group <- factor(
  as.character(meta$group),
  levels = expected_groups
)


if (!"mycoplasma" %in% names(meta)) {
  
  meta$mycoplasma <- ifelse(
    meta$construct == "shCT",
    "M_hyorhinis_detected",
    "not_detected"
  )
}


if (!"sequencing_batch" %in% names(meta)) {
  
  meta$sequencing_batch <-
    "LH01042_run182_23N2CCLT3_lane4"
}


cat("\n========================================\n")
cat("=== FINAL METADATA ===\n")
cat("========================================\n")


print(
  meta[
    ,
    c(
      "sample_id",
      "group",
      "construct",
      "dox",
      "replicate",
      "mycoplasma",
      "sequencing_batch"
    )
  ],
  row.names = FALSE
)


# ============================================================
# 3.5 DIRETÓRIO DE OUTPUT
# ============================================================

outdir <- file.path(
  getwd(),
  "step3_edgeR"
)


dir.create(
  outdir,
  recursive = TRUE,
  showWarnings = FALSE
)


cat(
  "\nOutputs serão salvos em:\n",
  outdir,
  "\n"
)


# ============================================================
# 3.6 IDENTIFICAR GENES DE RATO E ERCC
# ============================================================

is_rat <- grepl(
  "^ENSRNOG",
  expr$gene_id
)


is_ercc <- grepl(
  "^ERCC",
  expr$gene_id,
  ignore.case = TRUE
)


cat("\n========================================\n")
cat("=== RAT / ERCC SPLIT ===\n")
cat("========================================\n")


cat(
  "Total elements:",
  nrow(expr),
  "\n"
)


cat(
  "Rat ENSRNOG:",
  sum(is_rat),
  "\n"
)


cat(
  "ERCC:",
  sum(is_ercc),
  "\n"
)


cat(
  "Other:",
  sum(
    !is_rat &
      !is_ercc
  ),
  "\n"
)


# Esperado:
#
# Total = 43452
# Rat   = 43360
# ERCC  = 92
# Other = 0


if (sum(is_rat) != 43360) {
  
  warning(
    "Esperávamos 43.360 genes de rato. Encontrados: ",
    sum(is_rat)
  )
}


if (sum(is_ercc) != 92) {
  
  warning(
    "Esperávamos 92 ERCC. Encontrados: ",
    sum(is_ercc)
  )
}


# ============================================================
# 3.7 CONSTRUIR MATRIZ RAT-ONLY
# ============================================================

rat_gene_ids <- as.character(
  expr$gene_id[
    is_rat
  ]
)


rat_idx_counts <- match(
  rat_gene_ids,
  rownames(counts)
)


if (anyNA(rat_idx_counts)) {
  
  stop(
    "Alguns genes de rato não foram encontrados na matriz counts."
  )
}


rat_counts <- counts[
  rat_idx_counts,
  ,
  drop = FALSE
]


rat_genes <- expr[
  is_rat,
  c(
    "gene_id",
    "gene_name",
    "gene_biotype"
  ),
  drop = FALSE
]


rownames(rat_counts) <-
  rat_genes$gene_id


stopifnot(
  identical(
    rownames(rat_counts),
    as.character(rat_genes$gene_id)
  )
)


cat("\n========================================\n")
cat("=== RAT-ONLY MATRIX ===\n")
cat("========================================\n")


cat(
  "Genes:",
  nrow(rat_counts),
  "\n"
)


cat(
  "Samples:",
  ncol(rat_counts),
  "\n"
)


cat(
  "NA values:",
  sum(
    is.na(rat_counts)
  ),
  "\n"
)


cat(
  "Negative values:",
  sum(
    rat_counts < 0,
    na.rm = TRUE
  ),
  "\n"
)


# ============================================================
# 3.8 DESIGN FINAL
#
# ~0 + group
# ============================================================

design <- model.matrix(
  ~ 0 + group,
  data = meta
)


colnames(design) <-
  levels(meta$group)


rownames(design) <-
  meta$sample_id


cat("\n========================================\n")
cat("=== FINAL DESIGN ===\n")
cat("========================================\n")


print(
  design
)


cat(
  "\nDesign rank:",
  qr(design)$rank,
  "of",
  ncol(design),
  "\n"
)


if (
  qr(design)$rank !=
  ncol(design)
) {
  
  stop(
    "Design matrix não possui posto completo."
  )
}


# ============================================================
# 3.9 DGEList RAT-ONLY
# ============================================================

dge_unfiltered <- DGEList(
  counts = rat_counts,
  genes = rat_genes,
  group = meta$group
)


cat("\n========================================\n")
cat("=== RAT DGEList BEFORE FILTER ===\n")
cat("========================================\n")


cat(
  "Genes:",
  nrow(dge_unfiltered),
  "\n"
)


cat(
  "Samples:",
  ncol(dge_unfiltered),
  "\n"
)


# ============================================================
# 3.10 filterByExpr FINAL
# ============================================================

keep <- filterByExpr(
  dge_unfiltered,
  design = design
)


cat("\n========================================\n")
cat("=== FINAL filterByExpr ===\n")
cat("========================================\n")


cat(
  "Before:",
  nrow(dge_unfiltered),
  "\n"
)


cat(
  "Kept:",
  sum(keep),
  "\n"
)


cat(
  "Removed:",
  sum(!keep),
  "\n"
)


# Esperado:
#
# Before  = 43360
# Kept    = 12232
# Removed = 31128


if (sum(keep) != 12232) {
  
  warning(
    "Na análise validada anteriormente foram mantidos 12.232 genes. ",
    "Nesta execução foram mantidos ",
    sum(keep),
    "."
  )
}


# ============================================================
# 3.11 SUBSET FINAL
# ============================================================

dge <- dge_unfiltered[
  keep,
  ,
  keep.lib.sizes = FALSE
]


cat(
  "\nGenes no modelo final:",
  nrow(dge),
  "\n"
)


# ============================================================
# 3.12 NORMALIZAÇÃO TMM FINAL
# ============================================================

dge <- calcNormFactors(
  dge,
  method = "TMM"
)


tmm_final <- data.frame(
  
  sample_id =
    meta$sample_id,
  
  group =
    meta$group,
  
  lib_size =
    dge$samples$lib.size,
  
  norm_factor =
    dge$samples$norm.factors,
  
  effective_lib_size =
    dge$samples$lib.size *
    dge$samples$norm.factors,
  
  stringsAsFactors = FALSE
)


cat("\n========================================\n")
cat("=== FINAL TMM NORMALIZATION ===\n")
cat("========================================\n")


print(
  tmm_final,
  row.names = FALSE
)


cat(
  "\nGeometric mean TMM factors:",
  exp(
    mean(
      log(
        dge$samples$norm.factors
      )
    )
  ),
  "\n"
)


# Valores de referência da execução anterior:
#
# CKQN8P_1   1.4065254
# CKQN8P_2   1.4068513
# CKQN8P_3   1.2903631
# CKQN8P_4   1.3240684
#
# CKQN8P_5   0.6799299
# CKQN8P_6   0.6831178
# CKQN8P_7   0.6999691
# CKQN8P_8   0.6916631
#
# CKQN8P_9   1.4118729
# CKQN8P_10  1.4149911
# CKQN8P_11  1.2862719
# CKQN8P_12  1.3831346
#
# CKQN8P_13  0.7661606
# CKQN8P_14  0.7715161
# CKQN8P_15  0.7899487
# CKQN8P_16  0.7925714


# ============================================================
# 3.13 CHECAR BCLAF1 NO UNIVERSO FINAL
# ============================================================

idx_bclaf1_final <- which(
  dge$genes$gene_id ==
    BCLAF1_ID
)


cat("\n========================================\n")
cat("=== BCLAF1 FINAL UNIVERSE CHECK ===\n")
cat("========================================\n")


cat(
  "BCLAF1 ID:",
  BCLAF1_ID,
  "\n"
)


cat(
  "Matches:",
  length(
    idx_bclaf1_final
  ),
  "\n"
)


if (length(idx_bclaf1_final) == 1) {
  
  print(
    dge$genes[
      idx_bclaf1_final,
      ,
      drop = FALSE
    ]
  )
  
} else {
  
  stop(
    "Bclaf1 não foi encontrado exatamente uma vez no universo final."
  )
}


# ============================================================
# 3.14 AJUSTE QUASI-LIKELIHOOD FINAL
#
# edgeR v4:
#
# legacy = FALSE
#
# Não usamos estimateDisp() separadamente aqui porque estamos
# reproduzindo o workflow edgeR v4 já validado anteriormente.
# ============================================================

cat("\n========================================\n")
cat("=== FITTING edgeR QL MODEL ===\n")
cat("========================================\n")


fit <- glmQLFit(
  dge,
  design = design,
  robust = TRUE,
  legacy = FALSE
)


cat(
  "Model fit complete.\n"
)


if (
  !is.null(
    fit$average.ql.dispersion
  )
) {
  
  cat(
    "Average QL dispersion:",
    fit$average.ql.dispersion,
    "\n"
  )
}


if (
  !is.null(
    fit$df.prior
  )
) {
  
  cat("\nQL prior df summary:\n")
  
  print(
    summary(
      fit$df.prior
    )
  )
}


if (
  !is.null(
    fit$s2.post
  )
) {
  
  cat("\nPosterior QL dispersion summary:\n")
  
  print(
    summary(
      fit$s2.post
    )
  )
}


# ============================================================
# 3.15 DEFINIR OS CINCO CONTRASTES
# ============================================================

contrast_matrix <- limma::makeContrasts(
  
  C1_DOX_in_shCT =
    shCT_DOX -
    shCT_CT,
  
  
  C2_shBclaf1_vs_shCT_at_CT =
    shBclaf1_CT -
    shCT_CT,
  
  
  C3_shBclaf1_vs_shCT_at_DOX =
    shBclaf1_DOX -
    shCT_DOX,
  
  
  C4_DOX_in_shBclaf1 =
    shBclaf1_DOX -
    shBclaf1_CT,
  
  
  C5_interaction =
    (
      shBclaf1_DOX -
        shBclaf1_CT
    ) -
    (
      shCT_DOX -
        shCT_CT
    ),
  
  levels = design
)


cat("\n========================================\n")
cat("=== CONTRAST MATRIX ===\n")
cat("========================================\n")


print(
  contrast_matrix
)


# ============================================================
# 3.16 EXPLICAR CONVENÇÃO DOS SINAIS
# ============================================================

cat("\n========================================\n")
cat("=== CONTRAST SIGN CONVENTIONS ===\n")
cat("========================================\n")


cat(
  "\nC1:\n",
  "logFC > 0 = maior após DOX em shCT\n",
  "logFC < 0 = menor após DOX em shCT\n",
  sep = ""
)


cat(
  "\nC2:\n",
  "logFC > 0 = maior em shBclaf1_CT\n",
  "logFC < 0 = maior em shCT_CT\n",
  sep = ""
)


cat(
  "\nC3:\n",
  "logFC > 0 = maior em shBclaf1_DOX\n",
  "logFC < 0 = maior em shCT_DOX\n",
  sep = ""
)


cat(
  "\nC4:\n",
  "logFC > 0 = maior após DOX em shBclaf1\n",
  "logFC < 0 = menor após DOX em shBclaf1\n",
  sep = ""
)


cat(
  "\nC5:\n",
  "logFC > 0 = efeito de DOX mais positivo / menos negativo em shBclaf1\n",
  "logFC < 0 = efeito de DOX mais negativo / menos positivo em shBclaf1\n",
  sep = ""
)


# ============================================================
# 3.17 EXECUTAR OS CINCO QL F-TESTS
# ============================================================

results <- list()


for (
  nm in colnames(
    contrast_matrix
  )
) {
  
  cat(
    "\nTesting:",
    nm,
    "\n"
  )
  
  
  qlf <- glmQLFTest(
    fit,
    contrast =
      contrast_matrix[
        ,
        nm
      ]
  )
  
  
  tab <- topTags(
    qlf,
    n = Inf,
    sort.by = "none"
  )$table
  
  
  # ----------------------------------------------------------
  # Auditorias
  # ----------------------------------------------------------
  
  if (
    nrow(tab) !=
    nrow(dge)
  ) {
    
    stop(
      "Número inesperado de genes em ",
      nm
    )
  }
  
  
  if (
    anyDuplicated(
      tab$gene_id
    )
  ) {
    
    stop(
      "gene_id duplicado em ",
      nm
    )
  }
  
  
  results[[
    nm
  ]] <- list(
    test = qlf,
    table = tab
  )
}


# ============================================================
# 3.18 AUDITAR RESULTADOS
# ============================================================

cat("\n========================================\n")
cat("=== RESULT TABLE AUDIT ===\n")
cat("========================================\n")


for (
  nm in names(results)
) {
  
  tab <- results[[
    nm
  ]]$table
  
  
  cat(
    nm,
    "\n"
  )
  
  
  cat(
    "  genes:",
    nrow(tab),
    "\n"
  )
  
  
  cat(
    "  unique IDs:",
    length(
      unique(
        tab$gene_id
      )
    ),
    "\n"
  )
  
  
  cat(
    "  missing logFC:",
    sum(
      is.na(
        tab$logFC
      )
    ),
    "\n"
  )
  
  
  cat(
    "  missing PValue:",
    sum(
      is.na(
        tab$PValue
      )
    ),
    "\n"
  )
  
  
  cat(
    "  missing FDR:",
    sum(
      is.na(
        tab$FDR
      )
    ),
    "\n\n"
  )
}


# ============================================================
# 3.19 RESUMO DOS CONTRASTES
#
# Inferência principal:
# FDR < 0.05
#
# Threshold adicional apenas descritivo:
# FDR < 0.05 & |log2FC| >= 1
# ============================================================

summarize_contrast <- function(
    contrast_name
) {
  
  tab <- results[[
    contrast_name
  ]]$table
  
  
  sig <- (
    !is.na(tab$FDR) &
      tab$FDR < 0.05
  )
  
  
  sig_fc2 <- (
    sig &
      abs(
        tab$logFC
      ) >= 1
  )
  
  
  data.frame(
    
    contrast =
      contrast_name,
    
    tested =
      nrow(tab),
    
    FDR05 =
      sum(sig),
    
    FDR05_positive =
      sum(
        sig &
          tab$logFC > 0
      ),
    
    FDR05_negative =
      sum(
        sig &
          tab$logFC < 0
      ),
    
    FDR05_FC2 =
      sum(
        sig_fc2
      ),
    
    FDR05_FC2_positive =
      sum(
        sig_fc2 &
          tab$logFC > 0
      ),
    
    FDR05_FC2_negative =
      sum(
        sig_fc2 &
          tab$logFC < 0
      ),
    
    stringsAsFactors = FALSE
  )
}


contrast_summary <- do.call(
  
  rbind,
  
  lapply(
    names(results),
    summarize_contrast
  )
)


rownames(
  contrast_summary
) <- NULL


cat("\n========================================\n")
cat("=== CONTRAST SUMMARY ===\n")
cat("========================================\n")


print(
  contrast_summary,
  row.names = FALSE
)


# ============================================================
# 3.20 RESULTADOS DE REFERÊNCIA DA EXECUÇÃO VALIDADA
#
# Isso NÃO altera a análise.
#
# Serve apenas para conferir reprodutibilidade.
# Pequenas diferenças podem ocorrer entre versões do edgeR.
# ============================================================

reference_summary <- data.frame(
  
  contrast = c(
    "C1_DOX_in_shCT",
    "C2_shBclaf1_vs_shCT_at_CT",
    "C3_shBclaf1_vs_shCT_at_DOX",
    "C4_DOX_in_shBclaf1",
    "C5_interaction"
  ),
  
  previous_FDR05 = c(
    10387,
    6965,
    6957,
    10217,
    3493
  ),
  
  previous_FDR05_FC2 = c(
    6797,
    1746,
    2661,
    5983,
    853
  ),
  
  stringsAsFactors = FALSE
)


reference_comparison <- merge(
  contrast_summary,
  reference_summary,
  by = "contrast",
  sort = FALSE
)


reference_comparison$delta_FDR05 <-
  reference_comparison$FDR05 -
  reference_comparison$previous_FDR05


reference_comparison$delta_FDR05_FC2 <-
  reference_comparison$FDR05_FC2 -
  reference_comparison$previous_FDR05_FC2


cat("\n========================================\n")
cat("=== PREVIOUS RUN COMPARISON ===\n")
cat("========================================\n")


print(
  reference_comparison[
    ,
    c(
      "contrast",
      "FDR05",
      "previous_FDR05",
      "delta_FDR05",
      "FDR05_FC2",
      "previous_FDR05_FC2",
      "delta_FDR05_FC2"
    )
  ],
  row.names = FALSE
)


# ============================================================
# 3.21 SANITY CHECK ALGÉBRICO DO C5
#
# Para cada gene:
#
# C5 = C4 - C1
#
# e também:
#
# C5 = C3 - C2
#
# Isso deve fechar até erro numérico.
# ============================================================

c1_tab <- results[[
  "C1_DOX_in_shCT"
]]$table


c2_tab <- results[[
  "C2_shBclaf1_vs_shCT_at_CT"
]]$table


c3_tab <- results[[
  "C3_shBclaf1_vs_shCT_at_DOX"
]]$table


c4_tab <- results[[
  "C4_DOX_in_shBclaf1"
]]$table


c5_tab <- results[[
  "C5_interaction"
]]$table


contrast_logfc_check <- Reduce(
  
  function(x, y) {
    
    merge(
      x,
      y,
      by = "gene_id"
    )
  },
  
  list(
    
    data.frame(
      gene_id = c1_tab$gene_id,
      C1 = c1_tab$logFC
    ),
    
    data.frame(
      gene_id = c2_tab$gene_id,
      C2 = c2_tab$logFC
    ),
    
    data.frame(
      gene_id = c3_tab$gene_id,
      C3 = c3_tab$logFC
    ),
    
    data.frame(
      gene_id = c4_tab$gene_id,
      C4 = c4_tab$logFC
    ),
    
    data.frame(
      gene_id = c5_tab$gene_id,
      C5 = c5_tab$logFC
    )
  )
)


contrast_logfc_check$error_C5_vs_C4_minus_C1 <-
  contrast_logfc_check$C5 -
  (
    contrast_logfc_check$C4 -
      contrast_logfc_check$C1
  )


contrast_logfc_check$error_C5_vs_C3_minus_C2 <-
  contrast_logfc_check$C5 -
  (
    contrast_logfc_check$C3 -
      contrast_logfc_check$C2
  )


max_error_1 <- max(
  abs(
    contrast_logfc_check$error_C5_vs_C4_minus_C1
  )
)


max_error_2 <- max(
  abs(
    contrast_logfc_check$error_C5_vs_C3_minus_C2
  )
)


cat("\n========================================\n")
cat("=== INTERACTION ALGEBRA CHECK ===\n")
cat("========================================\n")


cat(
  "max |C5 - (C4-C1)| =",
  max_error_1,
  "\n"
)


cat(
  "max |C5 - (C3-C2)| =",
  max_error_2,
  "\n"
)


# ============================================================
# 3.22 BCLAF1 QUICK CHECK
# ============================================================

cat("\n========================================\n")
cat("=== BCLAF1 QUICK CHECK ===\n")
cat("========================================\n")


bclaf1_step3 <- do.call(
  
  rbind,
  
  lapply(
    names(results),
    function(nm) {
      
      tab <- results[[
        nm
      ]]$table
      
      
      hit <- tab[
        tab$gene_id ==
          BCLAF1_ID,
        c(
          "gene_id",
          "gene_name",
          "logFC",
          "logCPM",
          "F",
          "PValue",
          "FDR"
        ),
        drop = FALSE
      ]
      
      
      if (nrow(hit) == 0) {
        
        return(NULL)
      }
      
      
      data.frame(
        contrast = nm,
        hit,
        row.names = NULL,
        check.names = FALSE
      )
    }
  )
)


print(
  bclaf1_step3,
  row.names = FALSE
)


# Valores de referência anteriores aproximadamente:
#
# C1  +0.3200
# C2  -1.7278
# C3  -4.2372
# C4  -2.1893
# C5  -2.5094


# ============================================================
# 3.23 EXPORTAR RESULTADO COMPLETO DE CADA CONTRASTE
# ============================================================

for (
  nm in names(results)
) {
  
  write.csv(
    
    results[[
      nm
    ]]$table,
    
    file.path(
      outdir,
      paste0(
        nm,
        "_edgeR_full.csv"
      )
    ),
    
    row.names = FALSE
  )
}


# ============================================================
# 3.24 EXPORTAR RESUMO
# ============================================================

write.table(
  
  contrast_summary,
  
  file.path(
    outdir,
    "CKQN8P_edgeR_contrast_summary.tsv"
  ),
  
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)


write.csv(
  
  reference_comparison,
  
  file.path(
    outdir,
    "CKQN8P_edgeR_previous_run_comparison.csv"
  ),
  
  row.names = FALSE
)


# ============================================================
# 3.25 EXPORTAR METADATA FINAL
# ============================================================

write.table(
  
  meta,
  
  file.path(
    outdir,
    "CKQN8P_analysis_metadata.tsv"
  ),
  
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)


# ============================================================
# 3.26 EXPORTAR TMM FINAL
# ============================================================

write.csv(
  
  tmm_final,
  
  file.path(
    outdir,
    "CKQN8P_final_TMM_factors.csv"
  ),
  
  row.names = FALSE
)


# ============================================================
# 3.27 EXPORTAR MATRIZ DE DESIGN
# ============================================================

write.csv(
  
  data.frame(
    sample_id = rownames(design),
    design,
    check.names = FALSE
  ),
  
  file.path(
    outdir,
    "CKQN8P_design_matrix.csv"
  ),
  
  row.names = FALSE
)


# ============================================================
# 3.28 EXPORTAR MATRIZ DE CONTRASTES
# ============================================================

write.csv(
  
  data.frame(
    coefficient = rownames(
      contrast_matrix
    ),
    contrast_matrix,
    check.names = FALSE
  ),
  
  file.path(
    outdir,
    "CKQN8P_contrast_matrix.csv"
  ),
  
  row.names = FALSE
)


# ============================================================
# 3.29 EXPORTAR BCLAF1 QUICK CHECK
# ============================================================

write.csv(
  
  bclaf1_step3,
  
  file.path(
    outdir,
    "Bclaf1_edgeR_quick_check.csv"
  ),
  
  row.names = FALSE
)


# ============================================================
# 3.30 EXPORTAR CHECK ALGÉBRICO
# ============================================================

write.csv(
  
  contrast_logfc_check,
  
  file.path(
    outdir,
    "CKQN8P_interaction_algebra_check.csv"
  ),
  
  row.names = FALSE
)


# ============================================================
# 3.31 SALVAR OBJETOS R
#
# Isso evita ter de rerodar edgeR se o RStudio for reiniciado.
# ============================================================

saveRDS(
  
  dge,
  
  file.path(
    outdir,
    "CKQN8P_final_DGEList.rds"
  )
)


saveRDS(
  
  fit,
  
  file.path(
    outdir,
    "CKQN8P_edgeR_QL_fit.rds"
  )
)


saveRDS(
  
  results,
  
  file.path(
    outdir,
    "CKQN8P_edgeR_results.rds"
  )
)


saveRDS(
  
  contrast_matrix,
  
  file.path(
    outdir,
    "CKQN8P_contrast_matrix.rds"
  )
)


saveRDS(
  
  list(
    
    meta = meta,
    
    dge = dge,
    
    design = design,
    
    fit = fit,
    
    contrast_matrix =
      contrast_matrix,
    
    results = results,
    
    contrast_summary =
      contrast_summary,
    
    BCLAF1_ID =
      BCLAF1_ID,
    
    outdir =
      outdir
    
  ),
  
  file.path(
    outdir,
    "CKQN8P_step3_state.rds"
  )
)


# ============================================================
# 3.32 SESSION INFO
# ============================================================

writeLines(
  
  capture.output(
    sessionInfo()
  ),
  
  file.path(
    outdir,
    "sessionInfo.txt"
  )
)


# ============================================================
# 3.33 RESUMO FINAL
# ============================================================

cat("\n========================================\n")
cat("=== STEP 3 SUMMARY ===\n")
cat("========================================\n")


cat(
  "Original elements:",
  nrow(expr),
  "\n"
)


cat(
  "Rat genes before filter:",
  nrow(dge_unfiltered),
  "\n"
)


cat(
  "Rat genes after filter:",
  nrow(dge),
  "\n"
)


cat(
  "Removed by filterByExpr:",
  sum(!keep),
  "\n"
)


cat(
  "Design rank:",
  qr(design)$rank,
  "/",
  ncol(design),
  "\n"
)


if (
  !is.null(
    fit$average.ql.dispersion
  )
) {
  
  cat(
    "Average QL dispersion:",
    fit$average.ql.dispersion,
    "\n"
  )
}


cat(
  "Contrasts tested:",
  length(results),
  "\n"
)


cat(
  "Maximum algebra error C5 vs C4-C1:",
  max_error_1,
  "\n"
)


cat(
  "Maximum algebra error C5 vs C3-C2:",
  max_error_2,
  "\n"
)


cat(
  "Bclaf1 ID:",
  BCLAF1_ID,
  "\n"
)


cat(
  "Output directory:",
  outdir,
  "\n"
)


cat("\nObjects available for next steps:\n")


cat(
  "meta\n",
  "dge\n",
  "design\n",
  "fit\n",
  "contrast_matrix\n",
  "results\n",
  "contrast_summary\n",
  "BCLAF1_ID\n",
  "outdir\n",
  sep = ""
)