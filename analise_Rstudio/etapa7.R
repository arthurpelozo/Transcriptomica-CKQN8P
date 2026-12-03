# ============================================================
# CKQN8P - ETAPA 7
# Decomposição Hallmark C1-C5
# + interpretação formal de C5
# + módulo dedicado à comparação C3
#
# C3 = shBclaf1_DOX - shCT_DOX
#
# Esta etapa NÃO roda um novo GSEA.
# Ela interpreta e reorganiza os resultados da Etapa 6.
#
# Se o RStudio tiver sido reiniciado, carrega:
#
# step6_Hallmark_GSEA/CKQN8P_step6_state.rds
#
# ============================================================


# ============================================================
# 7.0 DIRETÓRIO
# ============================================================

setwd(
  "C:/Users/arthu/Downloads/Biofísica_lab_Transcriptômica/analise_Rstudio"
)


cat("\n========================================\n")
cat("CKQN8P - ETAPA 7\n")
cat("HALLMARK DECOMPOSITION + C3 FOCUS\n")
cat("========================================\n")


cat(
  "Working directory:",
  getwd(),
  "\n"
)


# ============================================================
# 7.1 RESTAURAR ESTADO DA ETAPA 6
# ============================================================

required_objects <- c(
  "meta",
  "dge",
  "results",
  "hallmark_results"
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
    "\nObjetos da Etapa 6 não estão na memória.\n"
  )
  
  
  state_file <- file.path(
    getwd(),
    "step6_Hallmark_GSEA",
    "CKQN8P_step6_state.rds"
  )
  
  
  if (!file.exists(state_file)) {
    
    stop(
      "Estado da Etapa 6 não encontrado:\n",
      state_file
    )
  }
  
  
  step6_state <- readRDS(
    state_file
  )
  
  
  meta <-
    step6_state$meta
  
  dge <-
    step6_state$dge
  
  results <-
    step6_state$results
  
  hallmark_results <-
    step6_state$hallmark_results
  
  
  if (!is.null(
    step6_state$BCLAF1_ID
  )) {
    
    BCLAF1_ID <-
      step6_state$BCLAF1_ID
    
  } else {
    
    BCLAF1_ID <-
      "ENSRNOG00000058050"
  }
  
  
  if (!is.null(
    step6_state$hallmark_raw
  )) {
    
    hallmark_raw <-
      step6_state$hallmark_raw
  }
  
  
  cat(
    "Estado da Etapa 6 restaurado com sucesso.\n"
  )
}


# ============================================================
# 7.2 VALIDAR INPUT
# ============================================================

required_contrasts <- c(
  "C1_DOX_in_shCT",
  "C2_shBclaf1_vs_shCT_at_CT",
  "C3_shBclaf1_vs_shCT_at_DOX",
  "C4_DOX_in_shBclaf1",
  "C5_interaction"
)


if (
  !all(
    required_contrasts %in%
    names(hallmark_results)
  )
) {
  
  stop(
    "Nem todos os cinco contrastes estão presentes em hallmark_results."
  )
}


if (
  !all(
    required_contrasts %in%
    names(results)
  )
) {
  
  stop(
    "Nem todos os cinco contrastes estão presentes em results."
  )
}


cat("\n========================================\n")
cat("=== INPUT VALIDATION ===\n")
cat("========================================\n")


cat(
  "Genes edgeR:",
  nrow(dge),
  "\n"
)


cat(
  "Hallmark contrasts:",
  length(
    hallmark_results
  ),
  "\n"
)


cat(
  "Hallmark sets in C5:",
  nrow(
    hallmark_results[[
      "C5_interaction"
    ]]$table
  ),
  "\n"
)


# ============================================================
# 7.3 OUTPUT DIRECTORY
# ============================================================

outdir_step7 <- file.path(
  getwd(),
  "step7_Hallmark_decomposition"
)


dir.create(
  outdir_step7,
  recursive = TRUE,
  showWarnings = FALSE
)


cat(
  "\nOutputs serão salvos em:\n",
  outdir_step7,
  "\n"
)


# ============================================================
# 7.4 FUNÇÃO PARA EXTRAIR NES/FDR
# ============================================================

get_hallmark_cols <- function(
    contrast_name,
    nes_name,
    fdr_name
) {
  
  x <- hallmark_results[[
    contrast_name
  ]]$table
  
  
  x <- x[
    ,
    c(
      "pathway",
      "NES",
      "padj"
    ),
    drop = FALSE
  ]
  
  
  names(x) <- c(
    "pathway",
    nes_name,
    fdr_name
  )
  
  
  x
}


# ============================================================
# 7.5 EXTRAIR OS CINCO CONTRASTES
# ============================================================

h_C1 <- get_hallmark_cols(
  "C1_DOX_in_shCT",
  "NES_C1",
  "FDR_C1"
)


h_C2 <- get_hallmark_cols(
  "C2_shBclaf1_vs_shCT_at_CT",
  "NES_C2",
  "FDR_C2"
)


h_C3 <- get_hallmark_cols(
  "C3_shBclaf1_vs_shCT_at_DOX",
  "NES_C3",
  "FDR_C3"
)


h_C4 <- get_hallmark_cols(
  "C4_DOX_in_shBclaf1",
  "NES_C4",
  "FDR_C4"
)


h_C5 <- get_hallmark_cols(
  "C5_interaction",
  "NES_C5",
  "FDR_C5"
)


# ============================================================
# 7.6 DECOMPOSIÇÃO COMPLETA C1-C5
# ============================================================

hallmark_decomposition <- Reduce(
  
  function(x, y) {
    
    merge(
      x,
      y,
      by = "pathway",
      all = TRUE
    )
  },
  
  list(
    h_C1,
    h_C2,
    h_C3,
    h_C4,
    h_C5
  )
)


# ------------------------------------------------------------
# Nome limpo
# ------------------------------------------------------------

hallmark_decomposition$pathway_label <- sub(
  "^HALLMARK_",
  "",
  hallmark_decomposition$pathway
)


# ============================================================
# 7.7 FLAGS DE SIGNIFICÂNCIA
# ============================================================

hallmark_decomposition$sig_C1 <- (
  !is.na(
    hallmark_decomposition$FDR_C1
  ) &
    hallmark_decomposition$FDR_C1 < 0.05
)


hallmark_decomposition$sig_C2 <- (
  !is.na(
    hallmark_decomposition$FDR_C2
  ) &
    hallmark_decomposition$FDR_C2 < 0.05
)


hallmark_decomposition$sig_C3 <- (
  !is.na(
    hallmark_decomposition$FDR_C3
  ) &
    hallmark_decomposition$FDR_C3 < 0.05
)


hallmark_decomposition$sig_C4 <- (
  !is.na(
    hallmark_decomposition$FDR_C4
  ) &
    hallmark_decomposition$FDR_C4 < 0.05
)


hallmark_decomposition$sig_C5 <- (
  !is.na(
    hallmark_decomposition$FDR_C5
  ) &
    hallmark_decomposition$FDR_C5 < 0.05
)


# ============================================================
# 7.8 DELTA NES DESCRITIVO
#
# IMPORTANTE:
#
# NES_C5 NÃO É matematicamente igual a:
#
# NES_C4 - NES_C1
#
# delta_NES é apenas uma ferramenta descritiva.
# O teste formal da interação continua sendo C5.
# ============================================================

hallmark_decomposition$delta_NES_C4_minus_C1 <- (
  hallmark_decomposition$NES_C4 -
    hallmark_decomposition$NES_C1
)


# ============================================================
# 7.9 CLASSIFICAÇÃO CORRIGIDA DE C5
# ============================================================

classify_C5_pattern <- function(
    NES_C1,
    FDR_C1,
    NES_C4,
    FDR_C4,
    FDR_C5
) {
  
  sig1 <- (
    !is.na(FDR_C1) &&
      FDR_C1 < 0.05
  )
  
  
  sig4 <- (
    !is.na(FDR_C4) &&
      FDR_C4 < 0.05
  )
  
  
  sig5 <- (
    !is.na(FDR_C5) &&
      FDR_C5 < 0.05
  )
  
  
  # ----------------------------------------------------------
  # Sem interação formal
  # ----------------------------------------------------------
  
  if (!sig5) {
    
    return(
      "no_significant_interaction"
    )
  }
  
  
  # ----------------------------------------------------------
  # C5 significativo, mas simple effects não significativos
  # ----------------------------------------------------------
  
  if (
    !sig1 &&
    !sig4
  ) {
    
    return(
      "interaction_only_simple_effects_not_significant"
    )
  }
  
  
  # ----------------------------------------------------------
  # Apenas shCT
  # ----------------------------------------------------------
  
  if (
    sig1 &&
    !sig4
  ) {
    
    return(
      "significant_DOX_response_only_in_shCT"
    )
  }
  
  
  # ----------------------------------------------------------
  # Apenas shBclaf1
  # ----------------------------------------------------------
  
  if (
    !sig1 &&
    sig4
  ) {
    
    return(
      "significant_DOX_response_only_in_shBclaf1"
    )
  }
  
  
  # ----------------------------------------------------------
  # Ambos significativos
  # ----------------------------------------------------------
  
  if (
    NES_C1 > 0 &&
    NES_C4 > 0
  ) {
    
    if (
      abs(NES_C4) >
      abs(NES_C1)
    ) {
      
      return(
        "positive_in_both_stronger_in_shBclaf1"
      )
      
    } else {
      
      return(
        "positive_in_both_weaker_in_shBclaf1"
      )
    }
  }
  
  
  if (
    NES_C1 < 0 &&
    NES_C4 < 0
  ) {
    
    if (
      abs(NES_C4) >
      abs(NES_C1)
    ) {
      
      return(
        "negative_in_both_stronger_in_shBclaf1"
      )
      
    } else {
      
      return(
        "negative_in_both_weaker_in_shBclaf1"
      )
    }
  }
  
  
  # ----------------------------------------------------------
  # Reversal só pode ser chamado quando C1 e C4
  # são AMBOS significativos.
  # ----------------------------------------------------------
  
  if (
    NES_C1 > 0 &&
    NES_C4 < 0
  ) {
    
    return(
      "significant_reversal_C1_positive_C4_negative"
    )
  }
  
  
  if (
    NES_C1 < 0 &&
    NES_C4 > 0
  ) {
    
    return(
      "significant_reversal_C1_negative_C4_positive"
    )
  }
  
  
  "unclassified"
}


hallmark_decomposition$C5_pattern <- mapply(
  
  classify_C5_pattern,
  
  hallmark_decomposition$NES_C1,
  hallmark_decomposition$FDR_C1,
  
  hallmark_decomposition$NES_C4,
  hallmark_decomposition$FDR_C4,
  
  hallmark_decomposition$FDR_C5,
  
  USE.NAMES = FALSE
)


# ============================================================
# 7.10 CLASSIFICAR C2/C3
#
# Isso responde:
#
# o pathway já difere entre backgrounds em CT?
#
# o pathway também difere entre backgrounds sob DOX?
# ============================================================

classify_background <- function(
    FDR_C2,
    FDR_C3
) {
  
  sig2 <- (
    !is.na(FDR_C2) &&
      FDR_C2 < 0.05
  )
  
  
  sig3 <- (
    !is.na(FDR_C3) &&
      FDR_C3 < 0.05
  )
  
  
  if (
    sig2 &&
    sig3
  ) {
    
    return(
      "significant_C2_and_C3"
    )
  }
  
  
  if (
    sig2 &&
    !sig3
  ) {
    
    return(
      "significant_C2_only"
    )
  }
  
  
  if (
    !sig2 &&
    sig3
  ) {
    
    return(
      "significant_C3_only"
    )
  }
  
  
  "not_significant_C2_or_C3"
}


hallmark_decomposition$background_pattern <- mapply(
  
  classify_background,
  
  hallmark_decomposition$FDR_C2,
  hallmark_decomposition$FDR_C3,
  
  USE.NAMES = FALSE
)


# ============================================================
# 7.11 ORDENAR
# ============================================================

hallmark_decomposition <- hallmark_decomposition[
  order(
    hallmark_decomposition$FDR_C5,
    -abs(
      hallmark_decomposition$NES_C5
    ),
    na.last = TRUE
  ),
  ,
  drop = FALSE
]


rownames(
  hallmark_decomposition
) <- NULL


# ============================================================
# 7.12 C5 SIGNIFICATIVOS
# ============================================================

hallmark_C5_sig <- hallmark_decomposition[
  hallmark_decomposition$sig_C5,
  ,
  drop = FALSE
]


cat("\n========================================\n")
cat("=== C5 SIGNIFICANT HALLMARK DECOMPOSITION ===\n")
cat("========================================\n")


print(
  hallmark_C5_sig[
    ,
    c(
      "pathway_label",
      "NES_C1",
      "FDR_C1",
      "NES_C2",
      "FDR_C2",
      "NES_C3",
      "FDR_C3",
      "NES_C4",
      "FDR_C4",
      "NES_C5",
      "FDR_C5",
      "C5_pattern"
    ),
    drop = FALSE
  ],
  row.names = FALSE
)


# ============================================================
# 7.13 CONTAGEM DOS PADRÕES
# ============================================================

C5_pattern_counts <- as.data.frame(
  table(
    hallmark_C5_sig$C5_pattern
  ),
  stringsAsFactors = FALSE
)


names(
  C5_pattern_counts
) <- c(
  "C5_pattern",
  "n_pathways"
)


C5_pattern_counts <- C5_pattern_counts[
  order(
    -C5_pattern_counts$n_pathways
  ),
  ,
  drop = FALSE
]


cat("\n========================================\n")
cat("=== C5 PATTERN COUNTS ===\n")
cat("========================================\n")


print(
  C5_pattern_counts,
  row.names = FALSE
)


# ============================================================
# 7.14 CONTEXTO C2/C3 ENTRE PATHWAYS C5
# ============================================================

cat("\n========================================\n")
cat("=== C2/C3 CONTEXT AMONG C5 PATHWAYS ===\n")
cat("========================================\n")


cat(
  "C5 significant pathways:",
  nrow(
    hallmark_C5_sig
  ),
  "\n"
)


cat(
  "Also significant in C2:",
  sum(
    hallmark_C5_sig$sig_C2
  ),
  "\n"
)


cat(
  "Also significant in C3:",
  sum(
    hallmark_C5_sig$sig_C3
  ),
  "\n"
)


cat(
  "Significant in C1:",
  sum(
    hallmark_C5_sig$sig_C1
  ),
  "\n"
)


cat(
  "Significant in C4:",
  sum(
    hallmark_C5_sig$sig_C4
  ),
  "\n"
)


cat(
  "Significant in both C1 and C4:",
  sum(
    hallmark_C5_sig$sig_C1 &
      hallmark_C5_sig$sig_C4
  ),
  "\n"
)


cat(
  "Neither C1 nor C4 significant:",
  sum(
    !hallmark_C5_sig$sig_C1 &
      !hallmark_C5_sig$sig_C4
  ),
  "\n"
)


# ============================================================
# 7.15 ADICIONAR LEADING EDGE DE C5
# ============================================================

c5_original <- hallmark_results[[
  "C5_interaction"
]]$table


c5_extra_cols <- intersect(
  
  c(
    "pathway",
    "size",
    "leadingEdge_gene_id",
    "leadingEdge_label"
  ),
  
  names(
    c5_original
  )
)


c5_extra <- c5_original[
  ,
  c5_extra_cols,
  drop = FALSE
]


hallmark_C5_interpretation <- merge(
  
  hallmark_C5_sig,
  
  c5_extra,
  
  by = "pathway",
  
  all.x = TRUE,
  
  sort = FALSE
)


hallmark_C5_interpretation <- hallmark_C5_interpretation[
  order(
    hallmark_C5_interpretation$FDR_C5,
    -abs(
      hallmark_C5_interpretation$NES_C5
    )
  ),
  ,
  drop = FALSE
]


# ============================================================
# 7.16 MATRIZ NES 49 x 5
# ============================================================

Hallmark_NES_matrix <- hallmark_decomposition[
  ,
  c(
    "pathway",
    "NES_C1",
    "NES_C2",
    "NES_C3",
    "NES_C4",
    "NES_C5"
  ),
  drop = FALSE
]


cat("\n========================================\n")
cat("=== NES MATRIX ===\n")
cat("========================================\n")


cat(
  "Dimensions:",
  nrow(
    Hallmark_NES_matrix
  ),
  "x",
  ncol(
    Hallmark_NES_matrix
  ) - 1,
  "contrasts\n"
)


# ============================================================
# 7A. C3 - COMPARAÇÃO PEDIDA PELA PESQUISADORA
# ============================================================


# ============================================================
# 7.17 GENE-LEVEL C3
#
# C3 = shBclaf1_DOX - shCT_DOX
#
# logFC > 0:
# maior em shBclaf1_DOX
#
# logFC < 0:
# maior em shCT_DOX
# ============================================================

c3_gene <- results[[
  "C3_shBclaf1_vs_shCT_at_DOX"
]]$table


c3_gene <- c3_gene[
  order(
    c3_gene$FDR,
    -abs(
      c3_gene$logFC
    ),
    na.last = TRUE
  ),
  ,
  drop = FALSE
]


rownames(
  c3_gene
) <- NULL


c3_gene_sig <- c3_gene[
  !is.na(
    c3_gene$FDR
  ) &
    c3_gene$FDR < 0.05,
  ,
  drop = FALSE
]


c3_gene_sig_fc2 <- c3_gene_sig[
  abs(
    c3_gene_sig$logFC
  ) >= 1,
  ,
  drop = FALSE
]


cat("\n========================================\n")
cat("=== C3 GENE-LEVEL SUMMARY ===\n")
cat("========================================\n")


cat(
  "Comparison:\n",
  "shBclaf1_DOX - shCT_DOX\n"
)


cat(
  "Genes tested:",
  nrow(
    c3_gene
  ),
  "\n"
)


cat(
  "FDR < 0.05:",
  nrow(
    c3_gene_sig
  ),
  "\n"
)


cat(
  "Positive:",
  sum(
    c3_gene_sig$logFC > 0
  ),
  "\n"
)


cat(
  "Negative:",
  sum(
    c3_gene_sig$logFC < 0
  ),
  "\n"
)


cat(
  "FDR < 0.05 & |log2FC| >= 1:",
  nrow(
    c3_gene_sig_fc2
  ),
  "\n"
)


cat(
  "Positive FC2:",
  sum(
    c3_gene_sig_fc2$logFC > 0
  ),
  "\n"
)


cat(
  "Negative FC2:",
  sum(
    c3_gene_sig_fc2$logFC < 0
  ),
  "\n"
)


# ============================================================
# 7.18 TOP 30 GENES C3
# ============================================================

cat("\n========================================\n")
cat("=== TOP 30 GENES - C3 ===\n")
cat("========================================\n")


print(
  head(
    c3_gene[
      ,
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
    ],
    30
  ),
  row.names = FALSE
)


# ============================================================
# 7.19 TOP POSITIVE / NEGATIVE C3
# ============================================================

c3_positive <- c3_gene_sig_fc2[
  c3_gene_sig_fc2$logFC > 0,
  ,
  drop = FALSE
]


c3_negative <- c3_gene_sig_fc2[
  c3_gene_sig_fc2$logFC < 0,
  ,
  drop = FALSE
]


c3_positive <- c3_positive[
  order(
    c3_positive$FDR,
    -c3_positive$logFC
  ),
  ,
  drop = FALSE
]


c3_negative <- c3_negative[
  order(
    c3_negative$FDR,
    c3_negative$logFC
  ),
  ,
  drop = FALSE
]


cat("\n========================================\n")
cat("=== TOP 20 C3 HIGHER IN shBclaf1_DOX ===\n")
cat("========================================\n")


print(
  head(
    c3_positive[
      ,
      c(
        "gene_id",
        "gene_name",
        "logFC",
        "FDR"
      ),
      drop = FALSE
    ],
    20
  ),
  row.names = FALSE
)


cat("\n========================================\n")
cat("=== TOP 20 C3 LOWER IN shBclaf1_DOX ===\n")
cat("========================================\n")


print(
  head(
    c3_negative[
      ,
      c(
        "gene_id",
        "gene_name",
        "logFC",
        "FDR"
      ),
      drop = FALSE
    ],
    20
  ),
  row.names = FALSE
)


# ============================================================
# 7.20 C3 HALLMARK
# ============================================================

c3_hallmark <- hallmark_results[[
  "C3_shBclaf1_vs_shCT_at_DOX"
]]$table


c3_hallmark_sig <- c3_hallmark[
  !is.na(
    c3_hallmark$padj
  ) &
    c3_hallmark$padj < 0.05,
  ,
  drop = FALSE
]


c3_hallmark_sig <- c3_hallmark_sig[
  order(
    c3_hallmark_sig$padj,
    -abs(
      c3_hallmark_sig$NES
    )
  ),
  ,
  drop = FALSE
]


cat("\n========================================\n")
cat("=== C3 HALLMARK FDR < 0.05 ===\n")
cat("========================================\n")


print(
  c3_hallmark_sig[
    ,
    c(
      "pathway",
      "size",
      "NES",
      "pval",
      "padj"
    ),
    drop = FALSE
  ],
  row.names = FALSE
)


cat(
  "\nC3 significant Hallmarks:",
  nrow(
    c3_hallmark_sig
  ),
  "\n"
)


cat(
  "C3 positive Hallmarks:",
  sum(
    c3_hallmark_sig$NES > 0
  ),
  "\n"
)


cat(
  "C3 negative Hallmarks:",
  sum(
    c3_hallmark_sig$NES < 0
  ),
  "\n"
)


# ============================================================
# 7.21 C3 VOLCANO
# ============================================================

c3_volcano_y <- -log10(
  pmax(
    c3_gene$FDR,
    .Machine$double.xmin
  )
)


png(
  
  file.path(
    outdir_step7,
    "C3_shBclaf1_DOX_vs_shCT_DOX_volcano.png"
  ),
  
  width = 1800,
  height = 1600,
  res = 200
)


plot(
  
  c3_gene$logFC,
  
  c3_volcano_y,
  
  pch = 16,
  cex = 0.45,
  
  xlab =
    "log2FC: shBclaf1_DOX - shCT_DOX",
  
  ylab =
    "-log10(FDR)",
  
  main =
    "C3: shBclaf1_DOX vs shCT_DOX"
)


abline(
  h = -log10(0.05),
  lty = 2
)


abline(
  v = c(
    -1,
    1
  ),
  lty = 3
)


abline(
  v = 0,
  lty = 2
)


dev.off()


# ============================================================
# 7.22 C3 HALLMARK BARPLOT
# ============================================================

if (
  nrow(
    c3_hallmark_sig
  ) > 0
) {
  
  c3_hallmark_plot <- c3_hallmark_sig[
    order(
      c3_hallmark_sig$NES
    ),
    ,
    drop = FALSE
  ]
  
  
  png(
    
    file.path(
      outdir_step7,
      "C3_Hallmark_significant_NES.png"
    ),
    
    width = 2200,
    height = 1800,
    res = 200
  )
  
  
  par(
    mar = c(
      5,
      18,
      4,
      2
    )
  )
  
  
  barplot(
    
    c3_hallmark_plot$NES,
    
    names.arg = sub(
      "^HALLMARK_",
      "",
      c3_hallmark_plot$pathway
    ),
    
    horiz = TRUE,
    
    las = 1,
    
    xlab = "NES",
    
    main =
      "C3: shBclaf1_DOX vs shCT_DOX"
  )
  
  
  abline(
    v = 0,
    lty = 2
  )
  
  
  dev.off()
}


# ============================================================
# 7.23 QUICK REPORT PARA A PESQUISADORA
# ============================================================

top_c3_hallmarks_text <- paste(
  
  head(
    sub(
      "^HALLMARK_",
      "",
      c3_hallmark_sig$pathway
    ),
    10
  ),
  
  collapse = ", "
)


researcher_report <- c(
  
  "CKQN8P - C3 comparison",
  "",
  "Formal comparison:",
  "shBclaf1_DOX - shCT_DOX",
  "",
  paste0(
    "Genes tested: ",
    nrow(c3_gene)
  ),
  paste0(
    "Genes FDR < 0.05: ",
    nrow(c3_gene_sig)
  ),
  paste0(
    "Higher in shBclaf1_DOX: ",
    sum(
      c3_gene_sig$logFC > 0
    )
  ),
  paste0(
    "Lower in shBclaf1_DOX: ",
    sum(
      c3_gene_sig$logFC < 0
    )
  ),
  paste0(
    "Genes FDR < 0.05 and |log2FC| >= 1: ",
    nrow(c3_gene_sig_fc2)
  ),
  "",
  paste0(
    "Hallmark pathways FDR < 0.05: ",
    nrow(c3_hallmark_sig)
  ),
  paste0(
    "Positive Hallmark NES: ",
    sum(
      c3_hallmark_sig$NES > 0
    )
  ),
  paste0(
    "Negative Hallmark NES: ",
    sum(
      c3_hallmark_sig$NES < 0
    )
  ),
  "",
  paste0(
    "Top Hallmark results: ",
    top_c3_hallmarks_text
  ),
  "",
  "Interpretation of sign:",
  "logFC > 0 = higher expression in shBclaf1_DOX.",
  "logFC < 0 = higher expression in shCT_DOX.",
  "",
  "IMPORTANT LIMITATION:",
  paste0(
    "shCT samples were M. hyorhinis-positive, whereas ",
    "shBclaf1 samples had no detected Mycoplasma. "
  ),
  paste0(
    "Therefore C3 is a valid statistical comparison between ",
    "the two experimental backgrounds under DOX, but cannot ",
    "be uniquely attributed to Bclaf1."
  )
)


writeLines(
  
  researcher_report,
  
  file.path(
    outdir_step7,
    "C3_researcher_quick_summary.txt"
  )
)


# ============================================================
# 7.24 EXPORTAR DECOMPOSIÇÃO HALLMARK
# ============================================================

write.csv(
  
  hallmark_decomposition,
  
  file.path(
    outdir_step7,
    "Hallmark_all_contrasts_decomposition.csv"
  ),
  
  row.names = FALSE
)


write.csv(
  
  hallmark_C5_sig,
  
  file.path(
    outdir_step7,
    "Hallmark_C5_significant_decomposition.csv"
  ),
  
  row.names = FALSE
)


write.csv(
  
  hallmark_C5_interpretation,
  
  file.path(
    outdir_step7,
    "Hallmark_C5_interpretation_table.csv"
  ),
  
  row.names = FALSE
)


write.table(
  
  Hallmark_NES_matrix,
  
  file.path(
    outdir_step7,
    "Hallmark_NES_matrix.tsv"
  ),
  
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)


write.table(
  
  C5_pattern_counts,
  
  file.path(
    outdir_step7,
    "Hallmark_C5_pattern_counts.tsv"
  ),
  
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)


# ============================================================
# 7.25 EXPORTAR C3
# ============================================================

write.csv(
  
  c3_gene,
  
  file.path(
    outdir_step7,
    "C3_shBclaf1_DOX_vs_shCT_DOX_all_genes.csv"
  ),
  
  row.names = FALSE
)


write.csv(
  
  c3_gene_sig,
  
  file.path(
    outdir_step7,
    "C3_shBclaf1_DOX_vs_shCT_DOX_FDR05.csv"
  ),
  
  row.names = FALSE
)


write.csv(
  
  c3_gene_sig_fc2,
  
  file.path(
    outdir_step7,
    "C3_shBclaf1_DOX_vs_shCT_DOX_FDR05_FC2.csv"
  ),
  
  row.names = FALSE
)


write.csv(
  
  head(
    c3_gene,
    50
  ),
  
  file.path(
    outdir_step7,
    "C3_top50_genes.csv"
  ),
  
  row.names = FALSE
)


write.csv(
  
  c3_hallmark_sig,
  
  file.path(
    outdir_step7,
    "C3_Hallmark_FDR05.csv"
  ),
  
  row.names = FALSE
)


# ============================================================
# 7.26 SALVAR ESTADO PARA ETAPA 8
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
    
    hallmark_results =
      hallmark_results,
    
    hallmark_decomposition =
      hallmark_decomposition,
    
    hallmark_C5_sig =
      hallmark_C5_sig,
    
    hallmark_C5_interpretation =
      hallmark_C5_interpretation,
    
    C5_pattern_counts =
      C5_pattern_counts,
    
    Hallmark_NES_matrix =
      Hallmark_NES_matrix,
    
    c3_gene =
      c3_gene,
    
    c3_gene_sig =
      c3_gene_sig,
    
    c3_gene_sig_fc2 =
      c3_gene_sig_fc2,
    
    c3_hallmark =
      c3_hallmark,
    
    c3_hallmark_sig =
      c3_hallmark_sig,
    
    outdir_step7 =
      outdir_step7
    
  ),
  
  file.path(
    outdir_step7,
    "CKQN8P_step7_state.rds"
  )
)


# ============================================================
# 7.27 SESSION INFO
# ============================================================

writeLines(
  
  capture.output(
    sessionInfo()
  ),
  
  file.path(
    outdir_step7,
    "sessionInfo.txt"
  )
)


# ============================================================
# 7.28 FINAL SUMMARY
# ============================================================

cat("\n========================================\n")
cat("=== STEP 7 SUMMARY ===\n")
cat("========================================\n")


cat(
  "Hallmark pathways total:",
  nrow(
    hallmark_decomposition
  ),
  "\n"
)


cat(
  "C5 significant Hallmarks:",
  nrow(
    hallmark_C5_sig
  ),
  "\n"
)


cat(
  "C3 gene-level FDR < 0.05:",
  nrow(
    c3_gene_sig
  ),
  "\n"
)


cat(
  "C3 gene-level FDR < 0.05 & |log2FC| >= 1:",
  nrow(
    c3_gene_sig_fc2
  ),
  "\n"
)


cat(
  "C3 significant Hallmarks:",
  nrow(
    c3_hallmark_sig
  ),
  "\n"
)


cat(
  "Output directory:",
  outdir_step7,
  "\n"
)


cat(
  "Researcher summary:",
  file.path(
    outdir_step7,
    "C3_researcher_quick_summary.txt"
  ),
  "\n"
)