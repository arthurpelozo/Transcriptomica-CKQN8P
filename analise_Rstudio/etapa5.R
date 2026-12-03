# ============================================================
# CKQN8P - ETAPA 5
# Validação independente:
# nosso edgeR vs resultados Plasmidsaurus
#
# Objetivos:
#
# 1. Restaurar estado da Etapa 4, se necessário.
# 2. Localizar os 4 CSVs completos da Plasmidsaurus.
# 3. Mapear vendor C1-C4 aos nossos contrastes.
# 4. Comparar log2FC gene a gene.
# 5. Comparar P-values e FDR.
# 6. Quantificar overlap de significância.
# 7. Comparar especificamente Bclaf1/Mtfr2.
# 8. Gerar gráficos e outputs reprodutíveis.
# ============================================================


# ============================================================
# 5.0 DIRETÓRIO DE TRABALHO
# ============================================================

setwd(
  "C:/Users/arthu/Downloads/Biofísica_lab_Transcriptômica/analise_Rstudio"
)


cat("\n========================================\n")
cat("CKQN8P - ETAPA 5\n")
cat("OUR edgeR vs PLASMIDSAURUS\n")
cat("========================================\n")


cat(
  "Working directory:",
  getwd(),
  "\n"
)


# ============================================================
# 5.1 RESTAURAR ESTADO DA ETAPA 4 SE NECESSÁRIO
# ============================================================

required_objects <- c(
  "meta",
  "dge",
  "results",
  "BCLAF1_ID"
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
    "\nObjetos da Etapa 4 não estão na memória.\n"
  )
  
  cat(
    "Tentando restaurar CKQN8P_step4_state.rds...\n"
  )
  
  
  state_file <- file.path(
    getwd(),
    "step4_Bclaf1_DOX_C5",
    "CKQN8P_step4_state.rds"
  )
  
  
  if (!file.exists(state_file)) {
    
    stop(
      "Arquivo de estado da Etapa 4 não encontrado:\n",
      state_file,
      "\n\nExecute novamente a Etapa 4."
    )
  }
  
  
  step4_state <- readRDS(
    state_file
  )
  
  
  meta <-
    step4_state$meta
  
  dge <-
    step4_state$dge
  
  results <-
    step4_state$results
  
  BCLAF1_ID <-
    step4_state$BCLAF1_ID
  
  
  if (!is.null(
    step4_state$bclaf1_sample_table
  )) {
    
    bclaf1_sample_table <-
      step4_state$bclaf1_sample_table
  }
  
  
  if (!is.null(
    step4_state$bclaf1_group_summary
  )) {
    
    bclaf1_group_summary <-
      step4_state$bclaf1_group_summary
  }
  
  
  if (!is.null(
    step4_state$bclaf1_contrasts
  )) {
    
    bclaf1_contrasts <-
      step4_state$bclaf1_contrasts
  }
  
  
  if (!is.null(
    step4_state$dox_compare
  )) {
    
    dox_compare <-
      step4_state$dox_compare
  }
  
  
  if (!is.null(
    step4_state$top_c5
  )) {
    
    top_c5 <-
      step4_state$top_c5
  }
  
  
  cat(
    "Estado da Etapa 4 restaurado com sucesso.\n"
  )
}


# ============================================================
# 5.2 VALIDAR OBJETOS
# ============================================================

expected_contrasts <- c(
  "C1_DOX_in_shCT",
  "C2_shBclaf1_vs_shCT_at_CT",
  "C3_shBclaf1_vs_shCT_at_DOX",
  "C4_DOX_in_shBclaf1",
  "C5_interaction"
)


missing_contrasts <- setdiff(
  expected_contrasts,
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
  nrow(dge) == 12232
)


cat("\n========================================\n")
cat("=== INPUT VALIDATION ===\n")
cat("========================================\n")


cat(
  "Genes edgeR:",
  nrow(dge),
  "\n"
)


cat(
  "Contrasts available:",
  length(results),
  "\n"
)


cat(
  "BCLAF1 ID:",
  BCLAF1_ID,
  "\n"
)


# ============================================================
# 5.3 OUTPUT DIRECTORY
# ============================================================

outdir_step5 <- file.path(
  getwd(),
  "step5_vendor_validation"
)


dir.create(
  outdir_step5,
  recursive = TRUE,
  showWarnings = FALSE
)


cat(
  "\nOutputs serão salvos em:\n",
  outdir_step5,
  "\n"
)


# ============================================================
# 5.4 INVENTÁRIO DE ARQUIVOS LOCAIS
#
# Procura recursivamente em todo o diretório do projeto.
# ============================================================

all_files <- list.files(
  path = getwd(),
  recursive = TRUE,
  full.names = TRUE
)


all_files <- all_files[
  !file.info(all_files)$isdir
]


cat("\n========================================\n")
cat("=== LOCAL FILE INVENTORY ===\n")
cat("========================================\n")


cat(
  "Files found:",
  length(all_files),
  "\n"
)


# ============================================================
# 5.5 FUNÇÃO PARA LOCALIZAR UM ÚNICO ARQUIVO
# ============================================================

find_one_vendor_file <- function(
    token
) {
  
  hits <- all_files[
    grepl(
      token,
      basename(all_files),
      fixed = TRUE
    )
  ]
  
  
  # evitar arquivos gerados pela própria etapa
  hits <- hits[
    !grepl(
      "ours_vs_vendor",
      basename(hits),
      fixed = TRUE
    )
  ]
  
  
  if (length(hits) == 0) {
    
    stop(
      "\nNão foi encontrado arquivo contendo:\n",
      token,
      "\n\n",
      "Coloque os quatro CSVs da Plasmidsaurus dentro de:\n",
      getwd(),
      "\n",
      "ou em alguma subpasta desse diretório."
    )
  }
  
  
  if (length(hits) > 1) {
    
    stop(
      "\nMais de um arquivo encontrado para:\n",
      token,
      "\n\nMatches:\n",
      paste(
        hits,
        collapse = "\n"
      )
    )
  }
  
  
  hits
}


# ============================================================
# 5.6 DEFINIR OS QUATRO ARQUIVOS VENDOR
# ============================================================

vendor_specs <- data.frame(
  
  contrast = c(
    "C1_DOX_in_shCT",
    "C2_shBclaf1_vs_shCT_at_CT",
    "C3_shBclaf1_vs_shCT_at_DOX",
    "C4_DOX_in_shBclaf1"
  ),
  
  token = c(
    "shCT_CT_vs_shCT_DOX",
    "shCT_CT_vs_shBclaf1_CT",
    "shCT_DOX_vs_shBclaf1_DOX",
    "shBclaf1_CT_vs_shBclaf1_DOX"
  ),
  
  stringsAsFactors = FALSE
)


vendor_specs$file <- vapply(
  vendor_specs$token,
  find_one_vendor_file,
  character(1)
)


cat("\n========================================\n")
cat("=== VENDOR FILES ===\n")
cat("========================================\n")


print(
  vendor_specs[
    ,
    c(
      "contrast",
      "token",
      "file"
    )
  ],
  row.names = FALSE
)


# ============================================================
# 5.7 FUNÇÃO ROBUSTA PARA LER CSV
# ============================================================

read_vendor_file <- function(
    file
) {
  
  x <- read.csv(
    file,
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  
  
  # Se por algum motivo o separador estiver errado
  if (ncol(x) <= 1) {
    
    x <- read.delim(
      file,
      header = TRUE,
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  }
  
  
  x
}


# ============================================================
# 5.8 INSPECIONAR COLUNAS DOS QUATRO CSVs
# ============================================================

vendor_raw <- list()


for (
  i in seq_len(
    nrow(vendor_specs)
  )
) {
  
  nm <- vendor_specs$contrast[i]
  
  vendor_raw[[nm]] <- read_vendor_file(
    vendor_specs$file[i]
  )
  
  
  cat(
    "\n--- ",
    nm,
    " ---\n",
    sep = ""
  )
  
  
  cat(
    "Rows:",
    nrow(
      vendor_raw[[nm]]
    ),
    "\n"
  )
  
  
  cat(
    "Columns:\n"
  )
  
  
  print(
    names(
      vendor_raw[[nm]]
    )
  )
}


# ============================================================
# 5.9 VALIDAR E NORMALIZAR NOMES DAS COLUNAS VENDOR
#
# Esperado dos CSVs Plasmidsaurus:
#
# EnsemblID
# gene_name
# logFC
# logCPM
# F
# PValue
# FDR
#
# ============================================================

normalize_vendor_table <- function(
    vendor,
    contrast_name
) {
  
  # ----------------------------------------------------------
  # Identificador
  # ----------------------------------------------------------
  
  if ("EnsemblID" %in% names(vendor)) {
    
    vendor$gene_id <-
      as.character(
        vendor$EnsemblID
      )
    
  } else if (
    "gene_id" %in% names(vendor)
  ) {
    
    vendor$gene_id <-
      as.character(
        vendor$gene_id
      )
    
  } else {
    
    stop(
      "Não encontrei EnsemblID ou gene_id em ",
      contrast_name
    )
  }
  
  
  required_cols <- c(
    "gene_name",
    "logFC",
    "logCPM",
    "F",
    "PValue",
    "FDR"
  )
  
  
  missing_cols <- setdiff(
    required_cols,
    names(vendor)
  )
  
  
  if (length(missing_cols) > 0) {
    
    stop(
      "Colunas ausentes no vendor ",
      contrast_name,
      ": ",
      paste(
        missing_cols,
        collapse = ", "
      )
    )
  }
  
  
  # ----------------------------------------------------------
  # Converter estatísticas para numeric
  # ----------------------------------------------------------
  
  numeric_cols <- c(
    "logFC",
    "logCPM",
    "F",
    "PValue",
    "FDR"
  )
  
  
  for (cc in numeric_cols) {
    
    vendor[[cc]] <- as.numeric(
      vendor[[cc]]
    )
  }
  
  
  # ----------------------------------------------------------
  # Remover linhas sem ID
  # ----------------------------------------------------------
  
  vendor <- vendor[
    !is.na(vendor$gene_id) &
      vendor$gene_id != "",
    ,
    drop = FALSE
  ]
  
  
  # ----------------------------------------------------------
  # gene_id deve ser único
  # ----------------------------------------------------------
  
  if (
    anyDuplicated(
      vendor$gene_id
    )
  ) {
    
    duplicated_ids <- unique(
      vendor$gene_id[
        duplicated(
          vendor$gene_id
        )
      ]
    )
    
    
    stop(
      "gene_id duplicado no vendor ",
      contrast_name,
      ". Exemplos: ",
      paste(
        head(
          duplicated_ids,
          10
        ),
        collapse = ", "
      )
    )
  }
  
  
  vendor
}


for (
  nm in names(vendor_raw)
) {
  
  vendor_raw[[nm]] <- normalize_vendor_table(
    vendor_raw[[nm]],
    nm
  )
}


# ============================================================
# 5.10 VERIFICAR ORIENTAÇÃO DO logFC VENDOR
#
# Já havíamos observado que o vendor usa:
#
# logFC = Group B - Group A
#
# Os nomes dos arquivos são:
#
# GroupA_vs_GroupB
#
# Portanto:
#
# shCT_CT_vs_shCT_DOX
# = shCT_DOX - shCT_CT
# = nosso C1
#
# etc.
#
# Aqui fazemos sanity check usando Bclaf1.
# ============================================================

cat("\n========================================\n")
cat("=== VENDOR ORIENTATION SANITY CHECK ===\n")
cat("========================================\n")


for (
  nm in names(vendor_raw)
) {
  
  v <- vendor_raw[[nm]]
  
  
  hit <- v[
    v$gene_id ==
      BCLAF1_ID,
    c(
      "gene_id",
      "gene_name",
      "logFC",
      "FDR"
    ),
    drop = FALSE
  ]
  
  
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


# ============================================================
# 5.11 FUNÇÃO PRINCIPAL DE COMPARAÇÃO
# ============================================================

compare_vendor <- function(
    contrast_name,
    vendor
) {
  
  cat("\n========================================\n")
  cat(
    "COMPARANDO:",
    contrast_name,
    "\n"
  )
  cat("========================================\n")
  
  
  # ----------------------------------------------------------
  # Nosso resultado
  # ----------------------------------------------------------
  
  ours <- results[[
    contrast_name
  ]]$table
  
  
  ours2 <- ours[
    ,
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
  
  
  names(ours2) <- c(
    "gene_id",
    "gene_name_ours",
    "logFC_ours",
    "logCPM_ours",
    "F_ours",
    "PValue_ours",
    "FDR_ours"
  )
  
  
  # ----------------------------------------------------------
  # Vendor
  # ----------------------------------------------------------
  
  vendor2 <- vendor[
    ,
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
  
  
  names(vendor2) <- c(
    "gene_id",
    "gene_name_vendor",
    "logFC_vendor",
    "logCPM_vendor",
    "F_vendor",
    "PValue_vendor",
    "FDR_vendor"
  )
  
  
  # ----------------------------------------------------------
  # Merge por gene_id
  # ----------------------------------------------------------
  
  merged <- merge(
    ours2,
    vendor2,
    by = "gene_id"
  )
  
  
  merged <- merged[
    complete.cases(
      merged$logFC_ours,
      merged$logFC_vendor
    ),
    ,
    drop = FALSE
  ]
  
  
  cat(
    "Genes testados por nós:",
    nrow(ours2),
    "\n"
  )
  
  
  cat(
    "Genes no CSV vendor:",
    nrow(vendor2),
    "\n"
  )
  
  
  cat(
    "Genes em comum:",
    nrow(merged),
    "\n"
  )
  
  
  # ==========================================================
  # 5.11A logFC
  # ==========================================================
  
  pearson_logFC <- cor(
    merged$logFC_ours,
    merged$logFC_vendor,
    method = "pearson"
  )
  
  
  spearman_logFC <- cor(
    merged$logFC_ours,
    merged$logFC_vendor,
    method = "spearman"
  )
  
  
  same_direction <- (
    sign(
      merged$logFC_ours
    ) ==
      sign(
        merged$logFC_vendor
      )
  )
  
  
  percent_same_direction <- (
    100 *
      mean(
        same_direction
      )
  )
  
  
  abs_delta_logFC <- abs(
    merged$logFC_ours -
      merged$logFC_vendor
  )
  
  
  median_abs_delta_logFC <- median(
    abs_delta_logFC
  )
  
  
  cat(
    "Pearson logFC:",
    pearson_logFC,
    "\n"
  )
  
  
  cat(
    "Spearman logFC:",
    spearman_logFC,
    "\n"
  )
  
  
  cat(
    "% mesma direção:",
    round(
      percent_same_direction,
      2
    ),
    "%\n"
  )
  
  
  cat(
    "Mediana |delta logFC|:",
    median_abs_delta_logFC,
    "\n"
  )
  
  
  # ==========================================================
  # 5.11B P-values
  # ==========================================================
  
  neglogP_ours <- -log10(
    pmax(
      merged$PValue_ours,
      .Machine$double.xmin
    )
  )
  
  
  neglogP_vendor <- -log10(
    pmax(
      merged$PValue_vendor,
      .Machine$double.xmin
    )
  )
  
  
  pearson_neglogP <- cor(
    neglogP_ours,
    neglogP_vendor,
    method = "pearson"
  )
  
  
  spearman_neglogP <- cor(
    neglogP_ours,
    neglogP_vendor,
    method = "spearman"
  )
  
  
  cat(
    "Pearson -log10(P):",
    pearson_neglogP,
    "\n"
  )
  
  
  cat(
    "Spearman -log10(P):",
    spearman_neglogP,
    "\n"
  )
  
  
  # ==========================================================
  # 5.11C FDR < 0.05
  # ==========================================================
  
  sig_ours <- (
    !is.na(
      merged$FDR_ours
    ) &
      merged$FDR_ours < 0.05
  )
  
  
  sig_vendor <- (
    !is.na(
      merged$FDR_vendor
    ) &
      merged$FDR_vendor < 0.05
  )
  
  
  sig_both <- (
    sig_ours &
      sig_vendor
  )
  
  
  sig_union <- (
    sig_ours |
      sig_vendor
  )
  
  
  jaccard_fdr <- if (
    sum(sig_union) > 0
  ) {
    
    sum(sig_both) /
      sum(sig_union)
    
  } else {
    
    NA_real_
  }
  
  
  same_direction_sig_both <- sum(
    sig_both &
      same_direction
  )
  
  
  opposite_direction_sig_both <- sum(
    sig_both &
      !same_direction
  )
  
  
  cat(
    "\nFDR < 0.05 nosso:",
    sum(sig_ours),
    "\n"
  )
  
  
  cat(
    "FDR < 0.05 vendor:",
    sum(sig_vendor),
    "\n"
  )
  
  
  cat(
    "FDR < 0.05 em ambos:",
    sum(sig_both),
    "\n"
  )
  
  
  cat(
    "Jaccard FDR05:",
    jaccard_fdr,
    "\n"
  )
  
  
  cat(
    "Significativos em ambos + mesma direção:",
    same_direction_sig_both,
    "\n"
  )
  
  
  cat(
    "Significativos em ambos + direção oposta:",
    opposite_direction_sig_both,
    "\n"
  )
  
  
  # ==========================================================
  # 5.11D FDR < 0.05 + |log2FC| >= 1
  #
  # Critério usado apenas para benchmark.
  # ==========================================================
  
  fc2_ours <- (
    sig_ours &
      abs(
        merged$logFC_ours
      ) >= 1
  )
  
  
  fc2_vendor <- (
    sig_vendor &
      abs(
        merged$logFC_vendor
      ) >= 1
  )
  
  
  fc2_both <- (
    fc2_ours &
      fc2_vendor
  )
  
  
  fc2_union <- (
    fc2_ours |
      fc2_vendor
  )
  
  
  jaccard_fc2 <- if (
    sum(fc2_union) > 0
  ) {
    
    sum(fc2_both) /
      sum(fc2_union)
    
  } else {
    
    NA_real_
  }
  
  
  cat(
    "\nFDR05 + |log2FC| >= 1 nosso:",
    sum(fc2_ours),
    "\n"
  )
  
  
  cat(
    "FDR05 + |log2FC| >= 1 vendor:",
    sum(fc2_vendor),
    "\n"
  )
  
  
  cat(
    "FDR05 + |log2FC| >= 1 em ambos:",
    sum(fc2_both),
    "\n"
  )
  
  
  cat(
    "Jaccard FDR05+FC2:",
    jaccard_fc2,
    "\n"
  )
  
  
  # ==========================================================
  # 5.11E BCLAF1
  # ==========================================================
  
  bclaf1_row <- merged[
    merged$gene_id ==
      BCLAF1_ID,
    ,
    drop = FALSE
  ]
  
  
  cat(
    "\n=== BCLAF1 / ",
    contrast_name,
    " ===\n",
    sep = ""
  )
  
  
  if (nrow(bclaf1_row) == 1) {
    
    print(
      bclaf1_row[
        ,
        c(
          "gene_id",
          "gene_name_ours",
          "gene_name_vendor",
          "logFC_ours",
          "logFC_vendor",
          "FDR_ours",
          "FDR_vendor"
        ),
        drop = FALSE
      ],
      row.names = FALSE
    )
    
  } else {
    
    warning(
      "Bclaf1 não encontrado exatamente uma vez em ",
      contrast_name
    )
  }
  
  
  # ==========================================================
  # 5.11F OUTLIERS DE logFC
  # ==========================================================
  
  merged$abs_delta_logFC <-
    abs_delta_logFC
  
  
  merged$sign_concordant <-
    same_direction
  
  
  merged <- merged[
    order(
      -merged$abs_delta_logFC
    ),
    ,
    drop = FALSE
  ]
  
  
  cat(
    "\nTop 10 maiores discrepâncias de logFC:\n"
  )
  
  
  print(
    head(
      merged[
        ,
        c(
          "gene_id",
          "gene_name_ours",
          "gene_name_vendor",
          "logFC_ours",
          "logFC_vendor",
          "abs_delta_logFC",
          "FDR_ours",
          "FDR_vendor"
        ),
        drop = FALSE
      ],
      10
    ),
    row.names = FALSE
  )
  
  
  # ==========================================================
  # 5.11G SCATTER logFC
  # ==========================================================
  
  png(
    file.path(
      outdir_step5,
      paste0(
        contrast_name,
        "_ours_vs_vendor_logFC.png"
      )
    ),
    width = 1800,
    height = 1800,
    res = 200
  )
  
  
  plot(
    merged$logFC_vendor,
    merged$logFC_ours,
    pch = 16,
    cex = 0.4,
    xlab = "Plasmidsaurus log2FC",
    ylab = "Our edgeR log2FC",
    main = paste0(
      contrast_name,
      "\nPearson r = ",
      round(
        pearson_logFC,
        5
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
  
  
  # ==========================================================
  # 5.11H SCATTER -log10(P)
  # ==========================================================
  
  png(
    file.path(
      outdir_step5,
      paste0(
        contrast_name,
        "_ours_vs_vendor_neglog10P.png"
      )
    ),
    width = 1800,
    height = 1800,
    res = 200
  )
  
  
  plot(
    neglogP_vendor,
    neglogP_ours,
    pch = 16,
    cex = 0.4,
    xlab = "Plasmidsaurus -log10(P)",
    ylab = "Our edgeR -log10(P)",
    main = paste0(
      contrast_name,
      "\nSpearman rho = ",
      round(
        spearman_neglogP,
        4
      )
    )
  )
  
  
  abline(
    a = 0,
    b = 1,
    lty = 2
  )
  
  
  dev.off()
  
  
  # ==========================================================
  # 5.11I EXPORT
  # ==========================================================
  
  write.csv(
    merged,
    file.path(
      outdir_step5,
      paste0(
        contrast_name,
        "_ours_vs_vendor_merged.csv"
      )
    ),
    row.names = FALSE
  )
  
  
  summary_row <- data.frame(
    
    contrast =
      contrast_name,
    
    our_tested_genes =
      nrow(ours2),
    
    vendor_tested_genes =
      nrow(vendor2),
    
    overlap_genes =
      nrow(merged),
    
    pearson_logFC =
      pearson_logFC,
    
    spearman_logFC =
      spearman_logFC,
    
    percent_same_direction =
      percent_same_direction,
    
    median_abs_delta_logFC =
      median_abs_delta_logFC,
    
    pearson_neglog10P =
      pearson_neglogP,
    
    spearman_neglog10P =
      spearman_neglogP,
    
    our_FDR05 =
      sum(sig_ours),
    
    vendor_FDR05 =
      sum(sig_vendor),
    
    both_FDR05 =
      sum(sig_both),
    
    jaccard_FDR05 =
      jaccard_fdr,
    
    both_FDR05_same_direction =
      same_direction_sig_both,
    
    both_FDR05_opposite_direction =
      opposite_direction_sig_both,
    
    our_FDR05_FC2 =
      sum(fc2_ours),
    
    vendor_FDR05_FC2 =
      sum(fc2_vendor),
    
    both_FDR05_FC2 =
      sum(fc2_both),
    
    jaccard_FDR05_FC2 =
      jaccard_fc2,
    
    stringsAsFactors = FALSE
  )
  
  
  return(
    list(
      summary =
        summary_row,
      
      merged =
        merged,
      
      bclaf1 =
        bclaf1_row
    )
  )
}


# ============================================================
# 5.12 EXECUTAR OS QUATRO BENCHMARKS
# ============================================================

vendor_comparisons <- list()


for (
  i in seq_len(
    nrow(vendor_specs)
  )
) {
  
  contrast_name <-
    vendor_specs$contrast[i]
  
  
  vendor_comparisons[[
    contrast_name
  ]] <- compare_vendor(
    
    contrast_name =
      contrast_name,
    
    vendor =
      vendor_raw[[
        contrast_name
      ]]
  )
}


# ============================================================
# 5.13 RESUMO FINAL
# ============================================================

vendor_summary <- do.call(
  
  rbind,
  
  lapply(
    vendor_comparisons,
    function(x) {
      
      x$summary
    }
  )
)


rownames(
  vendor_summary
) <- NULL


cat("\n========================================\n")
cat("=== VENDOR VALIDATION SUMMARY ===\n")
cat("========================================\n")


print(
  vendor_summary,
  row.names = FALSE
)


# ============================================================
# 5.14 BCLAF1 NOS QUATRO BENCHMARKS
# ============================================================

bclaf1_vendor_comparison <- do.call(
  
  rbind,
  
  lapply(
    names(
      vendor_comparisons
    ),
    
    function(nm) {
      
      x <- vendor_comparisons[[
        nm
      ]]$bclaf1
      
      
      if (nrow(x) == 0) {
        
        return(NULL)
      }
      
      
      data.frame(
        
        contrast =
          nm,
        
        gene_id =
          x$gene_id,
        
        gene_name_ours =
          x$gene_name_ours,
        
        gene_name_vendor =
          x$gene_name_vendor,
        
        logFC_ours =
          x$logFC_ours,
        
        logFC_vendor =
          x$logFC_vendor,
        
        delta_logFC =
          x$logFC_ours -
          x$logFC_vendor,
        
        FDR_ours =
          x$FDR_ours,
        
        FDR_vendor =
          x$FDR_vendor,
        
        stringsAsFactors = FALSE
      )
    }
  )
)


rownames(
  bclaf1_vendor_comparison
) <- NULL


cat("\n========================================\n")
cat("=== BCLAF1: OURS VS VENDOR ===\n")
cat("========================================\n")


print(
  bclaf1_vendor_comparison,
  row.names = FALSE
)


# ============================================================
# 5.15 REPRODUÇÃO DOS VALORES DA EXECUÇÃO ANTERIOR
#
# Apenas benchmark interno.
# Não influencia os cálculos.
# ============================================================

previous_vendor_summary <- data.frame(
  
  contrast = c(
    "C1_DOX_in_shCT",
    "C2_shBclaf1_vs_shCT_at_CT",
    "C3_shBclaf1_vs_shCT_at_DOX",
    "C4_DOX_in_shBclaf1"
  ),
  
  previous_pearson_logFC = c(
    0.9999938,
    0.9999256,
    0.9998678,
    0.9999976
  ),
  
  previous_spearman_logFC = c(
    0.9999996,
    0.9999983,
    0.9999933,
    0.9999999
  ),
  
  previous_jaccard_FDR05 = c(
    0.9835257,
    0.9239555,
    0.9150618,
    0.9859916
  ),
  
  previous_jaccard_FDR05_FC2 = c(
    0.9751183,
    0.9793439,
    0.9623924,
    0.9970455
  ),
  
  stringsAsFactors = FALSE
)


vendor_reproducibility <- merge(
  vendor_summary,
  previous_vendor_summary,
  by = "contrast",
  sort = FALSE
)


vendor_reproducibility$delta_pearson_logFC <-
  vendor_reproducibility$pearson_logFC -
  vendor_reproducibility$previous_pearson_logFC


vendor_reproducibility$delta_jaccard_FDR05 <-
  vendor_reproducibility$jaccard_FDR05 -
  vendor_reproducibility$previous_jaccard_FDR05


cat("\n========================================\n")
cat("=== PREVIOUS VENDOR VALIDATION COMPARISON ===\n")
cat("========================================\n")


print(
  vendor_reproducibility[
    ,
    c(
      "contrast",
      "pearson_logFC",
      "previous_pearson_logFC",
      "delta_pearson_logFC",
      "jaccard_FDR05",
      "previous_jaccard_FDR05",
      "delta_jaccard_FDR05"
    )
  ],
  row.names = FALSE
)


# ============================================================
# 5.16 EXPORTS
# ============================================================

write.table(
  
  vendor_summary,
  
  file.path(
    outdir_step5,
    "CKQN8P_ours_vs_vendor_summary.tsv"
  ),
  
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)


write.csv(
  
  bclaf1_vendor_comparison,
  
  file.path(
    outdir_step5,
    "Bclaf1_ours_vs_vendor.csv"
  ),
  
  row.names = FALSE
)


write.csv(
  
  vendor_reproducibility,
  
  file.path(
    outdir_step5,
    "CKQN8P_vendor_validation_previous_run_comparison.csv"
  ),
  
  row.names = FALSE
)


# ============================================================
# 5.17 SALVAR ESTADO DA ETAPA 5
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
    
    vendor_specs =
      vendor_specs,
    
    vendor_summary =
      vendor_summary,
    
    vendor_comparisons =
      vendor_comparisons,
    
    bclaf1_vendor_comparison =
      bclaf1_vendor_comparison,
    
    outdir_step5 =
      outdir_step5
    
  ),
  
  file.path(
    outdir_step5,
    "CKQN8P_step5_state.rds"
  )
)


# ============================================================
# 5.18 SESSION INFO
# ============================================================

writeLines(
  
  capture.output(
    sessionInfo()
  ),
  
  file.path(
    outdir_step5,
    "sessionInfo.txt"
  )
)


# ============================================================
# 5.19 FINAL SANITY CHECK
# ============================================================

cat("\n========================================\n")
cat("=== FINAL TECHNICAL VALIDATION CHECK ===\n")
cat("========================================\n")


cat(
  "Minimum Pearson logFC across C1-C4:",
  min(
    vendor_summary$pearson_logFC
  ),
  "\n"
)


cat(
  "Minimum Spearman logFC across C1-C4:",
  min(
    vendor_summary$spearman_logFC
  ),
  "\n"
)


cat(
  "Minimum same-direction percentage:",
  min(
    vendor_summary$percent_same_direction
  ),
  "%\n"
)


cat(
  "Minimum Jaccard FDR05:",
  min(
    vendor_summary$jaccard_FDR05
  ),
  "\n"
)


cat(
  "Minimum Jaccard FDR05+FC2:",
  min(
    vendor_summary$jaccard_FDR05_FC2
  ),
  "\n"
)


# ============================================================
# 5.20 STEP 5 SUMMARY
# ============================================================

cat("\n========================================\n")
cat("=== STEP 5 SUMMARY ===\n")
cat("========================================\n")


cat(
  "Vendor contrasts compared:",
  nrow(vendor_summary),
  "\n"
)


cat(
  "Bclaf1 comparisons:",
  nrow(
    bclaf1_vendor_comparison
  ),
  "\n"
)


cat(
  "Minimum Pearson logFC:",
  min(
    vendor_summary$pearson_logFC
  ),
  "\n"
)


cat(
  "Minimum Spearman logFC:",
  min(
    vendor_summary$spearman_logFC
  ),
  "\n"
)


cat(
  "Minimum Jaccard FDR05:",
  min(
    vendor_summary$jaccard_FDR05
  ),
  "\n"
)


cat(
  "Minimum Jaccard FDR05+FC2:",
  min(
    vendor_summary$jaccard_FDR05_FC2
  ),
  "\n"
)


cat(
  "Output directory:",
  outdir_step5,
  "\n"
)


cat("\nObjects available for next step:\n")


cat(
  "meta\n",
  "dge\n",
  "results\n",
  "BCLAF1_ID\n",
  "vendor_specs\n",
  "vendor_summary\n",
  "vendor_comparisons\n",
  "bclaf1_vendor_comparison\n",
  sep = ""
)