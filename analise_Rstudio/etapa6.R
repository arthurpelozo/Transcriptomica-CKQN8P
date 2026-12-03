# ============================================================
# CKQN8P - ETAPA 6
# Hallmark GSEA nos cinco contrastes
#
# Versão LOCAL - Windows / RStudio
#
# Ranking principal:
#
# sign(logFC) * sqrt(F)
#
# INPUT:
# objetos edgeR já calculados nas etapas anteriores
#
# Se o RStudio tiver sido reiniciado, esta etapa tenta carregar:
#
# step5_vendor_validation/CKQN8P_step5_state.rds
#
# OUTPUT:
# step6_Hallmark_GSEA/
#
# IMPORTANTE:
#
# C1 = DOX em shCT / M. hyorhinis detectado
# C4 = DOX em shBclaf1 / Mycoplasma não detectado
#
# C5 é a diferença formal de resposta à DOX entre backgrounds,
# mas NÃO pode ser atribuído exclusivamente a Bclaf1 devido ao
# confounding perfeito constructo <-> Mycoplasma.
#
# ============================================================


# ============================================================
# 6.0 DIRETÓRIO DE TRABALHO
# ============================================================


cat("\n========================================\n")
cat("CKQN8P - ETAPA 6\n")
cat("HALLMARK GSEA\n")
cat("========================================\n")

# ============================================================
# 6.1 INSTALAR / CARREGAR PACOTES
# ============================================================

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  
  install.packages(
    "BiocManager",
    repos = "https://cloud.r-project.org"
  )
}


# ------------------------------------------------------------
# CRAN
# ------------------------------------------------------------

if (!requireNamespace("msigdbr", quietly = TRUE)) {
  
  install.packages(
    "msigdbr",
    repos = "https://cloud.r-project.org",
    dependencies = TRUE
  )
}


# ------------------------------------------------------------
# Bioconductor
# ------------------------------------------------------------

if (!requireNamespace("fgsea", quietly = TRUE)) {
  
  BiocManager::install(
    "fgsea",
    ask = FALSE,
    update = FALSE
  )
}


suppressPackageStartupMessages({
  
  library(msigdbr)
  library(fgsea)
  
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
  "msigdbr:",
  as.character(
    packageVersion("msigdbr")
  ),
  "\n"
)


cat(
  "fgsea:",
  as.character(
    packageVersion("fgsea")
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
# 6.2 RESTAURAR ESTADO ANTERIOR SE NECESSÁRIO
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
    "\nObjetos necessários não estão na memória.\n"
  )
  
  cat(
    "Tentando restaurar estado da Etapa 5...\n"
  )
  
  
  state_file <- file.path(
    getwd(),
    "step5_vendor_validation",
    "CKQN8P_step5_state.rds"
  )
  
  
  if (!file.exists(state_file)) {
    
    stop(
      "Arquivo de estado não encontrado:\n",
      state_file,
      "\n\nExecute a Etapa 5 antes da Etapa 6."
    )
  }
  
  
  step5_state <- readRDS(
    state_file
  )
  
  
  meta <-
    step5_state$meta
  
  dge <-
    step5_state$dge
  
  results <-
    step5_state$results
  
  BCLAF1_ID <-
    step5_state$BCLAF1_ID
  
  
  cat(
    "Estado da Etapa 5 restaurado com sucesso.\n"
  )
}


# ============================================================
# 6.3 VALIDAR CONTRASTES E UNIVERSO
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
    "Contrastes ausentes: ",
    paste(
      missing_contrasts,
      collapse = ", "
    )
  )
}


if (nrow(dge) != 12232) {
  
  warning(
    "Esperávamos 12.232 genes no universo edgeR. Encontrados: ",
    nrow(dge)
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
  "Contrasts:",
  length(
    required_contrasts
  ),
  "\n"
)


cat(
  "BCLAF1 ID:",
  BCLAF1_ID,
  "\n"
)


# ============================================================
# 6.4 OUTPUT DIRECTORY
# ============================================================

outdir_step6 <- file.path(
  getwd(),
  "step6_Hallmark_GSEA"
)


dir.create(
  outdir_step6,
  recursive = TRUE,
  showWarnings = FALSE
)


cat(
  "\nOutputs serão salvos em:\n",
  outdir_step6,
  "\n"
)


# ============================================================
# 6.5 UNIVERSO DE GENES TESTADOS
# ============================================================

tested_gene_ids <- as.character(
  dge$genes$gene_id
)


if (
  anyDuplicated(
    tested_gene_ids
  )
) {
  
  stop(
    "Existem gene_ids duplicados no universo edgeR."
  )
}


if (
  anyNA(
    tested_gene_ids
  )
) {
  
  stop(
    "Existem gene_ids NA no universo edgeR."
  )
}


cat("\n========================================\n")
cat("=== TESTED GENE UNIVERSE ===\n")
cat("========================================\n")


cat(
  "Tested genes:",
  length(
    tested_gene_ids
  ),
  "\n"
)


# ============================================================
# 6.6 MAPA gene_id -> gene_name
# ============================================================

gene_name_map <- setNames(
  as.character(
    dge$genes$gene_name
  ),
  as.character(
    dge$genes$gene_id
  )
)


ids_to_labels <- function(
    ids
) {
  
  labels <- unname(
    gene_name_map[
      ids
    ]
  )
  
  
  missing_label <- (
    is.na(labels) |
      labels == ""
  )
  
  
  labels[
    missing_label
  ] <- ids[
    missing_label
  ]
  
  
  paste(
    unique(labels),
    collapse = ";"
  )
}


# ============================================================
# 6.7 CARREGAR HALLMARK - MSigDB
#
# Banco original:
# Homo sapiens
#
# Species:
# Rattus norvegicus
#
# O msigdbr realiza o mapeamento para ortólogos de rato.
# ============================================================

cat("\n========================================\n")
cat("=== LOADING HALLMARK ===\n")
cat("========================================\n")


hallmark_raw <- msigdbr::msigdbr(
  
  db_species =
    "HS",
  
  species =
    "Rattus norvegicus",
  
  collection =
    "H"
)


cat(
  "Rows returned:",
  nrow(
    hallmark_raw
  ),
  "\n"
)


# ============================================================
# 6.8 VALIDAR COLUNAS DO msigdbr
# ============================================================

required_msigdbr_cols <- c(
  "gs_name",
  "ensembl_gene"
)


missing_msigdbr_cols <- setdiff(
  required_msigdbr_cols,
  names(
    hallmark_raw
  )
)


if (
  length(
    missing_msigdbr_cols
  ) > 0
) {
  
  stop(
    "Colunas necessárias ausentes no msigdbr: ",
    paste(
      missing_msigdbr_cols,
      collapse = ", "
    )
  )
}


# ============================================================
# 6.9 REGISTRAR VERSÃO DO MSigDB
# ============================================================

if (
  "db_version" %in%
  names(hallmark_raw)
) {
  
  msigdb_version <- unique(
    hallmark_raw$db_version
  )
  
} else {
  
  msigdb_version <- NA_character_
}


cat(
  "MSigDB version:",
  paste(
    msigdb_version,
    collapse = ", "
  ),
  "\n"
)


EXPECTED_MSIGDB_VERSION <-
  "2026.1.Hs"


if (
  !all(
    is.na(
      msigdb_version
    )
  ) &&
  !EXPECTED_MSIGDB_VERSION %in%
  msigdb_version
) {
  
  warning(
    "A execução anterior utilizou MSigDB ",
    EXPECTED_MSIGDB_VERSION,
    ", mas esta instalação retornou: ",
    paste(
      msigdb_version,
      collapse = ", "
    ),
    ". Os resultados podem mudar se a base foi atualizada."
  )
}


# ============================================================
# 6.10 AUDITORIA HALLMARK BRUTO
# ============================================================

n_hallmark_raw <- length(
  unique(
    hallmark_raw$gs_name
  )
)


n_hallmark_rat_genes <- length(
  unique(
    hallmark_raw$ensembl_gene[
      !is.na(
        hallmark_raw$ensembl_gene
      ) &
        hallmark_raw$ensembl_gene != ""
    ]
  )
)


cat("\n========================================\n")
cat("=== HALLMARK RAW DATABASE ===\n")
cat("========================================\n")


cat(
  "Raw Hallmark sets:",
  n_hallmark_raw,
  "\n"
)


cat(
  "Unique mapped rat Ensembl genes:",
  n_hallmark_rat_genes,
  "\n"
)


# ============================================================
# 6.11 CONSTRUIR PARES PATHWAY -> GENE
# ============================================================

hallmark_pairs <- unique(
  data.frame(
    
    pathway =
      as.character(
        hallmark_raw$gs_name
      ),
    
    gene_id =
      as.character(
        hallmark_raw$ensembl_gene
      ),
    
    stringsAsFactors = FALSE
  )
)


hallmark_pairs <- hallmark_pairs[
  !is.na(
    hallmark_pairs$gene_id
  ) &
    hallmark_pairs$gene_id != "",
  ,
  drop = FALSE
]


cat(
  "Unique pathway-gene pairs:",
  nrow(
    hallmark_pairs
  ),
  "\n"
)


# ============================================================
# 6.12 RESTRINGIR HALLMARK AO UNIVERSO edgeR
# ============================================================

hallmark_pairs_tested <- hallmark_pairs[
  hallmark_pairs$gene_id %in%
    tested_gene_ids,
  ,
  drop = FALSE
]


hallmark_tested_genes <- unique(
  hallmark_pairs_tested$gene_id
)


hallmark_coverage <- (
  100 *
    length(
      hallmark_tested_genes
    ) /
    length(
      tested_gene_ids
    )
)


cat("\n========================================\n")
cat("=== HALLMARK MAPPING ===\n")
cat("========================================\n")


cat(
  "Genes edgeR:",
  length(
    tested_gene_ids
  ),
  "\n"
)


cat(
  "Genes edgeR present in >=1 Hallmark:",
  length(
    hallmark_tested_genes
  ),
  "\n"
)


cat(
  "Coverage:",
  round(
    hallmark_coverage,
    2
  ),
  "%\n"
)


# Valores anteriores esperados:
#
# edgeR genes: 12232
# Hallmark genes in universe: 3008
# Coverage: 24.59%


# ============================================================
# 6.13 CRIAR LISTA DE GENE SETS
# ============================================================

hallmark_pathways <- split(
  
  hallmark_pairs_tested$gene_id,
  
  hallmark_pairs_tested$pathway
)


hallmark_pathways <- lapply(
  hallmark_pathways,
  unique
)


hallmark_sizes_before <- vapply(
  hallmark_pathways,
  length,
  integer(1)
)


cat(
  "Hallmark sets before size filter:",
  length(
    hallmark_pathways
  ),
  "\n"
)


# ============================================================
# 6.14 FILTRO DE TAMANHO
# ============================================================

MIN_SIZE_HALLMARK <- 15
MAX_SIZE_HALLMARK <- 500


keep_hallmark <- (
  hallmark_sizes_before >=
    MIN_SIZE_HALLMARK &
    hallmark_sizes_before <=
    MAX_SIZE_HALLMARK
)


hallmark_pathways <- hallmark_pathways[
  keep_hallmark
]


hallmark_sizes_after <- vapply(
  hallmark_pathways,
  length,
  integer(1)
)


cat("\n========================================\n")
cat("=== HALLMARK SIZE FILTER ===\n")
cat("========================================\n")


cat(
  "minSize:",
  MIN_SIZE_HALLMARK,
  "\n"
)


cat(
  "maxSize:",
  MAX_SIZE_HALLMARK,
  "\n"
)


cat(
  "Hallmark sets analyzed:",
  length(
    hallmark_pathways
  ),
  "\n"
)


cat(
  "Smallest set:",
  min(
    hallmark_sizes_after
  ),
  "\n"
)


cat(
  "Largest set:",
  max(
    hallmark_sizes_after
  ),
  "\n"
)


# Esperado anteriormente:
#
# 49 pathways
# smallest = 22
# largest  = 196


# ============================================================
# 6.15 FUNÇÃO PARA CRIAR O RANKING
#
# Ranking principal:
#
# sign(logFC) * sqrt(F)
#
# ============================================================

make_hallmark_rank <- function(
    contrast_name
) {
  
  tab <- results[[
    contrast_name
  ]]$table
  
  
  required_cols <- c(
    "gene_id",
    "logFC",
    "F"
  )
  
  
  missing_cols <- setdiff(
    required_cols,
    names(tab)
  )
  
  
  if (
    length(
      missing_cols
    ) > 0
  ) {
    
    stop(
      "Colunas ausentes em ",
      contrast_name,
      ": ",
      paste(
        missing_cols,
        collapse = ", "
      )
    )
  }
  
  
  tab <- tab[
    tab$gene_id %in%
      tested_gene_ids,
    ,
    drop = FALSE
  ]
  
  
  ranks <- (
    sign(
      tab$logFC
    ) *
      sqrt(
        pmax(
          tab$F,
          0
        )
      )
  )
  
  
  names(ranks) <-
    tab$gene_id
  
  
  valid <- (
    is.finite(
      ranks
    ) &
      !is.na(
        names(ranks)
      ) &
      names(ranks) != ""
  )
  
  
  ranks <- ranks[
    valid
  ]
  
  
  if (
    anyDuplicated(
      names(ranks)
    )
  ) {
    
    stop(
      "gene_id duplicado no ranking: ",
      contrast_name
    )
  }
  
  
  ranks <- sort(
    ranks,
    decreasing = TRUE
  )
  
  
  ranks
}


# ============================================================
# 6.16 FUNÇÃO PRINCIPAL DO HALLMARK GSEA
# ============================================================

run_hallmark_gsea <- function(
    contrast_name
) {
  
  cat("\n========================================\n")
  cat(
    "HALLMARK GSEA:",
    contrast_name,
    "\n"
  )
  cat("========================================\n")
  
  
  ranks <- make_hallmark_rank(
    contrast_name
  )
  
  
  # ----------------------------------------------------------
  # Ties
  # ----------------------------------------------------------
  
  tie_fraction <- (
    1 -
      length(
        unique(ranks)
      ) /
      length(ranks)
  )
  
  
  cat(
    "Genes in ranking:",
    length(
      ranks
    ),
    "\n"
  )
  
  
  cat(
    "Tie percentage:",
    round(
      100 *
        tie_fraction,
      4
    ),
    "%\n"
  )
  
  
  # ----------------------------------------------------------
  # fgseaMultilevel
  # ----------------------------------------------------------
  
  set.seed(
    20260924
  )
  
  
  fg <- fgsea::fgseaMultilevel(
    
    pathways =
      hallmark_pathways,
    
    stats =
      ranks,
    
    minSize =
      MIN_SIZE_HALLMARK,
    
    maxSize =
      MAX_SIZE_HALLMARK,
    
    eps =
      0
  )
  
  
  fg <- as.data.frame(
    fg
  )
  
  
  # ----------------------------------------------------------
  # Leading edge IDs
  # ----------------------------------------------------------
  
  fg$leadingEdge_gene_id <- vapply(
    
    fg$leadingEdge,
    
    function(x) {
      
      paste(
        x,
        collapse = ";"
      )
    },
    
    character(1)
  )
  
  
  # ----------------------------------------------------------
  # Leading edge labels
  # ----------------------------------------------------------
  
  fg$leadingEdge_label <- vapply(
    
    fg$leadingEdge,
    
    ids_to_labels,
    
    character(1)
  )
  
  
  fg$leadingEdge <- NULL
  
  
  fg$contrast <-
    contrast_name
  
  
  # ----------------------------------------------------------
  # Ordenar
  # ----------------------------------------------------------
  
  fg <- fg[
    order(
      fg$padj,
      -abs(
        fg$NES
      ),
      na.last = TRUE
    ),
    ,
    drop = FALSE
  ]
  
  
  rownames(fg) <- NULL
  
  
  # ----------------------------------------------------------
  # Significância
  # ----------------------------------------------------------
  
  sig <- (
    !is.na(
      fg$padj
    ) &
      fg$padj < 0.05
  )
  
  
  cat(
    "Pathways tested:",
    nrow(fg),
    "\n"
  )
  
  
  cat(
    "FDR < 0.05:",
    sum(sig),
    "\n"
  )
  
  
  cat(
    "Positive NES & FDR < 0.05:",
    sum(
      sig &
        fg$NES > 0
    ),
    "\n"
  )
  
  
  cat(
    "Negative NES & FDR < 0.05:",
    sum(
      sig &
        fg$NES < 0
    ),
    "\n"
  )
  
  
  # ----------------------------------------------------------
  # Export individual
  # ----------------------------------------------------------
  
  write.csv(
    
    fg,
    
    file.path(
      outdir_step6,
      paste0(
        contrast_name,
        "_Hallmark_fgsea.csv"
      )
    ),
    
    row.names = FALSE
  )
  
  
  return(
    list(
      
      ranks =
        ranks,
      
      table =
        fg,
      
      tie_fraction =
        tie_fraction
    )
  )
}


# ============================================================
# 6.17 EXECUTAR OS CINCO CONTRASTES
# ============================================================

hallmark_results <- lapply(
  required_contrasts,
  run_hallmark_gsea
)


names(
  hallmark_results
) <- required_contrasts


# ============================================================
# 6.18 RESUMO DOS CINCO CONTRASTES
# ============================================================

hallmark_summary <- do.call(
  
  rbind,
  
  lapply(
    names(
      hallmark_results
    ),
    
    function(nm) {
      
      x <- hallmark_results[[
        nm
      ]]$table
      
      
      sig <- (
        !is.na(
          x$padj
        ) &
          x$padj < 0.05
      )
      
      
      data.frame(
        
        contrast =
          nm,
        
        tested_pathways =
          nrow(x),
        
        FDR05 =
          sum(sig),
        
        positive_NES_FDR05 =
          sum(
            sig &
              x$NES > 0
          ),
        
        negative_NES_FDR05 =
          sum(
            sig &
              x$NES < 0
          ),
        
        tie_percent =
          100 *
          hallmark_results[[
            nm
          ]]$tie_fraction,
        
        stringsAsFactors =
          FALSE
      )
    }
  )
)


rownames(
  hallmark_summary
) <- NULL


cat("\n========================================\n")
cat("=== HALLMARK GSEA SUMMARY ===\n")
cat("========================================\n")


print(
  hallmark_summary,
  row.names = FALSE
)


# ============================================================
# 6.19 COMPARAR COM EXECUÇÃO ANTERIOR
# ============================================================

previous_hallmark_summary <- data.frame(
  
  contrast = c(
    "C1_DOX_in_shCT",
    "C2_shBclaf1_vs_shCT_at_CT",
    "C3_shBclaf1_vs_shCT_at_DOX",
    "C4_DOX_in_shBclaf1",
    "C5_interaction"
  ),
  
  previous_FDR05 = c(
    28,
    19,
    22,
    27,
    17
  ),
  
  previous_positive = c(
    20,
    5,
    8,
    17,
    5
  ),
  
  previous_negative = c(
    8,
    14,
    14,
    10,
    12
  ),
  
  stringsAsFactors =
    FALSE
)


hallmark_reproducibility <- merge(
  
  hallmark_summary,
  
  previous_hallmark_summary,
  
  by =
    "contrast",
  
  sort =
    FALSE
)


hallmark_reproducibility$delta_FDR05 <-
  hallmark_reproducibility$FDR05 -
  hallmark_reproducibility$previous_FDR05


cat("\n========================================\n")
cat("=== PREVIOUS HALLMARK RUN COMPARISON ===\n")
cat("========================================\n")


print(
  hallmark_reproducibility[
    ,
    c(
      "contrast",
      "FDR05",
      "previous_FDR05",
      "delta_FDR05",
      "positive_NES_FDR05",
      "previous_positive",
      "negative_NES_FDR05",
      "previous_negative"
    )
  ],
  row.names = FALSE
)


# ============================================================
# 6.20 COMBINAR TODOS OS RESULTADOS
# ============================================================

hallmark_all <- do.call(
  
  rbind,
  
  lapply(
    hallmark_results,
    
    function(x) {
      
      x$table
    }
  )
)


rownames(
  hallmark_all
) <- NULL


write.csv(
  
  hallmark_all,
  
  file.path(
    outdir_step6,
    "CKQN8P_Hallmark_fgsea_all_contrasts.csv"
  ),
  
  row.names = FALSE
)


# ============================================================
# 6.21 EXPORTAR SUMMARY
# ============================================================

write.table(
  
  hallmark_summary,
  
  file.path(
    outdir_step6,
    "CKQN8P_Hallmark_fgsea_summary.tsv"
  ),
  
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)


# ============================================================
# 6.22 C5 - INTERAÇÃO
# ============================================================

c5_hallmark <- hallmark_results[[
  "C5_interaction"
]]$table


c5_hallmark_sig <- c5_hallmark[
  !is.na(
    c5_hallmark$padj
  ) &
    c5_hallmark$padj < 0.05,
  ,
  drop = FALSE
]


cat("\n========================================\n")
cat("=== C5 HALLMARK FDR < 0.05 ===\n")
cat("========================================\n")


print(
  
  c5_hallmark_sig[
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
  "\nC5 significant Hallmarks:",
  nrow(
    c5_hallmark_sig
  ),
  "\n"
)


write.csv(
  
  c5_hallmark_sig,
  
  file.path(
    outdir_step6,
    "C5_Hallmark_FDR05.csv"
  ),
  
  row.names = FALSE
)


# ============================================================
# 6.23 TOP 30 C5
# ============================================================

cat("\n========================================\n")
cat("=== TOP 30 HALLMARK - C5 ===\n")
cat("========================================\n")


print(
  
  head(
    c5_hallmark[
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
    30
  ),
  
  row.names = FALSE
)


# ============================================================
# 6.24 CONCORDÂNCIA HALLMARK C1 VS C4
# ============================================================

c1_hallmark <- hallmark_results[[
  "C1_DOX_in_shCT"
]]$table


c4_hallmark <- hallmark_results[[
  "C4_DOX_in_shBclaf1"
]]$table


hallmark_dox_compare <- merge(
  
  c1_hallmark[
    ,
    c(
      "pathway",
      "NES",
      "padj"
    ),
    drop = FALSE
  ],
  
  c4_hallmark[
    ,
    c(
      "pathway",
      "NES",
      "padj"
    ),
    drop = FALSE
  ],
  
  by =
    "pathway",
  
  suffixes =
    c(
      "_shCT",
      "_shBclaf1"
    )
)


valid_hallmark_nes <- complete.cases(
  hallmark_dox_compare$NES_shCT,
  hallmark_dox_compare$NES_shBclaf1
)


pearson_hallmark <- cor(
  
  hallmark_dox_compare$NES_shCT[
    valid_hallmark_nes
  ],
  
  hallmark_dox_compare$NES_shBclaf1[
    valid_hallmark_nes
  ],
  
  method =
    "pearson"
)


spearman_hallmark <- cor(
  
  hallmark_dox_compare$NES_shCT[
    valid_hallmark_nes
  ],
  
  hallmark_dox_compare$NES_shBclaf1[
    valid_hallmark_nes
  ],
  
  method =
    "spearman"
)


cat("\n========================================\n")
cat("=== HALLMARK DOX CONCORDANCE ===\n")
cat("========================================\n")


cat(
  "Hallmarks in common:",
  sum(
    valid_hallmark_nes
  ),
  "\n"
)


cat(
  "Pearson NES C1 vs C4:",
  pearson_hallmark,
  "\n"
)


cat(
  "Spearman NES C1 vs C4:",
  spearman_hallmark,
  "\n"
)


# ============================================================
# 6.25 SIGNIFICÂNCIA C1/C4
# ============================================================

hallmark_dox_compare$sig_C1 <- (
  !is.na(
    hallmark_dox_compare$padj_shCT
  ) &
    hallmark_dox_compare$padj_shCT < 0.05
)


hallmark_dox_compare$sig_C4 <- (
  !is.na(
    hallmark_dox_compare$padj_shBclaf1
  ) &
    hallmark_dox_compare$padj_shBclaf1 < 0.05
)


hallmark_dox_compare$same_direction <- (
  sign(
    hallmark_dox_compare$NES_shCT
  ) ==
    sign(
      hallmark_dox_compare$NES_shBclaf1
    )
)


sig_both_hallmark <- (
  hallmark_dox_compare$sig_C1 &
    hallmark_dox_compare$sig_C4
)


cat(
  "Significant C1 & C4:",
  sum(
    sig_both_hallmark
  ),
  "\n"
)


cat(
  "Significant in both + same direction:",
  sum(
    sig_both_hallmark &
      hallmark_dox_compare$same_direction
  ),
  "\n"
)


cat(
  "Significant in both + opposite direction:",
  sum(
    sig_both_hallmark &
      !hallmark_dox_compare$same_direction
  ),
  "\n"
)


# ============================================================
# 6.26 EXPORTAR CONCORDÂNCIA
# ============================================================

write.csv(
  
  hallmark_dox_compare,
  
  file.path(
    outdir_step6,
    "Hallmark_DOX_C1_vs_C4.csv"
  ),
  
  row.names = FALSE
)


# ============================================================
# 6.27 PLOT C1 VS C4
# ============================================================

png(
  
  file.path(
    outdir_step6,
    "Hallmark_DOX_C1_vs_C4.png"
  ),
  
  width = 1800,
  height = 1800,
  res = 200
)


plot(
  
  hallmark_dox_compare$NES_shCT,
  
  hallmark_dox_compare$NES_shBclaf1,
  
  pch = 19,
  
  xlab =
    "Hallmark NES: DOX in shCT",
  
  ylab =
    "Hallmark NES: DOX in shBclaf1",
  
  main = paste0(
    "Hallmark DOX response\n",
    "Pearson r = ",
    round(
      pearson_hallmark,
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


text(
  
  hallmark_dox_compare$NES_shCT,
  
  hallmark_dox_compare$NES_shBclaf1,
  
  labels = sub(
    "^HALLMARK_",
    "",
    hallmark_dox_compare$pathway
  ),
  
  cex = 0.45,
  
  pos = 3
)


dev.off()


# ============================================================
# 6.28 C5 SIGNIFICANT PATHWAYS PLOT
# ============================================================

if (
  nrow(
    c5_hallmark_sig
  ) > 0
) {
  
  plot_c5 <- c5_hallmark_sig[
    order(
      c5_hallmark_sig$NES
    ),
    ,
    drop = FALSE
  ]
  
  
  png(
    
    file.path(
      outdir_step6,
      "C5_Hallmark_significant_NES.png"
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
    
    plot_c5$NES,
    
    names.arg = sub(
      "^HALLMARK_",
      "",
      plot_c5$pathway
    ),
    
    horiz = TRUE,
    
    las = 1,
    
    xlab =
      "NES",
    
    main =
      "C5 significant Hallmark pathways"
  )
  
  
  abline(
    v = 0,
    lty = 2
  )
  
  
  dev.off()
}


# ============================================================
# 6.29 PROVENANCE
# ============================================================

hallmark_provenance <- data.frame(
  
  parameter = c(
    
    "analysis",
    
    "ranking",
    
    "species",
    
    "db_species",
    
    "collection",
    
    "msigdbr_version",
    
    "msigdb_version",
    
    "fgsea_version",
    
    "tested_edgeR_genes",
    
    "hallmark_genes_in_tested_universe",
    
    "coverage_percent",
    
    "raw_hallmark_sets",
    
    "hallmark_sets_after_filter",
    
    "minSize",
    
    "maxSize",
    
    "eps",
    
    "seed"
    
  ),
  
  value = c(
    
    "Hallmark fgseaMultilevel",
    
    "sign(logFC)*sqrt(F)",
    
    "Rattus norvegicus",
    
    "HS",
    
    "H",
    
    as.character(
      packageVersion(
        "msigdbr"
      )
    ),
    
    paste(
      msigdb_version,
      collapse = ";"
    ),
    
    as.character(
      packageVersion(
        "fgsea"
      )
    ),
    
    length(
      tested_gene_ids
    ),
    
    length(
      hallmark_tested_genes
    ),
    
    hallmark_coverage,
    
    n_hallmark_raw,
    
    length(
      hallmark_pathways
    ),
    
    MIN_SIZE_HALLMARK,
    
    MAX_SIZE_HALLMARK,
    
    0,
    
    20260924
  ),
  
  stringsAsFactors =
    FALSE
)


write.table(
  
  hallmark_provenance,
  
  file.path(
    outdir_step6,
    "CKQN8P_Hallmark_GSEA_provenance.tsv"
  ),
  
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)


# ============================================================
# 6.30 EXPORT REPRODUCIBILITY CHECK
# ============================================================

write.csv(
  
  hallmark_reproducibility,
  
  file.path(
    outdir_step6,
    "CKQN8P_Hallmark_previous_run_comparison.csv"
  ),
  
  row.names = FALSE
)


# ============================================================
# 6.31 SALVAR OBJETOS R
#
# Fundamental para Etapa 7.
# ============================================================

saveRDS(
  
  hallmark_results,
  
  file.path(
    outdir_step6,
    "CKQN8P_Hallmark_results.rds"
  )
)


saveRDS(
  
  hallmark_pathways,
  
  file.path(
    outdir_step6,
    "CKQN8P_Hallmark_pathways.rds"
  )
)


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
    
    hallmark_summary =
      hallmark_summary,
    
    hallmark_pathways =
      hallmark_pathways,
    
    hallmark_raw =
      hallmark_raw,
    
    tested_gene_ids =
      tested_gene_ids,
    
    hallmark_tested_genes =
      hallmark_tested_genes,
    
    hallmark_dox_compare =
      hallmark_dox_compare,
    
    c5_hallmark =
      c5_hallmark,
    
    c5_hallmark_sig =
      c5_hallmark_sig,
    
    pearson_hallmark =
      pearson_hallmark,
    
    spearman_hallmark =
      spearman_hallmark,
    
    outdir_step6 =
      outdir_step6
    
  ),
  
  file.path(
    outdir_step6,
    "CKQN8P_step6_state.rds"
  )
)


# ============================================================
# 6.32 SESSION INFO
# ============================================================

writeLines(
  
  capture.output(
    sessionInfo()
  ),
  
  file.path(
    outdir_step6,
    "sessionInfo.txt"
  )
)


# ============================================================
# 6.33 FINAL VALIDATION AGAINST PREVIOUS RUN
# ============================================================

cat("\n========================================\n")
cat("=== HALLMARK REPRODUCIBILITY CHECK ===\n")
cat("========================================\n")


cat(
  "Expected raw Hallmark sets: 50\n"
)


cat(
  "Observed raw Hallmark sets:",
  n_hallmark_raw,
  "\n"
)


cat(
  "Expected mapped genes in edgeR universe: 3008\n"
)


cat(
  "Observed mapped genes:",
  length(
    hallmark_tested_genes
  ),
  "\n"
)


cat(
  "Expected analyzed sets: 49\n"
)


cat(
  "Observed analyzed sets:",
  length(
    hallmark_pathways
  ),
  "\n"
)


cat(
  "Expected Pearson C1 vs C4: ~0.878171\n"
)


cat(
  "Observed Pearson:",
  pearson_hallmark,
  "\n"
)


cat(
  "Expected Spearman C1 vs C4: ~0.9264286\n"
)


cat(
  "Observed Spearman:",
  spearman_hallmark,
  "\n"
)


# ============================================================
# 6.34 STEP 6 SUMMARY
# ============================================================

cat("\n========================================\n")
cat("=== STEP 6 SUMMARY ===\n")
cat("========================================\n")


cat(
  "MSigDB version:",
  paste(
    msigdb_version,
    collapse = ", "
  ),
  "\n"
)


cat(
  "Tested edgeR genes:",
  length(
    tested_gene_ids
  ),
  "\n"
)


cat(
  "Genes represented in Hallmark:",
  length(
    hallmark_tested_genes
  ),
  "\n"
)


cat(
  "Hallmark coverage:",
  round(
    hallmark_coverage,
    2
  ),
  "%\n"
)


cat(
  "Raw Hallmark sets:",
  n_hallmark_raw,
  "\n"
)


cat(
  "Hallmark sets analyzed:",
  length(
    hallmark_pathways
  ),
  "\n"
)


cat(
  "C5 Hallmarks FDR < 0.05:",
  nrow(
    c5_hallmark_sig
  ),
  "\n"
)


cat(
  "Pearson NES C1 vs C4:",
  pearson_hallmark,
  "\n"
)


cat(
  "Spearman NES C1 vs C4:",
  spearman_hallmark,
  "\n"
)


cat(
  "Output directory:",
  outdir_step6,
  "\n"
)


cat("\nObjects available for next step:\n")


cat(
  "meta\n",
  "dge\n",
  "results\n",
  "BCLAF1_ID\n",
  "hallmark_results\n",
  "hallmark_summary\n",
  "hallmark_pathways\n",
  "hallmark_raw\n",
  "hallmark_dox_compare\n",
  "c5_hallmark\n",
  "c5_hallmark_sig\n",
  "pearson_hallmark\n",
  "spearman_hallmark\n",
  sep = ""
)