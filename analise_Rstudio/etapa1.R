# CKQN8P - ETAPA 1

# ============================================================
# 1.0 DIRETÓRIO DE TRABALHO
# ============================================================

setwd(
  "C:/Users/arthu/Downloads/Biofísica_lab_Transcriptômica/analise_Rstudio"
)

cat("\n========================================\n")
cat("=== WORKING DIRECTORY ===\n")
cat("========================================\n")

cat(
  "Working directory:\n",
  getwd(),
  "\n"
)


# ============================================================
# 1.1 LISTAR ARQUIVOS DISPONÍVEIS
# ============================================================

all_files <- list.files(
  path = ".",
  full.names = TRUE,
  recursive = FALSE
)


cat("\n========================================\n")
cat("=== FILES FOUND ===\n")
cat("========================================\n")

print(
  basename(all_files)
)


# ============================================================
# 1.2 FUNÇÃO PARA LOCALIZAR ARQUIVOS
#
# Procura por fragmento do nome.
# Isso permite tolerar extensões ou sufixos adicionais.
# ============================================================

find_one_file <- function(token) {
  
  hits <- all_files[
    grepl(
      token,
      basename(all_files),
      fixed = TRUE
    )
  ]
  
  
  if (length(hits) == 0) {
    
    stop(
      "\nArquivo não encontrado para token:\n",
      token,
      "\n\nArquivos disponíveis:\n",
      paste(
        basename(all_files),
        collapse = "\n"
      )
    )
  }
  
  
  if (length(hits) > 1) {
    
    stop(
      "\nMais de um arquivo encontrado para token:\n",
      token,
      "\n\nMatches:\n",
      paste(
        basename(hits),
        collapse = "\n"
      )
    )
  }
  
  
  hits
}


# ============================================================
# 1.3 LOCALIZAR OS TRÊS INPUTS
# ============================================================

metadata_file <- find_one_file(
  "samples_frozen_v1"
)

mapping_file <- find_one_file(
  "CKQN8P-mapping-stats-reads"
)

expression_file <- find_one_file(
  "CKQN8P-expression-matrix"
)


cat("\n========================================\n")
cat("=== INPUT FILES ===\n")
cat("========================================\n")

cat(
  "Metadata:\n",
  metadata_file,
  "\n\n"
)

cat(
  "Mapping stats:\n",
  mapping_file,
  "\n\n"
)

cat(
  "Expression matrix:\n",
  expression_file,
  "\n"
)


# ============================================================
# 1.4 IMPORTAR METADATA
# ============================================================

meta <- read.delim(
  metadata_file,
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)


cat("\n========================================\n")
cat("=== METADATA ===\n")
cat("========================================\n")

cat(
  "Dimensions:",
  nrow(meta),
  "rows x",
  ncol(meta),
  "columns\n"
)

cat("\nColumns:\n")

print(
  names(meta)
)

cat("\nFirst rows:\n")

print(
  head(meta)
)


# ============================================================
# 1.5 VERIFICAR COLUNAS ESSENCIAIS DA METADATA
# ============================================================

required_meta_cols <- c(
  "sample_id",
  "group"
)


missing_meta_cols <- setdiff(
  required_meta_cols,
  names(meta)
)


if (length(missing_meta_cols) > 0) {
  
  stop(
    "Metadata está sem as colunas esperadas: ",
    paste(
      missing_meta_cols,
      collapse = ", "
    )
  )
}


# ============================================================
# 1.6 VALIDAR SAMPLE IDs
# ============================================================

expected_samples <- paste0(
  "CKQN8P_",
  1:16
)


cat("\n========================================\n")
cat("=== SAMPLE ID CHECK ===\n")
cat("========================================\n")


cat(
  "Samples in metadata:",
  length(
    unique(
      meta$sample_id
    )
  ),
  "\n"
)


missing_samples <- setdiff(
  expected_samples,
  meta$sample_id
)


extra_samples <- setdiff(
  meta$sample_id,
  expected_samples
)


cat(
  "Missing expected samples:",
  length(missing_samples),
  "\n"
)


if (length(missing_samples) > 0) {
  
  print(
    missing_samples
  )
}


cat(
  "Unexpected samples:",
  length(extra_samples),
  "\n"
)


if (length(extra_samples) > 0) {
  
  print(
    extra_samples
  )
}


if (anyDuplicated(meta$sample_id)) {
  
  stop(
    "sample_id duplicado na metadata."
  )
}


if (
  length(
    unique(
      meta$sample_id
    )
  ) != 16
) {
  
  warning(
    "Esperávamos 16 amostras na metadata."
  )
}


# ============================================================
# 1.7 ORDENAR METADATA CKQN8P_1 -> CKQN8P_16
# ============================================================

meta$sample_number <- as.integer(
  sub(
    "CKQN8P_",
    "",
    meta$sample_id
  )
)


meta <- meta[
  order(
    meta$sample_number
  ),
  ,
  drop = FALSE
]


rownames(meta) <- NULL


cat("\nMetadata ordered:\n")

print(
  meta[
    ,
    intersect(
      c(
        "sample_id",
        "group",
        "construct",
        "dox",
        "replicate",
        "batch"
      ),
      names(meta)
    ),
    drop = FALSE
  ]
)


# ============================================================
# 1.8 VALIDAR GRUPOS EXPERIMENTAIS
# ============================================================

expected_groups <- c(
  "shCT_CT",
  "shCT_DOX",
  "shBclaf1_CT",
  "shBclaf1_DOX"
)


cat("\n========================================\n")
cat("=== GROUP CHECK ===\n")
cat("========================================\n")


print(
  table(
    meta$group,
    useNA = "ifany"
  )
)


missing_groups <- setdiff(
  expected_groups,
  unique(
    meta$group
  )
)


if (length(missing_groups) > 0) {
  
  warning(
    "Grupos esperados ausentes: ",
    paste(
      missing_groups,
      collapse = ", "
    )
  )
}


# ============================================================
# 1.9 CONVERTER GROUP PARA FACTOR
#
# Ordem explícita importante para etapas posteriores.
# ============================================================

meta$group <- factor(
  meta$group,
  levels = expected_groups
)


# ============================================================
# 1.10 IMPORTAR MAPPING STATS
# ============================================================

mapping <- read.csv(
  mapping_file,
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)


cat("\n========================================\n")
cat("=== MAPPING STATS ===\n")
cat("========================================\n")


cat(
  "Dimensions:",
  nrow(mapping),
  "rows x",
  ncol(mapping),
  "columns\n"
)


cat("\nColumns:\n")

print(
  names(mapping)
)


cat("\nFirst rows:\n")

print(
  head(mapping)
)


# ============================================================
# 1.11 IMPORTAR MATRIZ DE EXPRESSÃO
# ============================================================

expr <- read.delim(
  expression_file,
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)


cat("\n========================================\n")
cat("=== EXPRESSION MATRIX ===\n")
cat("========================================\n")


cat(
  "Dimensions:",
  nrow(expr),
  "rows x",
  ncol(expr),
  "columns\n"
)


cat("\nFirst columns:\n")

print(
  head(
    names(expr),
    20
  )
)


cat("\nExpected dimensions:\n")
cat("43452 rows x 35 columns\n")


if (
  nrow(expr) != 43452
) {
  
  warning(
    "Número de linhas diferente de 43.452: ",
    nrow(expr)
  )
}


# ============================================================
# 1.12 COLUNAS DE ANOTAÇÃO
# ============================================================

annotation_cols <- c(
  "gene_id",
  "gene_name",
  "gene_biotype"
)


missing_annotation_cols <- setdiff(
  annotation_cols,
  names(expr)
)


if (length(missing_annotation_cols) > 0) {
  
  stop(
    "Colunas de anotação ausentes: ",
    paste(
      missing_annotation_cols,
      collapse = ", "
    )
  )
}


# ============================================================
# 1.13 IDENTIFICAR COLUNAS DE COUNTS
#
# Esperado:
# CKQN8P_1_count
# ...
# CKQN8P_16_count
# ============================================================

count_cols <- paste0(
  expected_samples,
  "_count"
)


missing_count_cols <- setdiff(
  count_cols,
  names(expr)
)


cat("\n========================================\n")
cat("=== COUNT COLUMNS ===\n")
cat("========================================\n")


cat(
  "Expected count columns:",
  length(count_cols),
  "\n"
)


cat(
  "Missing count columns:",
  length(missing_count_cols),
  "\n"
)


if (length(missing_count_cols) > 0) {
  
  cat("\nMissing:\n")
  
  print(
    missing_count_cols
  )
  
  
  cat("\nColumns containing '_count':\n")
  
  print(
    grep(
      "_count",
      names(expr),
      value = TRUE
    )
  )
  
  
  stop(
    "Não foi possível localizar todas as 16 colunas de counts."
  )
}


# ============================================================
# 1.14 CRIAR MATRIZ NUMÉRICA DE COUNTS
# ============================================================

counts <- as.matrix(
  expr[
    ,
    count_cols,
    drop = FALSE
  ]
)


storage.mode(counts) <- "numeric"


colnames(counts) <- expected_samples


rownames(counts) <- expr$gene_id


cat("\n========================================\n")
cat("=== COUNTS MATRIX ===\n")
cat("========================================\n")


cat(
  "Dimensions:",
  nrow(counts),
  "genes x",
  ncol(counts),
  "samples\n"
)


# ============================================================
# 1.15 AUDITORIA DE GENE IDs
# ============================================================

cat("\n========================================\n")
cat("=== GENE ID AUDIT ===\n")
cat("========================================\n")


cat(
  "gene_id missing:",
  sum(
    is.na(
      expr$gene_id
    ) |
      expr$gene_id == ""
  ),
  "\n"
)


cat(
  "Duplicated gene_id:",
  sum(
    duplicated(
      expr$gene_id
    )
  ),
  "\n"
)


if (
  anyDuplicated(
    expr$gene_id
  )
) {
  
  warning(
    "Existem gene_id duplicados. ",
    "Não prosseguir automaticamente para edgeR antes de investigar."
  )
}


# ============================================================
# 1.16 AUDITORIA DOS COUNTS
# ============================================================

cat("\n========================================\n")
cat("=== COUNT AUDIT ===\n")
cat("========================================\n")


n_na <- sum(
  is.na(counts)
)


n_negative <- sum(
  counts < 0,
  na.rm = TRUE
)


total_counts <- sum(
  counts,
  na.rm = TRUE
)


fractional_mask <- (
  abs(
    counts -
      round(counts)
  ) >
    1e-8
)


n_fractional_cells <- sum(
  fractional_mask,
  na.rm = TRUE
)


n_genes_fractional <- sum(
  apply(
    fractional_mask,
    1,
    any,
    na.rm = TRUE
  )
)


cat(
  "NA values:",
  n_na,
  "\n"
)


cat(
  "Negative values:",
  n_negative,
  "\n"
)


cat(
  "Total count sum:",
  total_counts,
  "\n"
)


cat(
  "Fractional count cells:",
  n_fractional_cells,
  "\n"
)


cat(
  "Genes with >=1 fractional count:",
  n_genes_fractional,
  "\n"
)


# Valores esperados da auditoria anterior:
#
# total count sum ~ 101,436,842
# fractional cells = 54,780
# genes with fractions = 10,820


if (n_na > 0) {
  
  stop(
    "Há NAs na matriz de counts."
  )
}


if (n_negative > 0) {
  
  stop(
    "Há counts negativos."
  )
}


# ============================================================
# 1.17 LIBRARY SIZES BRUTOS
# ============================================================

library_sizes <- colSums(
  counts
)


library_size_table <- data.frame(
  sample_id = names(
    library_sizes
  ),
  library_size = as.numeric(
    library_sizes
  ),
  stringsAsFactors = FALSE
)


library_size_table <- merge(
  meta[
    ,
    c(
      "sample_id",
      "group"
    ),
    drop = FALSE
  ],
  library_size_table,
  by = "sample_id",
  sort = FALSE
)


library_size_table <- library_size_table[
  match(
    expected_samples,
    library_size_table$sample_id
  ),
  ,
  drop = FALSE
]


cat("\n========================================\n")
cat("=== RAW LIBRARY SIZES ===\n")
cat("========================================\n")


print(
  library_size_table,
  row.names = FALSE
)


# ============================================================
# 1.18 CHECAR ORDEM COUNTS VS METADATA
# ============================================================

cat("\n========================================\n")
cat("=== SAMPLE ORDER CHECK ===\n")
cat("========================================\n")


sample_order_identical <- identical(
  colnames(counts),
  as.character(
    meta$sample_id
  )
)


cat(
  "Counts columns identical to metadata order:",
  sample_order_identical,
  "\n"
)


if (!sample_order_identical) {
  
  cat(
    "Reordering metadata to exactly match counts...\n"
  )
  
  
  meta <- meta[
    match(
      colnames(counts),
      meta$sample_id
    ),
    ,
    drop = FALSE
  ]
  
  
  rownames(meta) <- NULL
}


stopifnot(
  identical(
    colnames(counts),
    as.character(
      meta$sample_id
    )
  )
)


# ============================================================
# 1.19 AUDITORIA DE ERCC
# ============================================================

is_ercc <- grepl(
  "^ERCC",
  expr$gene_id,
  ignore.case = TRUE
)


n_ercc <- sum(
  is_ercc
)


n_rat <- sum(
  grepl(
    "^ENSRNOG",
    expr$gene_id
  )
)


cat("\n========================================\n")
cat("=== REFERENCE ELEMENTS ===\n")
cat("========================================\n")


cat(
  "Rat ENSRNOG genes:",
  n_rat,
  "\n"
)


cat(
  "ERCC elements:",
  n_ercc,
  "\n"
)


cat(
  "Other IDs:",
  nrow(expr) -
    n_rat -
    n_ercc,
  "\n"
)


# Esperado:
#
# ENSRNOG = 43,360
# ERCC = 92


# ============================================================
# 1.20 CHECAR BCLAF1 / Mtfr2
#
# Já sabemos que o alvo deve ser identificado por gene_id.
# ============================================================

BCLAF1_ID <- "ENSRNOG00000058050"


bclaf1_annotation <- expr[
  expr$gene_id ==
    BCLAF1_ID,
  annotation_cols,
  drop = FALSE
]


cat("\n========================================\n")
cat("=== BCLAF1 ANNOTATION CHECK ===\n")
cat("========================================\n")


print(
  bclaf1_annotation,
  row.names = FALSE
)


if (
  nrow(
    bclaf1_annotation
  ) != 1
) {
  
  warning(
    "Esperávamos encontrar exatamente uma linha para ",
    BCLAF1_ID
  )
}


# ============================================================
# 1.21 RESUMO FINAL DA ETAPA 1
# ============================================================

cat("\n========================================\n")
cat("=== STEP 1 SUMMARY ===\n")
cat("========================================\n")


cat(
  "Samples:",
  ncol(counts),
  "\n"
)


cat(
  "Expression rows:",
  nrow(expr),
  "\n"
)


cat(
  "Rat genes:",
  n_rat,
  "\n"
)


cat(
  "ERCC:",
  n_ercc,
  "\n"
)


cat(
  "Total counts:",
  total_counts,
  "\n"
)


cat(
  "Fractional cells:",
  n_fractional_cells,
  "\n"
)


cat(
  "Genes with fractional counts:",
  n_genes_fractional,
  "\n"
)


cat(
  "Counts/meta sample order OK:",
  identical(
    colnames(counts),
    as.character(
      meta$sample_id
    )
  ),
  "\n"
)


cat("\nObjects available for next steps:\n")

cat(
  "meta\n",
  "mapping\n",
  "expr\n",
  "counts\n",
  "library_size_table\n",
  "BCLAF1_ID\n",
  sep = ""
)