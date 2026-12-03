# ============================================================
# CKQN8P - ETAPA 8
# REACTOME + KEGG MEDICUS GSEA
#
# VERSÃO FINAL CORRIGIDA
# LOCAL - Windows / RStudio
#
# Inclui:
#
# - Reactome GSEA
# - KEGG MEDICUS GSEA
# - C1-C5
# - foco experimental em C3
# - interação formal C5
# - leading edges
# - decomposição C1-C5
# - concordância C1 vs C4
# - módulos biológicos prioritários
# - integração Hallmark + Reactome + KEGG
#
# Ranking:
#
# sign(logFC) * sqrt(F)
#
# Universo:
# 12.232 genes edgeR
#
# fgsea:
# minSize = 15
# maxSize = 500
# eps = 0
# nproc = 1
#
# C3:
# shBclaf1_DOX - shCT_DOX
#
# C5:
# (DOX em shBclaf1) - (DOX em shCT)
#
# INPUT:
# step7_Hallmark_decomposition/
# CKQN8P_step7_state.rds
#
# OUTPUT:
# step8_Reactome_KEGG/
#
# ============================================================


# ============================================================
# 8.0 WORKING DIRECTORY
# ============================================================

setwd(
  "C:/Users/arthu/Downloads/Biofísica_lab_Transcriptômica/analise_Rstudio"
)


cat("\n========================================\n")
cat("CKQN8P - ETAPA 8\n")
cat("REACTOME + KEGG MEDICUS GSEA\n")
cat("FINAL CORRECTED VERSION\n")
cat("========================================\n")


cat(
  "Working directory:",
  getwd(),
  "\n"
)


# ============================================================
# 8.1 PACKAGES
# ============================================================

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  
  install.packages(
    "BiocManager",
    repos = "https://cloud.r-project.org"
  )
}


if (!requireNamespace("msigdbr", quietly = TRUE)) {
  
  install.packages(
    "msigdbr",
    repos = "https://cloud.r-project.org",
    dependencies = TRUE
  )
}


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
# 8.2 RESTORE STEP 7 IF NECESSARY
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
    "\nObjects not found in memory.\n"
  )
  
  cat(
    "Restoring Step 7 state...\n"
  )
  
  
  state_file <- file.path(
    getwd(),
    "step7_Hallmark_decomposition",
    "CKQN8P_step7_state.rds"
  )
  
  
  if (!file.exists(state_file)) {
    
    stop(
      "Step 7 state not found:\n",
      state_file
    )
  }
  
  
  step7_state <- readRDS(
    state_file
  )
  
  
  meta <-
    step7_state$meta
  
  dge <-
    step7_state$dge
  
  results <-
    step7_state$results
  
  hallmark_results <-
    step7_state$hallmark_results
  
  
  if (!is.null(
    step7_state$BCLAF1_ID
  )) {
    
    BCLAF1_ID <-
      step7_state$BCLAF1_ID
    
  } else {
    
    BCLAF1_ID <-
      "ENSRNOG00000058050"
  }
  
  
  cat(
    "Step 7 restored successfully.\n"
  )
}


if (!exists("BCLAF1_ID")) {
  
  BCLAF1_ID <-
    "ENSRNOG00000058050"
}


# ============================================================
# 8.3 INPUT VALIDATION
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
    "Missing contrasts: ",
    paste(
      missing_contrasts,
      collapse = ", "
    )
  )
}


if (nrow(dge) != 12232) {
  
  warning(
    "Expected 12,232 edgeR genes; found ",
    nrow(dge)
  )
}


tested_gene_ids <- as.character(
  dge$genes$gene_id
)


if (anyNA(tested_gene_ids)) {
  
  stop(
    "NA gene IDs in edgeR universe."
  )
}


if (anyDuplicated(tested_gene_ids)) {
  
  stop(
    "Duplicated gene IDs in edgeR universe."
  )
}


cat("\n========================================\n")
cat("=== INPUT VALIDATION ===\n")
cat("========================================\n")


cat(
  "Genes edgeR:",
  length(
    tested_gene_ids
  ),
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
  "C3 = shBclaf1_DOX - shCT_DOX\n"
)


cat(
  "C5 = differential DOX response between backgrounds\n"
)


# ============================================================
# 8.4 OUTPUT DIRECTORIES
# ============================================================

outdir_step8 <- file.path(
  getwd(),
  "step8_Reactome_KEGG"
)


dir.create(
  outdir_step8,
  recursive = TRUE,
  showWarnings = FALSE
)


subdirs <- c(
  "Reactome",
  "KEGG_MEDICUS",
  "C3_focus",
  "C5_focus",
  "plots"
)


for (x in subdirs) {
  
  dir.create(
    file.path(
      outdir_step8,
      x
    ),
    recursive = TRUE,
    showWarnings = FALSE
  )
}


cat(
  "Output directory:",
  outdir_step8,
  "\n"
)


# ============================================================
# 8.5 GENE ID -> GENE NAME MAP
# ============================================================

gene_name_map <- setNames(
  as.character(
    dge$genes$gene_name
  ),
  as.character(
    dge$genes$gene_id
  )
)


ids_to_labels <- function(ids) {
  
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
# 8.6 AUDIT MSIGDB COLLECTIONS
# ============================================================

cat("\n========================================\n")
cat("=== MSIGDB COLLECTION AUDIT ===\n")
cat("========================================\n")


msig_collections <- msigdbr::msigdbr_collections()


print(
  names(
    msig_collections
  )
)


required_collection_cols <- c(
  "gs_collection",
  "gs_subcollection"
)


if (
  !all(
    required_collection_cols %in%
    names(
      msig_collections
    )
  )
) {
  
  stop(
    "Unexpected msigdbr_collections() structure."
  )
}


canonical_collections <- msig_collections[
  msig_collections$gs_collection ==
    "C2" &
    grepl(
      "REACTOME|KEGG",
      msig_collections$gs_subcollection,
      ignore.case = TRUE
    ),
  ,
  drop = FALSE
]


print(
  canonical_collections,
  row.names = FALSE
)


REACTOME_SUBCOLLECTION <-
  "CP:REACTOME"


KEGG_SUBCOLLECTION <-
  "CP:KEGG_MEDICUS"


available_subcollections <- unique(
  msig_collections$gs_subcollection
)


if (
  !REACTOME_SUBCOLLECTION %in%
  available_subcollections
) {
  
  stop(
    "CP:REACTOME not available."
  )
}


if (
  !KEGG_SUBCOLLECTION %in%
  available_subcollections
) {
  
  stop(
    paste0(
      "CP:KEGG_MEDICUS not available. ",
      "No silent fallback to KEGG_LEGACY will be performed."
    )
  )
}


# ============================================================
# 8.7 LOAD COLLECTION FUNCTION
# ============================================================

load_collection <- function(
    collection_label,
    subcollection_name
) {
  
  cat("\n========================================\n")
  cat(
    "LOADING:",
    collection_label,
    "\n"
  )
  cat("========================================\n")
  
  
  raw <- msigdbr::msigdbr(
    
    db_species =
      "HS",
    
    species =
      "Rattus norvegicus",
    
    collection =
      "C2",
    
    subcollection =
      subcollection_name
  )
  
  
  required_cols <- c(
    "gs_name",
    "ensembl_gene"
  )
  
  
  missing_cols <- setdiff(
    required_cols,
    names(raw)
  )
  
  
  if (length(missing_cols) > 0) {
    
    stop(
      "Missing msigdbr columns for ",
      collection_label,
      ": ",
      paste(
        missing_cols,
        collapse = ", "
      )
    )
  }
  
  
  if (
    "db_version" %in%
    names(raw)
  ) {
    
    db_version <- unique(
      raw$db_version
    )
    
  } else {
    
    db_version <- NA_character_
  }
  
  
  pairs <- unique(
    data.frame(
      
      pathway =
        as.character(
          raw$gs_name
        ),
      
      gene_id =
        as.character(
          raw$ensembl_gene
        ),
      
      stringsAsFactors =
        FALSE
    )
  )
  
  
  pairs <- pairs[
    !is.na(
      pairs$gene_id
    ) &
      pairs$gene_id != "",
    ,
    drop = FALSE
  ]
  
  
  raw_pathway_count <- length(
    unique(
      pairs$pathway
    )
  )
  
  
  raw_gene_count <- length(
    unique(
      pairs$gene_id
    )
  )
  
  
  pairs_tested <- pairs[
    pairs$gene_id %in%
      tested_gene_ids,
    ,
    drop = FALSE
  ]
  
  
  genes_tested <- unique(
    pairs_tested$gene_id
  )
  
  
  pathways <- split(
    pairs_tested$gene_id,
    pairs_tested$pathway
  )
  
  
  pathways <- lapply(
    pathways,
    unique
  )
  
  
  sizes_before <- vapply(
    pathways,
    length,
    integer(1)
  )
  
  
  MIN_SIZE <- 15
  MAX_SIZE <- 500
  
  
  keep <- (
    sizes_before >= MIN_SIZE &
      sizes_before <= MAX_SIZE
  )
  
  
  pathways <- pathways[
    keep
  ]
  
  
  sizes_after <- vapply(
    pathways,
    length,
    integer(1)
  )
  
  
  coverage <- (
    100 *
      length(
        genes_tested
      ) /
      length(
        tested_gene_ids
      )
  )
  
  
  cat(
    "MSigDB version:",
    paste(
      db_version,
      collapse = ", "
    ),
    "\n"
  )
  
  
  cat(
    "Raw pathways:",
    raw_pathway_count,
    "\n"
  )
  
  
  cat(
    "Unique mapped rat genes:",
    raw_gene_count,
    "\n"
  )
  
  
  cat(
    "Genes represented in edgeR universe:",
    length(
      genes_tested
    ),
    "\n"
  )
  
  
  cat(
    "Coverage:",
    round(
      coverage,
      2
    ),
    "%\n"
  )
  
  
  cat(
    "Pathways after size filter:",
    length(
      pathways
    ),
    "\n"
  )
  
  
  if (length(pathways) > 0) {
    
    cat(
      "Smallest pathway:",
      min(
        sizes_after
      ),
      "\n"
    )
    
    
    cat(
      "Largest pathway:",
      max(
        sizes_after
      ),
      "\n"
    )
  }
  
  
  list(
    
    label =
      collection_label,
    
    subcollection =
      subcollection_name,
    
    raw =
      raw,
    
    db_version =
      db_version,
    
    pairs =
      pairs,
    
    pairs_tested =
      pairs_tested,
    
    genes_tested =
      genes_tested,
    
    pathways =
      pathways,
    
    sizes =
      sizes_after,
    
    coverage =
      coverage,
    
    minSize =
      MIN_SIZE,
    
    maxSize =
      MAX_SIZE
  )
}


# ============================================================
# 8.8 LOAD REACTOME + KEGG
# ============================================================

reactome_collection <- load_collection(
  
  "Reactome",
  
  REACTOME_SUBCOLLECTION
)


kegg_collection <- load_collection(
  
  "KEGG_MEDICUS",
  
  KEGG_SUBCOLLECTION
)


# ============================================================
# 8.9 DATABASE VERSION CHECK
#
# A reconstrução local oficial está usando 2025.1.Hs.
# Se msigdbr mudar no futuro, queremos saber.
# ============================================================

EXPECTED_LOCAL_MSIGDB_VERSION <-
  "2025.1.Hs"


cat("\n========================================\n")
cat("=== DATABASE VERSION CHECK ===\n")
cat("========================================\n")


cat(
  "Reactome MSigDB version:",
  paste(
    reactome_collection$db_version,
    collapse = ", "
  ),
  "\n"
)


cat(
  "KEGG MSigDB version:",
  paste(
    kegg_collection$db_version,
    collapse = ", "
  ),
  "\n"
)


for (
  observed in list(
    reactome_collection$db_version,
    kegg_collection$db_version
  )
) {
  
  if (
    !all(
      is.na(
        observed
      )
    ) &&
    !EXPECTED_LOCAL_MSIGDB_VERSION %in%
    observed
  ) {
    
    warning(
      "This reconstruction was standardized on MSigDB ",
      EXPECTED_LOCAL_MSIGDB_VERSION,
      ", but the current database reports ",
      paste(
        observed,
        collapse = ", "
      )
    )
  }
}


# ============================================================
# 8.10 RANKING FUNCTION
# ============================================================

make_rank <- function(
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
  
  
  if (length(missing_cols) > 0) {
    
    stop(
      "Missing columns in ",
      contrast_name,
      ": ",
      paste(
        missing_cols,
        collapse = ", "
      )
    )
  }
  
  
  stat <- (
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
  
  
  names(stat) <-
    as.character(
      tab$gene_id
    )
  
  
  valid <- (
    is.finite(stat) &
      !is.na(
        names(stat)
      ) &
      names(stat) != ""
  )
  
  
  stat <- stat[
    valid
  ]
  
  
  if (
    anyDuplicated(
      names(stat)
    )
  ) {
    
    stop(
      "Duplicated gene IDs in ranking: ",
      contrast_name
    )
  }
  
  
  sort(
    stat,
    decreasing = TRUE
  )
}


# ============================================================
# 8.11 RANK AUDIT
# ============================================================

rank_audit <- do.call(
  
  rbind,
  
  lapply(
    required_contrasts,
    
    function(nm) {
      
      x <- make_rank(
        nm
      )
      
      
      tie_fraction <- (
        1 -
          length(
            unique(x)
          ) /
          length(x)
      )
      
      
      data.frame(
        
        contrast =
          nm,
        
        genes =
          length(x),
        
        tie_percent =
          100 *
          tie_fraction,
        
        stringsAsFactors =
          FALSE
      )
    }
  )
)


cat("\n========================================\n")
cat("=== RANK AUDIT ===\n")
cat("========================================\n")


print(
  rank_audit,
  row.names = FALSE
)


# ============================================================
# 8.12 GSEA FUNCTION
#
# nproc = 1
#
# Important:
# This avoids the previous serialize/node$con warnings.
#
# Tiny ranking ties may still produce a standard fgsea warning.
# We retain that warning rather than adding artificial jitter.
# ============================================================

run_collection_gsea <- function(
    collection_object,
    collection_seed
) {
  
  collection_results <- list()
  
  
  for (
    i in seq_along(
      required_contrasts
    )
  ) {
    
    contrast_name <-
      required_contrasts[i]
    
    
    cat("\n========================================\n")
    cat(
      collection_object$label,
      "GSEA:",
      contrast_name,
      "\n"
    )
    cat("========================================\n")
    
    
    ranks <- make_rank(
      contrast_name
    )
    
    
    tie_fraction <- (
      1 -
        length(
          unique(ranks)
        ) /
        length(ranks)
    )
    
    
    set.seed(
      collection_seed +
        i
    )
    
    
    fg <- fgsea::fgseaMultilevel(
      
      pathways =
        collection_object$pathways,
      
      stats =
        ranks,
      
      minSize =
        collection_object$minSize,
      
      maxSize =
        collection_object$maxSize,
      
      eps =
        0,
      
      nproc =
        1
    )
    
    
    fg <- as.data.frame(
      fg
    )
    
    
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
    
    
    fg$leadingEdge_label <- vapply(
      
      fg$leadingEdge,
      
      ids_to_labels,
      
      character(1)
    )
    
    
    fg$leadingEdge_n <- vapply(
      
      fg$leadingEdge,
      
      length,
      
      integer(1)
    )
    
    
    fg$leadingEdge <- NULL
    
    
    fg$contrast <-
      contrast_name
    
    
    fg$collection <-
      collection_object$label
    
    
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
    
    
    sig <- (
      !is.na(
        fg$padj
      ) &
        fg$padj < 0.05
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
      "Positive:",
      sum(
        sig &
          fg$NES > 0
      ),
      "\n"
    )
    
    
    cat(
      "Negative:",
      sum(
        sig &
          fg$NES < 0
      ),
      "\n"
    )
    
    
    collection_results[[
      contrast_name
    ]] <- list(
      
      ranks =
        ranks,
      
      table =
        fg,
      
      tie_fraction =
        tie_fraction
    )
  }
  
  
  collection_results
}


# ============================================================
# 8.13 RUN REACTOME
# ============================================================

reactome_results <- run_collection_gsea(
  
  reactome_collection,
  
  20261000
)


# ============================================================
# 8.14 RUN KEGG MEDICUS
# ============================================================

kegg_results <- run_collection_gsea(
  
  kegg_collection,
  
  20262000
)


# ============================================================
# 8.15 SUMMARY FUNCTION
# ============================================================

make_gsea_summary <- function(
    result_object,
    collection_name
) {
  
  out <- do.call(
    
    rbind,
    
    lapply(
      names(
        result_object
      ),
      
      function(nm) {
        
        x <- result_object[[
          nm
        ]]$table
        
        
        sig <- (
          !is.na(
            x$padj
          ) &
            x$padj < 0.05
        )
        
        
        data.frame(
          
          collection =
            collection_name,
          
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
            result_object[[
              nm
            ]]$tie_fraction,
          
          stringsAsFactors =
            FALSE
        )
      }
    )
  )
  
  
  rownames(out) <- NULL
  
  
  out
}


reactome_summary <- make_gsea_summary(
  reactome_results,
  "Reactome"
)


kegg_summary <- make_gsea_summary(
  kegg_results,
  "KEGG_MEDICUS"
)


gsea_summary <- rbind(
  reactome_summary,
  kegg_summary
)


cat("\n========================================\n")
cat("=== REACTOME + KEGG GSEA SUMMARY ===\n")
cat("========================================\n")


print(
  gsea_summary,
  row.names = FALSE
)


# ============================================================
# 8.16 EXPORT INDIVIDUAL GSEA TABLES
# ============================================================

for (
  nm in names(
    reactome_results
  )
) {
  
  write.csv(
    
    reactome_results[[
      nm
    ]]$table,
    
    file.path(
      outdir_step8,
      "Reactome",
      paste0(
        nm,
        "_Reactome_fgsea.csv"
      )
    ),
    
    row.names = FALSE
  )
}


for (
  nm in names(
    kegg_results
  )
) {
  
  write.csv(
    
    kegg_results[[
      nm
    ]]$table,
    
    file.path(
      outdir_step8,
      "KEGG_MEDICUS",
      paste0(
        nm,
        "_KEGG_MEDICUS_fgsea.csv"
      )
    ),
    
    row.names = FALSE
  )
}


# ============================================================
# 8.17 COMBINED TABLES
# ============================================================

reactome_all <- do.call(
  
  rbind,
  
  lapply(
    reactome_results,
    function(x) x$table
  )
)


kegg_all <- do.call(
  
  rbind,
  
  lapply(
    kegg_results,
    function(x) x$table
  )
)


rownames(
  reactome_all
) <- NULL


rownames(
  kegg_all
) <- NULL


write.csv(
  
  reactome_all,
  
  file.path(
    outdir_step8,
    "Reactome",
    "CKQN8P_Reactome_all_contrasts.csv"
  ),
  
  row.names = FALSE
)


write.csv(
  
  kegg_all,
  
  file.path(
    outdir_step8,
    "KEGG_MEDICUS",
    "CKQN8P_KEGG_MEDICUS_all_contrasts.csv"
  ),
  
  row.names = FALSE
)


write.table(
  
  gsea_summary,
  
  file.path(
    outdir_step8,
    "CKQN8P_Reactome_KEGG_summary.tsv"
  ),
  
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)


# ============================================================
# 8.18 C1-C5 DECOMPOSITION
# ============================================================

make_decomposition <- function(
    result_object
) {
  
  extract_cols <- function(
    contrast_name,
    nes_name,
    fdr_name
  ) {
    
    x <- result_object[[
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
  
  
  x1 <- extract_cols(
    "C1_DOX_in_shCT",
    "NES_C1",
    "FDR_C1"
  )
  
  
  x2 <- extract_cols(
    "C2_shBclaf1_vs_shCT_at_CT",
    "NES_C2",
    "FDR_C2"
  )
  
  
  x3 <- extract_cols(
    "C3_shBclaf1_vs_shCT_at_DOX",
    "NES_C3",
    "FDR_C3"
  )
  
  
  x4 <- extract_cols(
    "C4_DOX_in_shBclaf1",
    "NES_C4",
    "FDR_C4"
  )
  
  
  x5 <- extract_cols(
    "C5_interaction",
    "NES_C5",
    "FDR_C5"
  )
  
  
  z <- Reduce(
    
    function(a, b) {
      
      merge(
        a,
        b,
        by = "pathway",
        all = TRUE
      )
    },
    
    list(
      x1,
      x2,
      x3,
      x4,
      x5
    )
  )
  
  
  z$sig_C1 <- (
    !is.na(
      z$FDR_C1
    ) &
      z$FDR_C1 < 0.05
  )
  
  
  z$sig_C2 <- (
    !is.na(
      z$FDR_C2
    ) &
      z$FDR_C2 < 0.05
  )
  
  
  z$sig_C3 <- (
    !is.na(
      z$FDR_C3
    ) &
      z$FDR_C3 < 0.05
  )
  
  
  z$sig_C4 <- (
    !is.na(
      z$FDR_C4
    ) &
      z$FDR_C4 < 0.05
  )
  
  
  z$sig_C5 <- (
    !is.na(
      z$FDR_C5
    ) &
      z$FDR_C5 < 0.05
  )
  
  
  # descriptive only
  # NOT a formal interaction test
  
  z$delta_NES_C4_minus_C1 <- (
    z$NES_C4 -
      z$NES_C1
  )
  
  
  z <- z[
    order(
      z$FDR_C5,
      -abs(
        z$NES_C5
      ),
      na.last = TRUE
    ),
    ,
    drop = FALSE
  ]
  
  
  rownames(z) <- NULL
  
  
  z
}


reactome_decomposition <- make_decomposition(
  reactome_results
)


kegg_decomposition <- make_decomposition(
  kegg_results
)


# ============================================================
# 8.19 FORMAL C5 PATTERN CLASSIFICATION
#
# C5 significance determines interaction.
#
# C1/C4 are descriptive simple-effect context.
#
# Reversal is called ONLY when both C1 and C4 are significant.
# ============================================================

classify_C5 <- function(
    NES1,
    FDR1,
    NES4,
    FDR4,
    FDR5
) {
  
  sig1 <- (
    !is.na(FDR1) &&
      FDR1 < 0.05
  )
  
  
  sig4 <- (
    !is.na(FDR4) &&
      FDR4 < 0.05
  )
  
  
  sig5 <- (
    !is.na(FDR5) &&
      FDR5 < 0.05
  )
  
  
  if (!sig5) {
    
    return(
      "no_significant_interaction"
    )
  }
  
  
  if (
    !sig1 &&
    !sig4
  ) {
    
    return(
      "interaction_only_simple_effects_not_significant"
    )
  }
  
  
  if (
    sig1 &&
    !sig4
  ) {
    
    return(
      "significant_DOX_response_only_in_shCT"
    )
  }
  
  
  if (
    !sig1 &&
    sig4
  ) {
    
    return(
      "significant_DOX_response_only_in_shBclaf1"
    )
  }
  
  
  if (
    NES1 > 0 &&
    NES4 > 0
  ) {
    
    if (
      abs(NES4) >
      abs(NES1)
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
    NES1 < 0 &&
    NES4 < 0
  ) {
    
    if (
      abs(NES4) >
      abs(NES1)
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
  
  
  if (
    NES1 > 0 &&
    NES4 < 0
  ) {
    
    return(
      "significant_reversal_C1_positive_C4_negative"
    )
  }
  
  
  if (
    NES1 < 0 &&
    NES4 > 0
  ) {
    
    return(
      "significant_reversal_C1_negative_C4_positive"
    )
  }
  
  
  "unclassified"
}


add_C5_pattern <- function(x) {
  
  x$C5_pattern <- mapply(
    
    classify_C5,
    
    x$NES_C1,
    x$FDR_C1,
    
    x$NES_C4,
    x$FDR_C4,
    
    x$FDR_C5,
    
    USE.NAMES = FALSE
  )
  
  
  x
}


reactome_decomposition <- add_C5_pattern(
  reactome_decomposition
)


kegg_decomposition <- add_C5_pattern(
  kegg_decomposition
)


# ============================================================
# 8.20 C3 SIGNIFICANT PATHWAYS
# ============================================================

get_C3_sig <- function(
    result_object
) {
  
  x <- result_object[[
    "C3_shBclaf1_vs_shCT_at_DOX"
  ]]$table
  
  
  x <- x[
    !is.na(
      x$padj
    ) &
      x$padj < 0.05,
    ,
    drop = FALSE
  ]
  
  
  x <- x[
    order(
      x$padj,
      -abs(
        x$NES
      )
    ),
    ,
    drop = FALSE
  ]
  
  
  rownames(x) <- NULL
  
  
  x
}


reactome_C3_sig <- get_C3_sig(
  reactome_results
)


kegg_C3_sig <- get_C3_sig(
  kegg_results
)


cat("\n========================================\n")
cat("=== REACTOME C3 FDR < 0.05 ===\n")
cat("========================================\n")


cat(
  "Significant pathways:",
  nrow(
    reactome_C3_sig
  ),
  "\n"
)


cat(
  "Positive:",
  sum(
    reactome_C3_sig$NES > 0
  ),
  "\n"
)


cat(
  "Negative:",
  sum(
    reactome_C3_sig$NES < 0
  ),
  "\n"
)


print(
  
  head(
    reactome_C3_sig[
      ,
      c(
        "pathway",
        "size",
        "NES",
        "pval",
        "padj",
        "leadingEdge_n"
      ),
      drop = FALSE
    ],
    40
  ),
  
  row.names = FALSE
)


cat("\n========================================\n")
cat("=== KEGG C3 FDR < 0.05 ===\n")
cat("========================================\n")


cat(
  "Significant pathways:",
  nrow(
    kegg_C3_sig
  ),
  "\n"
)


cat(
  "Positive:",
  sum(
    kegg_C3_sig$NES > 0
  ),
  "\n"
)


cat(
  "Negative:",
  sum(
    kegg_C3_sig$NES < 0
  ),
  "\n"
)


print(
  
  head(
    kegg_C3_sig[
      ,
      c(
        "pathway",
        "size",
        "NES",
        "pval",
        "padj",
        "leadingEdge_n"
      ),
      drop = FALSE
    ],
    40
  ),
  
  row.names = FALSE
)


# ============================================================
# 8.21 C5 SIGNIFICANT PATHWAYS
# ============================================================

reactome_C5_sig <- reactome_decomposition[
  reactome_decomposition$sig_C5,
  ,
  drop = FALSE
]


kegg_C5_sig <- kegg_decomposition[
  kegg_decomposition$sig_C5,
  ,
  drop = FALSE
]


cat("\n========================================\n")
cat("=== REACTOME C5 SUMMARY ===\n")
cat("========================================\n")


cat(
  "Significant pathways:",
  nrow(
    reactome_C5_sig
  ),
  "\n"
)


print(
  
  head(
    reactome_C5_sig[
      ,
      c(
        "pathway",
        "NES_C1",
        "FDR_C1",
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
    30
  ),
  
  row.names = FALSE
)


cat("\n========================================\n")
cat("=== KEGG C5 SUMMARY ===\n")
cat("========================================\n")


cat(
  "Significant pathways:",
  nrow(
    kegg_C5_sig
  ),
  "\n"
)


print(
  
  head(
    kegg_C5_sig[
      ,
      c(
        "pathway",
        "NES_C1",
        "FDR_C1",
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
    30
  ),
  
  row.names = FALSE
)


# ============================================================
# 8.22 LEADING EDGES
# ============================================================

reactome_C3_leading <- reactome_C3_sig[
  ,
  intersect(
    c(
      "pathway",
      "NES",
      "padj",
      "leadingEdge_n",
      "leadingEdge_gene_id",
      "leadingEdge_label"
    ),
    names(
      reactome_C3_sig
    )
  ),
  drop = FALSE
]


kegg_C3_leading <- kegg_C3_sig[
  ,
  intersect(
    c(
      "pathway",
      "NES",
      "padj",
      "leadingEdge_n",
      "leadingEdge_gene_id",
      "leadingEdge_label"
    ),
    names(
      kegg_C3_sig
    )
  ),
  drop = FALSE
]


reactome_C5_original <- reactome_results[[
  "C5_interaction"
]]$table


kegg_C5_original <- kegg_results[[
  "C5_interaction"
]]$table


reactome_C5_leading <- reactome_C5_original[
  !is.na(
    reactome_C5_original$padj
  ) &
    reactome_C5_original$padj < 0.05,
  ,
  drop = FALSE
]


kegg_C5_leading <- kegg_C5_original[
  !is.na(
    kegg_C5_original$padj
  ) &
    kegg_C5_original$padj < 0.05,
  ,
  drop = FALSE
]


# ============================================================
# 8.23 C5 PATTERN COUNTS
# ============================================================

make_pattern_counts <- function(
    x,
    collection_name
) {
  
  z <- as.data.frame(
    table(
      x$C5_pattern
    ),
    stringsAsFactors = FALSE
  )
  
  
  names(z) <- c(
    "C5_pattern",
    "n_pathways"
  )
  
  
  z$collection <- rep(
    collection_name,
    nrow(z)
  )
  
  
  z <- z[
    order(
      -z$n_pathways
    ),
    ,
    drop = FALSE
  ]
  
  
  rownames(z) <- NULL
  
  
  z
}


reactome_C5_patterns <- make_pattern_counts(
  reactome_C5_sig,
  "Reactome"
)


kegg_C5_patterns <- make_pattern_counts(
  kegg_C5_sig,
  "KEGG_MEDICUS"
)


cat("\n========================================\n")
cat("=== C5 PATTERN COUNTS ===\n")
cat("========================================\n")


print(
  
  rbind(
    reactome_C5_patterns,
    kegg_C5_patterns
  ),
  
  row.names = FALSE
)


# ============================================================
# 8.24 C1 vs C4 CONCORDANCE
# ============================================================

calculate_concordance <- function(
    result_object,
    collection_name
) {
  
  c1 <- result_object[[
    "C1_DOX_in_shCT"
  ]]$table
  
  
  c4 <- result_object[[
    "C4_DOX_in_shBclaf1"
  ]]$table
  
  
  x <- merge(
    
    c1[
      ,
      c(
        "pathway",
        "NES",
        "padj"
      ),
      drop = FALSE
    ],
    
    c4[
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
        "_C1",
        "_C4"
      )
  )
  
  
  valid <- complete.cases(
    x$NES_C1,
    x$NES_C4
  )
  
  
  pearson <- cor(
    
    x$NES_C1[
      valid
    ],
    
    x$NES_C4[
      valid
    ],
    
    method =
      "pearson"
  )
  
  
  spearman <- cor(
    
    x$NES_C1[
      valid
    ],
    
    x$NES_C4[
      valid
    ],
    
    method =
      "spearman"
  )
  
  
  x$sig_C1 <- (
    !is.na(
      x$padj_C1
    ) &
      x$padj_C1 < 0.05
  )
  
  
  x$sig_C4 <- (
    !is.na(
      x$padj_C4
    ) &
      x$padj_C4 < 0.05
  )
  
  
  x$same_direction <- (
    sign(
      x$NES_C1
    ) ==
      sign(
        x$NES_C4
      )
  )
  
  
  both <- (
    x$sig_C1 &
      x$sig_C4
  )
  
  
  summary <- data.frame(
    
    collection =
      collection_name,
    
    pathways_in_common =
      sum(valid),
    
    pearson_C1_C4 =
      pearson,
    
    spearman_C1_C4 =
      spearman,
    
    significant_both =
      sum(both),
    
    same_direction_both =
      sum(
        both &
          x$same_direction
      ),
    
    opposite_direction_both =
      sum(
        both &
          !x$same_direction
      ),
    
    stringsAsFactors =
      FALSE
  )
  
  
  list(
    
    comparison =
      x,
    
    summary =
      summary
  )
}


reactome_concordance <- calculate_concordance(
  reactome_results,
  "Reactome"
)


kegg_concordance <- calculate_concordance(
  kegg_results,
  "KEGG_MEDICUS"
)


pathway_concordance_summary <- rbind(
  
  reactome_concordance$summary,
  
  kegg_concordance$summary
)


cat("\n========================================\n")
cat("=== PATHWAY DOX CONCORDANCE ===\n")
cat("========================================\n")


print(
  pathway_concordance_summary,
  row.names = FALSE
)


# ============================================================
# 8.25 PRIORITY BIOLOGICAL MODULES
#
# IMPORTANT CORRECTION:
#
# We do NOT use raw short strings such as:
#
# "RAC"
#
# because "RAC" can accidentally match strings such as:
#
# INTERACTIONS
#
# Instead, we assign pathways to explicit biological modules
# using more specific regular expressions.
#
# This is an interpretive filter only.
# It does NOT affect GSEA statistics.
# ============================================================

priority_module_patterns <- list(
  
  ECM_adhesion_cytoskeleton =
    paste(
      c(
        "EXTRACELLULAR_MATRIX",
        "(^|_)ECM(_|$)",
        "COLLAGEN",
        "INTEGRIN",
        "ITGA",
        "ADHES",
        "JUNCTION",
        "ACTIN",
        "CYTOSKELETON",
        "TALIN",
        "VINCULIN",
        "(^|_)FAK(_|$)",
        "RHOA",
        "RHOG",
        "CDC42",
        "RAC1",
        "RAC_SIGNALING",
        "CELL_MOTILITY",
        "LAMININ",
        "SYNDECAN"
      ),
      collapse = "|"
    ),
  
  
  mitochondrial_respiration =
    paste(
      c(
        "MITOCHONDR",
        "RESPIRATORY",
        "ELECTRON_TRANSFER",
        "OXIDATIVE_PHOSPHORYLATION",
        "COMPLEX_I",
        "COMPLEX_II",
        "COMPLEX_III",
        "COMPLEX_IV",
        "TCA",
        "CITRIC"
      ),
      collapse = "|"
    ),
  
  
  translation_ribosome =
    paste(
      c(
        "TRANSLATION",
        "RIBOSOM",
        "RRNA"
      ),
      collapse = "|"
    ),
  
  
  cell_cycle_DNA_damage =
    paste(
      c(
        "CELL_CYCLE",
        "MITOTIC",
        "DNA_REPAIR",
        "DNA_DAMAGE",
        "CHECKPOINT",
        "P53",
        "(^|_)ATR(_|$)",
        "(^|_)ATM(_|$)",
        "E2F"
      ),
      collapse = "|"
    ),
  
  
  metabolism_growth_signaling =
    paste(
      c(
        "GLYCOL",
        "GLUCOSE",
        "MTOR",
        "PI3K",
        "(^|_)AKT(_|$)",
        "MYC"
      ),
      collapse = "|"
    ),
  
  
  proteostasis_autophagy =
    paste(
      c(
        "AUTOPHAG",
        "LYSOSOM",
        "PROTEASOM",
        "UNFOLDED_PROTEIN",
        "ER_STRESS"
      ),
      collapse = "|"
    ),
  
  
  apoptosis_cell_death =
    paste(
      c(
        "APOPT",
        "CELL_DEATH"
      ),
      collapse = "|"
    ),
  
  
  TGF_hypoxia_angiogenesis =
    paste(
      c(
        "TGFB",
        "TGF_BETA",
        "HYPOX",
        "ANGIO"
      ),
      collapse = "|"
    ),
  
  
  muscle_contractile =
    paste(
      c(
        "MUSCLE",
        "MYOGEN",
        "CARDIAC",
        "CONTRACTION"
      ),
      collapse = "|"
    )
)


assign_priority_modules <- function(
    pathway
) {
  
  hits <- names(
    priority_module_patterns
  )[
    vapply(
      
      priority_module_patterns,
      
      function(pattern) {
        
        grepl(
          pattern,
          pathway,
          ignore.case = TRUE,
          perl = TRUE
        )
      },
      
      logical(1)
    )
  ]
  
  
  paste(
    hits,
    collapse = ";"
  )
}


extract_priority_safe <- function(
    x,
    collection_name,
    contrast_name
) {
  
  if (
    is.null(x)
  ) {
    
    return(
      data.frame()
    )
  }
  
  
  if (
    nrow(x) == 0
  ) {
    
    out <- x
    
    
    out$priority_module <-
      character(0)
    
    
    out$collection <-
      character(0)
    
    
    out$focus_contrast <-
      character(0)
    
    
    return(out)
  }
  
  
  modules <- vapply(
    
    x$pathway,
    
    assign_priority_modules,
    
    character(1)
  )
  
  
  keep <- (
    modules != ""
  )
  
  
  out <- x[
    keep,
    ,
    drop = FALSE
  ]
  
  
  if (
    nrow(out) == 0
  ) {
    
    out$priority_module <-
      character(0)
    
    
    out$collection <-
      character(0)
    
    
    out$focus_contrast <-
      character(0)
    
    
    return(out)
  }
  
  
  out$priority_module <-
    modules[
      keep
    ]
  
  
  out$collection <-
    rep(
      collection_name,
      nrow(out)
    )
  
  
  out$focus_contrast <-
    rep(
      contrast_name,
      nrow(out)
    )
  
  
  out
}


reactome_C3_priority <- extract_priority_safe(
  
  reactome_C3_sig,
  
  "Reactome",
  
  "C3"
)


kegg_C3_priority <- extract_priority_safe(
  
  kegg_C3_sig,
  
  "KEGG_MEDICUS",
  
  "C3"
)


reactome_C5_priority <- extract_priority_safe(
  
  reactome_C5_original[
    !is.na(
      reactome_C5_original$padj
    ) &
      reactome_C5_original$padj < 0.05,
    ,
    drop = FALSE
  ],
  
  "Reactome",
  
  "C5"
)


kegg_C5_priority <- extract_priority_safe(
  
  kegg_C5_original[
    !is.na(
      kegg_C5_original$padj
    ) &
      kegg_C5_original$padj < 0.05,
    ,
    drop = FALSE
  ],
  
  "KEGG_MEDICUS",
  
  "C5"
)


priority_list <- list(
  
  reactome_C3_priority,
  
  kegg_C3_priority,
  
  reactome_C5_priority,
  
  kegg_C5_priority
)


priority_list <- priority_list[
  vapply(
    priority_list,
    nrow,
    integer(1)
  ) > 0
]


if (
  length(priority_list) > 0
) {
  
  common_priority_cols <- Reduce(
    
    intersect,
    
    lapply(
      priority_list,
      names
    )
  )
  
  
  priority_all <- do.call(
    
    rbind,
    
    lapply(
      priority_list,
      
      function(x) {
        
        x[
          ,
          common_priority_cols,
          drop = FALSE
        ]
      }
    )
  )
  
  
  priority_all <- priority_all[
    order(
      priority_all$focus_contrast,
      priority_all$padj,
      -abs(
        priority_all$NES
      )
    ),
    ,
    drop = FALSE
  ]
  
  
  rownames(
    priority_all
  ) <- NULL
  
} else {
  
  priority_all <- data.frame()
}


cat("\n========================================\n")
cat("=== PRIORITY C3/C5 MODULES ===\n")
cat("========================================\n")


if (
  nrow(priority_all) > 0
) {
  
  priority_display_cols <- intersect(
    
    c(
      "collection",
      "focus_contrast",
      "priority_module",
      "pathway",
      "size",
      "NES",
      "padj",
      "leadingEdge_n"
    ),
    
    names(
      priority_all
    )
  )
  
  
  print(
    
    priority_all[
      ,
      priority_display_cols,
      drop = FALSE
    ],
    
    row.names = FALSE
  )
  
} else {
  
  cat(
    "No priority modules found.\n"
  )
}


# ============================================================
# 8.26 C3 CROSS-DATABASE INTEGRATION
# ============================================================

hallmark_C3_export <- hallmark_results[[
  "C3_shBclaf1_vs_shCT_at_DOX"
]]$table


hallmark_C3_export <- hallmark_C3_export[
  !is.na(
    hallmark_C3_export$padj
  ) &
    hallmark_C3_export$padj < 0.05,
  ,
  drop = FALSE
]


hallmark_C3_export$collection <- rep(
  "Hallmark",
  nrow(
    hallmark_C3_export
  )
)


reactome_C3_export <- reactome_C3_sig


reactome_C3_export$collection <- rep(
  "Reactome",
  nrow(
    reactome_C3_export
  )
)


kegg_C3_export <- kegg_C3_sig


kegg_C3_export$collection <- rep(
  "KEGG_MEDICUS",
  nrow(
    kegg_C3_export
  )
)


essential_cols <- c(
  "pathway",
  "pval",
  "padj",
  "ES",
  "NES",
  "size",
  "collection"
)


common_export_cols <- Reduce(
  
  intersect,
  
  list(
    essential_cols,
    names(
      hallmark_C3_export
    ),
    names(
      reactome_C3_export
    ),
    names(
      kegg_C3_export
    )
  )
)


C3_all_pathway_databases <- rbind(
  
  hallmark_C3_export[
    ,
    common_export_cols,
    drop = FALSE
  ],
  
  reactome_C3_export[
    ,
    common_export_cols,
    drop = FALSE
  ],
  
  kegg_C3_export[
    ,
    common_export_cols,
    drop = FALSE
  ]
)


C3_all_pathway_databases <- C3_all_pathway_databases[
  order(
    C3_all_pathway_databases$padj,
    -abs(
      C3_all_pathway_databases$NES
    )
  ),
  ,
  drop = FALSE
]


rownames(
  C3_all_pathway_databases
) <- NULL


cat("\n========================================\n")
cat("=== C3 CROSS-DATABASE SUMMARY ===\n")
cat("========================================\n")


cat(
  "Hallmark significant:",
  nrow(
    hallmark_C3_export
  ),
  "\n"
)


cat(
  "Reactome significant:",
  nrow(
    reactome_C3_export
  ),
  "\n"
)


cat(
  "KEGG significant:",
  nrow(
    kegg_C3_export
  ),
  "\n"
)


cat(
  "Total significant pathway records:",
  nrow(
    C3_all_pathway_databases
  ),
  "\n"
)


cat("\n========================================\n")
cat("=== TOP 40 C3 ACROSS DATABASES ===\n")
cat("========================================\n")


print(
  
  head(
    C3_all_pathway_databases[
      ,
      intersect(
        c(
          "collection",
          "pathway",
          "size",
          "NES",
          "pval",
          "padj"
        ),
        names(
          C3_all_pathway_databases
        )
      ),
      drop = FALSE
    ],
    40
  ),
  
  row.names = FALSE
)


# ============================================================
# 8.27 PLOTTING FUNCTION
# ============================================================

plot_top_pathways <- function(
    x,
    filename,
    title,
    n = 25
) {
  
  if (
    is.null(x) ||
    nrow(x) == 0
  ) {
    
    return(
      invisible(NULL)
    )
  }
  
  
  plot_data <- head(
    x,
    n
  )
  
  
  plot_data <- plot_data[
    order(
      plot_data$NES
    ),
    ,
    drop = FALSE
  ]
  
  
  png(
    
    filename,
    
    width = 2400,
    height = 2000,
    res = 200
  )
  
  
  par(
    mar = c(
      5,
      22,
      4,
      2
    )
  )
  
  
  barplot(
    
    plot_data$NES,
    
    names.arg =
      plot_data$pathway,
    
    horiz =
      TRUE,
    
    las =
      1,
    
    xlab =
      "NES",
    
    main =
      title,
    
    cex.names =
      0.55
  )
  
  
  abline(
    v = 0,
    lty = 2
  )
  
  
  dev.off()
}


# ============================================================
# 8.28 C3/C5 PLOTS
# ============================================================

plot_top_pathways(
  
  reactome_C3_sig,
  
  file.path(
    outdir_step8,
    "plots",
    "C3_top25_Reactome_NES.png"
  ),
  
  "C3 - Reactome\nshBclaf1_DOX vs shCT_DOX"
)


plot_top_pathways(
  
  kegg_C3_sig,
  
  file.path(
    outdir_step8,
    "plots",
    "C3_top25_KEGG_NES.png"
  ),
  
  "C3 - KEGG MEDICUS\nshBclaf1_DOX vs shCT_DOX"
)


plot_top_pathways(
  
  reactome_C5_original[
    !is.na(
      reactome_C5_original$padj
    ) &
      reactome_C5_original$padj < 0.05,
    ,
    drop = FALSE
  ],
  
  file.path(
    outdir_step8,
    "plots",
    "C5_top25_Reactome_NES.png"
  ),
  
  "C5 - Reactome interaction"
)


plot_top_pathways(
  
  kegg_C5_original[
    !is.na(
      kegg_C5_original$padj
    ) &
      kegg_C5_original$padj < 0.05,
    ,
    drop = FALSE
  ],
  
  file.path(
    outdir_step8,
    "plots",
    "C5_top25_KEGG_NES.png"
  ),
  
  "C5 - KEGG MEDICUS interaction"
)


# ============================================================
# 8.29 EXPORT C3
# ============================================================

write.csv(
  
  reactome_C3_sig,
  
  file.path(
    outdir_step8,
    "C3_focus",
    "C3_Reactome_FDR05.csv"
  ),
  
  row.names = FALSE
)


write.csv(
  
  kegg_C3_sig,
  
  file.path(
    outdir_step8,
    "C3_focus",
    "C3_KEGG_MEDICUS_FDR05.csv"
  ),
  
  row.names = FALSE
)


write.csv(
  
  reactome_C3_leading,
  
  file.path(
    outdir_step8,
    "C3_focus",
    "C3_Reactome_leading_edges.csv"
  ),
  
  row.names = FALSE
)


write.csv(
  
  kegg_C3_leading,
  
  file.path(
    outdir_step8,
    "C3_focus",
    "C3_KEGG_leading_edges.csv"
  ),
  
  row.names = FALSE
)


write.csv(
  
  C3_all_pathway_databases,
  
  file.path(
    outdir_step8,
    "C3_focus",
    "C3_Hallmark_Reactome_KEGG_all_significant.csv"
  ),
  
  row.names = FALSE
)


# ============================================================
# 8.30 EXPORT C5
# ============================================================

write.csv(
  
  reactome_decomposition,
  
  file.path(
    outdir_step8,
    "Reactome",
    "Reactome_all_contrasts_decomposition.csv"
  ),
  
  row.names = FALSE
)


write.csv(
  
  kegg_decomposition,
  
  file.path(
    outdir_step8,
    "KEGG_MEDICUS",
    "KEGG_all_contrasts_decomposition.csv"
  ),
  
  row.names = FALSE
)


write.csv(
  
  reactome_C5_sig,
  
  file.path(
    outdir_step8,
    "C5_focus",
    "C5_Reactome_FDR05_decomposition.csv"
  ),
  
  row.names = FALSE
)


write.csv(
  
  kegg_C5_sig,
  
  file.path(
    outdir_step8,
    "C5_focus",
    "C5_KEGG_FDR05_decomposition.csv"
  ),
  
  row.names = FALSE
)


write.csv(
  
  reactome_C5_leading,
  
  file.path(
    outdir_step8,
    "C5_focus",
    "C5_Reactome_leading_edges.csv"
  ),
  
  row.names = FALSE
)


write.csv(
  
  kegg_C5_leading,
  
  file.path(
    outdir_step8,
    "C5_focus",
    "C5_KEGG_leading_edges.csv"
  ),
  
  row.names = FALSE
)


write.table(
  
  rbind(
    reactome_C5_patterns,
    kegg_C5_patterns
  ),
  
  file.path(
    outdir_step8,
    "C5_focus",
    "C5_Reactome_KEGG_pattern_counts.tsv"
  ),
  
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)


# ============================================================
# 8.31 EXPORT PRIORITY MODULES
# ============================================================

write.csv(
  
  priority_all,
  
  file.path(
    outdir_step8,
    "C3_C5_priority_modules.csv"
  ),
  
  row.names = FALSE
)


# ============================================================
# 8.32 EXPORT CONCORDANCE
# ============================================================

write.csv(
  
  reactome_concordance$comparison,
  
  file.path(
    outdir_step8,
    "Reactome",
    "Reactome_C1_vs_C4_concordance.csv"
  ),
  
  row.names = FALSE
)


write.csv(
  
  kegg_concordance$comparison,
  
  file.path(
    outdir_step8,
    "KEGG_MEDICUS",
    "KEGG_C1_vs_C4_concordance.csv"
  ),
  
  row.names = FALSE
)


write.table(
  
  pathway_concordance_summary,
  
  file.path(
    outdir_step8,
    "Pathway_C1_vs_C4_concordance_summary.tsv"
  ),
  
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)


# ============================================================
# 8.33 PROVENANCE
# ============================================================

provenance <- data.frame(
  
  parameter = c(
    
    "analysis",
    
    "ranking",
    
    "species",
    
    "db_species",
    
    "MSigDB_Reactome",
    
    "MSigDB_KEGG",
    
    "Reactome_subcollection",
    
    "KEGG_subcollection",
    
    "msigdbr_version",
    
    "fgsea_version",
    
    "edgeR_universe",
    
    "minSize",
    
    "maxSize",
    
    "eps",
    
    "nproc",
    
    "Reactome_seed_base",
    
    "KEGG_seed_base",
    
    "primary_focus",
    
    "interaction_focus",
    
    "priority_module_method"
  ),
  
  value = c(
    
    "Reactome + KEGG MEDICUS fgseaMultilevel",
    
    "sign(logFC)*sqrt(F)",
    
    "Rattus norvegicus",
    
    "HS",
    
    paste(
      reactome_collection$db_version,
      collapse = ";"
    ),
    
    paste(
      kegg_collection$db_version,
      collapse = ";"
    ),
    
    REACTOME_SUBCOLLECTION,
    
    KEGG_SUBCOLLECTION,
    
    as.character(
      packageVersion(
        "msigdbr"
      )
    ),
    
    as.character(
      packageVersion(
        "fgsea"
      )
    ),
    
    length(
      tested_gene_ids
    ),
    
    15,
    
    500,
    
    0,
    
    1,
    
    20261000,
    
    20262000,
    
    "C3 = shBclaf1_DOX - shCT_DOX",
    
    paste0(
      "C5 = differential DOX response between ",
      "experimental backgrounds"
    ),
    
    "specific regex biological modules; descriptive only"
  ),
  
  stringsAsFactors = FALSE
)


write.table(
  
  provenance,
  
  file.path(
    outdir_step8,
    "CKQN8P_step8_provenance.tsv"
  ),
  
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)


# ============================================================
# 8.34 SAVE OBJECTS
# ============================================================

saveRDS(
  
  reactome_results,
  
  file.path(
    outdir_step8,
    "CKQN8P_Reactome_results.rds"
  )
)


saveRDS(
  
  kegg_results,
  
  file.path(
    outdir_step8,
    "CKQN8P_KEGG_results.rds"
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
    
    tested_gene_ids =
      tested_gene_ids,
    
    reactome_collection =
      reactome_collection,
    
    kegg_collection =
      kegg_collection,
    
    reactome_results =
      reactome_results,
    
    kegg_results =
      kegg_results,
    
    reactome_summary =
      reactome_summary,
    
    kegg_summary =
      kegg_summary,
    
    gsea_summary =
      gsea_summary,
    
    reactome_decomposition =
      reactome_decomposition,
    
    kegg_decomposition =
      kegg_decomposition,
    
    reactome_C3_sig =
      reactome_C3_sig,
    
    kegg_C3_sig =
      kegg_C3_sig,
    
    reactome_C5_sig =
      reactome_C5_sig,
    
    kegg_C5_sig =
      kegg_C5_sig,
    
    reactome_C3_leading =
      reactome_C3_leading,
    
    kegg_C3_leading =
      kegg_C3_leading,
    
    reactome_C5_leading =
      reactome_C5_leading,
    
    kegg_C5_leading =
      kegg_C5_leading,
    
    reactome_C5_patterns =
      reactome_C5_patterns,
    
    kegg_C5_patterns =
      kegg_C5_patterns,
    
    reactome_concordance =
      reactome_concordance,
    
    kegg_concordance =
      kegg_concordance,
    
    pathway_concordance_summary =
      pathway_concordance_summary,
    
    priority_all =
      priority_all,
    
    priority_module_patterns =
      priority_module_patterns,
    
    C3_all_pathway_databases =
      C3_all_pathway_databases,
    
    outdir_step8 =
      outdir_step8
    
  ),
  
  file.path(
    outdir_step8,
    "CKQN8P_step8_state.rds"
  )
)


# ============================================================
# 8.35 SESSION INFO
# ============================================================

writeLines(
  
  capture.output(
    sessionInfo()
  ),
  
  file.path(
    outdir_step8,
    "sessionInfo.txt"
  )
)


# ============================================================
# 8.36 FINAL SANITY CHECK
# ============================================================

cat("\n========================================\n")
cat("=== STEP 8 SANITY CHECK ===\n")
cat("========================================\n")


cat(
  "Reactome pathways:",
  length(
    reactome_collection$pathways
  ),
  "\n"
)


cat(
  "KEGG pathways:",
  length(
    kegg_collection$pathways
  ),
  "\n"
)


cat(
  "Reactome C3:",
  nrow(
    reactome_C3_sig
  ),
  "\n"
)


cat(
  "KEGG C3:",
  nrow(
    kegg_C3_sig
  ),
  "\n"
)


cat(
  "Reactome C5:",
  nrow(
    reactome_C5_sig
  ),
  "\n"
)


cat(
  "KEGG C5:",
  nrow(
    kegg_C5_sig
  ),
  "\n"
)


cat(
  "C3 cross-database records:",
  nrow(
    C3_all_pathway_databases
  ),
  "\n"
)


cat(
  "Priority records:",
  nrow(
    priority_all
  ),
  "\n"
)


# ============================================================
# 8.37 FINAL SUMMARY
# ============================================================

cat("\n========================================\n")
cat("=== STEP 8 SUMMARY ===\n")
cat("========================================\n")


cat(
  "MSigDB Reactome version:",
  paste(
    reactome_collection$db_version,
    collapse = ", "
  ),
  "\n"
)


cat(
  "MSigDB KEGG version:",
  paste(
    kegg_collection$db_version,
    collapse = ", "
  ),
  "\n"
)


cat("\nREACTOME\n")


cat(
  "Genes represented:",
  length(
    reactome_collection$genes_tested
  ),
  "\n"
)


cat(
  "Coverage:",
  round(
    reactome_collection$coverage,
    2
  ),
  "%\n"
)


cat(
  "Pathways analyzed:",
  length(
    reactome_collection$pathways
  ),
  "\n"
)


cat(
  "C3 significant:",
  nrow(
    reactome_C3_sig
  ),
  "\n"
)


cat(
  "C5 significant:",
  nrow(
    reactome_C5_sig
  ),
  "\n"
)


cat("\nKEGG MEDICUS\n")


cat(
  "Genes represented:",
  length(
    kegg_collection$genes_tested
  ),
  "\n"
)


cat(
  "Coverage:",
  round(
    kegg_collection$coverage,
    2
  ),
  "%\n"
)


cat(
  "Pathways analyzed:",
  length(
    kegg_collection$pathways
  ),
  "\n"
)


cat(
  "C3 significant:",
  nrow(
    kegg_C3_sig
  ),
  "\n"
)


cat(
  "C5 significant:",
  nrow(
    kegg_C5_sig
  ),
  "\n"
)


cat("\nC3 CROSS-DATABASE\n")


cat(
  "Hallmark:",
  nrow(
    hallmark_C3_export
  ),
  "\n"
)


cat(
  "Reactome:",
  nrow(
    reactome_C3_export
  ),
  "\n"
)


cat(
  "KEGG:",
  nrow(
    kegg_C3_export
  ),
  "\n"
)


cat(
  "Total:",
  nrow(
    C3_all_pathway_databases
  ),
  "\n"
)


cat("\nC1 vs C4 CONCORDANCE\n")


print(
  pathway_concordance_summary,
  row.names = FALSE
)


cat(
  "\nPriority module records:",
  nrow(
    priority_all
  ),
  "\n"
)


cat(
  "\nOutput directory:",
  outdir_step8,
  "\n"
)


cat(
  "\nState file:\n",
  file.path(
    outdir_step8,
    "CKQN8P_step8_state.rds"
  ),
  "\n"
)