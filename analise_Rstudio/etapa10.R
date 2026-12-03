# ============================================================
# CKQN8P - ETAPA 10
# FINAL MECHANISTIC SYNTHESIS
#
# Redução de redundância + integração:
#
# - GSEA
# - ssGSEA
# - Hallmark
# - Reactome
# - KEGG MEDICUS
# - C2
# - C3
# - C5
# - leading-edge genes
# - sobreposição gênica
#
# Objetivo principal:
#
# reduzir os pathways robustos de C3 a um conjunto pequeno
# de programas mecanísticos não redundantes.
#
# C3:
# shBclaf1_DOX - shCT_DOX
#
# C5:
# (shBclaf1_DOX - shBclaf1_CT)
# -
# (shCT_DOX - shCT_CT)
#
# IMPORTANTE:
#
# constructo está perfeitamente confundido com Mycoplasma.
#
# Portanto:
#
# C3 = diferença entre backgrounds experimentais sob DOX
#
# e NÃO efeito causal puro de Bclaf1.
#
# INPUT:
#
# step8_Reactome_KEGG/
# CKQN8P_step8_state.rds
#
# step9_pathway_activity/
# CKQN8P_step9_state.rds
#
# OUTPUT:
#
# step10_final_synthesis/
#
# ============================================================


# ============================================================
# 10.0 WORKING DIRECTORY
# ============================================================

setwd(
  "C:/Users/arthu/Downloads/Biofísica_lab_Transcriptômica/analise_Rstudio"
)


cat("\n========================================\n")
cat("CKQN8P - ETAPA 10\n")
cat("FINAL MECHANISTIC SYNTHESIS\n")
cat("========================================\n")


cat(
  "Working directory:",
  getwd(),
  "\n"
)


# ============================================================
# 10.1 OPTIONAL PLOTTING PACKAGE
# ============================================================

if (!requireNamespace(
  "pheatmap",
  quietly = TRUE
)) {
  
  install.packages(
    "pheatmap",
    repos = "https://cloud.r-project.org"
  )
}


# ============================================================
# 10.2 LOAD STEP 8 + STEP 9 STATES
#
# Lemos explicitamente do disco para evitar objetos antigos
# presentes na sessão atual.
# ============================================================

step8_file <- file.path(
  getwd(),
  "step8_Reactome_KEGG",
  "CKQN8P_step8_state.rds"
)


step9_file <- file.path(
  getwd(),
  "step9_pathway_activity",
  "CKQN8P_step9_state.rds"
)


if (!file.exists(step8_file)) {
  
  stop(
    "Step 8 state not found:\n",
    step8_file
  )
}


if (!file.exists(step9_file)) {
  
  stop(
    "Step 9 state not found:\n",
    step9_file
  )
}


step8 <- readRDS(
  step8_file
)


step9 <- readRDS(
  step9_file
)


# ============================================================
# 10.3 RECOVER OBJECTS
# ============================================================

meta <-
  step9$meta


dge <-
  step9$dge


results <-
  step9$results


ssgsea_scores <-
  step9$ssgsea_scores


pathway_results <-
  step9$pathway_results


all_pathways <-
  step9$all_pathways


pathway_collection <-
  step9$pathway_collection


hallmark_results <-
  step8$hallmark_results


reactome_results <-
  step8$reactome_results


kegg_results <-
  step8$kegg_results


if (!is.null(
  step9$BCLAF1_ID
)) {
  
  BCLAF1_ID <-
    step9$BCLAF1_ID
  
} else {
  
  BCLAF1_ID <-
    "ENSRNOG00000058050"
}


# ============================================================
# 10.4 VALIDATE INPUT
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
    names(
      pathway_results
    )
  )
) {
  
  stop(
    "Missing pathway-level contrasts from Step 9."
  )
}


if (
  nrow(
    ssgsea_scores
  ) != 1059
) {
  
  warning(
    "Expected 1,059 ssGSEA pathways; found ",
    nrow(
      ssgsea_scores
    )
  )
}


if (
  ncol(
    ssgsea_scores
  ) != 16
) {
  
  stop(
    "Expected 16 ssGSEA samples."
  )
}


cat("\n========================================\n")
cat("=== INPUT VALIDATION ===\n")
cat("========================================\n")


cat(
  "Samples:",
  ncol(
    ssgsea_scores
  ),
  "\n"
)


cat(
  "Pathways:",
  nrow(
    ssgsea_scores
  ),
  "\n"
)


cat(
  "Gene universe:",
  nrow(
    dge
  ),
  "\n"
)


cat(
  "Pathway collections:\n"
)


print(
  table(
    pathway_collection$collection
  )
)


# ============================================================
# 10.5 OUTPUT DIRECTORIES
# ============================================================

outdir_step10 <- file.path(
  getwd(),
  "step10_final_synthesis"
)


dir.create(
  outdir_step10,
  recursive = TRUE,
  showWarnings = FALSE
)


subdirs <- c(
  "tables",
  "plots",
  "researcher",
  "audit"
)


for (x in subdirs) {
  
  dir.create(
    file.path(
      outdir_step10,
      x
    ),
    recursive = TRUE,
    showWarnings = FALSE
  )
}


# ============================================================
# 10.6 GENE NAME MAP
# ============================================================

gene_name_map <- setNames(
  as.character(
    dge$genes$gene_name
  ),
  as.character(
    dge$genes$gene_id
  )
)


gene_ids_to_names <- function(ids) {
  
  x <- unname(
    gene_name_map[
      ids
    ]
  )
  
  
  bad <- (
    is.na(x) |
      x == ""
  )
  
  
  x[
    bad
  ] <- ids[
    bad
  ]
  
  
  x
}


# ============================================================
# 10.7 GSEA TABLE EXTRACTOR
# ============================================================

extract_gsea <- function(
    result_object,
    contrast_name,
    collection_name
) {
  
  x <- result_object[[
    contrast_name
  ]]$table
  
  
  if (
    !"leadingEdge_gene_id" %in%
    names(x)
  ) {
    
    x$leadingEdge_gene_id <-
      NA_character_
  }
  
  
  if (
    !"leadingEdge_label" %in%
    names(x)
  ) {
    
    x$leadingEdge_label <-
      NA_character_
  }
  
  
  data.frame(
    
    pathway =
      as.character(
        x$pathway
      ),
    
    collection =
      collection_name,
    
    GSEA_ES =
      x$ES,
    
    GSEA_NES =
      x$NES,
    
    GSEA_p =
      x$pval,
    
    GSEA_FDR =
      x$padj,
    
    pathway_size_GSEA =
      x$size,
    
    leadingEdge_gene_id =
      as.character(
        x$leadingEdge_gene_id
      ),
    
    leadingEdge_label =
      as.character(
        x$leadingEdge_label
      ),
    
    stringsAsFactors =
      FALSE
  )
}


# ============================================================
# 10.8 COMBINE GSEA COLLECTIONS
# ============================================================

get_gsea_contrast <- function(
    contrast_name
) {
  
  rbind(
    
    extract_gsea(
      hallmark_results,
      contrast_name,
      "Hallmark"
    ),
    
    extract_gsea(
      reactome_results,
      contrast_name,
      "Reactome"
    ),
    
    extract_gsea(
      kegg_results,
      contrast_name,
      "KEGG_MEDICUS"
    )
  )
}


# ============================================================
# 10.9 ssGSEA TABLE EXTRACTOR
# ============================================================

extract_ssgsea <- function(
    contrast_name
) {
  
  x <- pathway_results[[
    contrast_name
  ]]
  
  
  keep_cols <- c(
    
    "pathway",
    "collection",
    
    "delta_score",
    
    "t",
    "P.Value",
    
    "FDR_global",
    
    "FDR_within_collection",
    
    "mean_shCT_CT",
    "sd_shCT_CT",
    
    "mean_shCT_DOX",
    "sd_shCT_DOX",
    
    "mean_shBclaf1_CT",
    "sd_shBclaf1_CT",
    
    "mean_shBclaf1_DOX",
    "sd_shBclaf1_DOX"
  )
  
  
  keep_cols <- intersect(
    keep_cols,
    names(x)
  )
  
  
  x[
    ,
    keep_cols,
    drop = FALSE
  ]
}


# ============================================================
# 10.10 BUILD CROSS-METHOD TABLE
#
# Robust primary definition:
#
# GSEA FDR < 0.05
# +
# ssGSEA/limma FDR < 0.05
# +
# same direction
#
# This is NOT independent replication.
# Both methods use the same RNA-seq data.
#
# It is internal cross-method consistency.
# ============================================================

build_crossmethod <- function(
    contrast_name
) {
  
  gsea <- get_gsea_contrast(
    contrast_name
  )
  
  
  ssgsea <- extract_ssgsea(
    contrast_name
  )
  
  
  x <- merge(
    
    ssgsea,
    
    gsea,
    
    by = c(
      "pathway",
      "collection"
    ),
    
    all = FALSE
  )
  
  
  x$sig_GSEA <- (
    !is.na(
      x$GSEA_FDR
    ) &
      x$GSEA_FDR < 0.05
  )
  
  
  x$sig_ssGSEA <- (
    !is.na(
      x$FDR_within_collection
    ) &
      x$FDR_within_collection < 0.05
  )
  
  
  x$same_direction <- (
    sign(
      x$delta_score
    ) ==
      sign(
        x$GSEA_NES
      )
  )
  
  
  x$sig_both <- (
    x$sig_GSEA &
      x$sig_ssGSEA
  )
  
  
  x$robust_concordant <- (
    x$sig_both &
      x$same_direction
  )
  
  
  x$conservative_FDR <- pmax(
    
    x$GSEA_FDR,
    
    x$FDR_within_collection,
    
    na.rm = FALSE
  )
  
  
  x$evidence_score <- (
    -log10(
      pmax(
        x$conservative_FDR,
        1e-300
      )
    )
  )
  
  
  x
}


crossmethod <- lapply(
  required_contrasts,
  build_crossmethod
)


names(
  crossmethod
) <- required_contrasts


# ============================================================
# 10.11 CROSS-METHOD AUDIT
# ============================================================

crossmethod_audit <- do.call(
  
  rbind,
  
  lapply(
    
    names(
      crossmethod
    ),
    
    function(nm) {
      
      x <- crossmethod[[
        nm
      ]]
      
      
      do.call(
        
        rbind,
        
        lapply(
          
          c(
            "Hallmark",
            "Reactome",
            "KEGG_MEDICUS"
          ),
          
          function(coll) {
            
            y <- x[
              x$collection ==
                coll,
              ,
              drop = FALSE
            ]
            
            
            data.frame(
              
              contrast =
                nm,
              
              collection =
                coll,
              
              pathways =
                nrow(y),
              
              GSEA_FDR05 =
                sum(
                  y$sig_GSEA
                ),
              
              ssGSEA_FDR05 =
                sum(
                  y$sig_ssGSEA
                ),
              
              significant_both =
                sum(
                  y$sig_both
                ),
              
              robust_same_direction =
                sum(
                  y$robust_concordant
                ),
              
              opposite_direction_both =
                sum(
                  y$sig_both &
                    !y$same_direction
                ),
              
              stringsAsFactors =
                FALSE
            )
          }
        )
      )
    }
  )
)


rownames(
  crossmethod_audit
) <- NULL


cat("\n========================================\n")
cat("=== CROSS-METHOD AUDIT ===\n")
cat("========================================\n")


print(
  crossmethod_audit,
  row.names = FALSE
)


# ============================================================
# 10.12 PRIMARY C3 CONSENSUS
# ============================================================

C3_core <- crossmethod[[
  "C3_shBclaf1_vs_shCT_at_DOX"
]]


C3_core <- C3_core[
  C3_core$robust_concordant,
  ,
  drop = FALSE
]


C3_core$C3_direction <- ifelse(
  
  C3_core$delta_score > 0,
  
  "higher_in_shBclaf1_DOX",
  
  "lower_in_shBclaf1_DOX"
)


C3_core <- C3_core[
  order(
    C3_core$conservative_FDR,
    -abs(
      C3_core$GSEA_NES
    )
  ),
  ,
  drop = FALSE
]


rownames(
  C3_core
) <- NULL


cat("\n========================================\n")
cat("=== C3 ROBUST CROSS-METHOD CORE ===\n")
cat("========================================\n")


cat(
  "Total robust pathways:",
  nrow(
    C3_core
  ),
  "\n"
)


print(
  table(
    C3_core$collection
  )
)


cat(
  "\nHigher in shBclaf1_DOX:",
  sum(
    C3_core$delta_score > 0
  ),
  "\n"
)


cat(
  "Lower in shBclaf1_DOX:",
  sum(
    C3_core$delta_score < 0
  ),
  "\n"
)


# Expected from Step 9:
#
# Hallmark 19
# Reactome 99
# KEGG 7
#
# total = 125


# ============================================================
# 10.13 C5 CONSENSUS SUPPORT
#
# C5 formal GSEA remains the primary pathway-level
# interaction inference.
#
# Cross-method concordance is supplementary.
# ============================================================

C5_core <- crossmethod[[
  "C5_interaction"
]]


C5_core <- C5_core[
  C5_core$robust_concordant,
  ,
  drop = FALSE
]


C5_core$C5_direction <- ifelse(
  
  C5_core$delta_score > 0,
  
  "positive_interaction",
  
  "negative_interaction"
)


C5_core <- C5_core[
  order(
    C5_core$conservative_FDR,
    -abs(
      C5_core$GSEA_NES
    )
  ),
  ,
  drop = FALSE
]


rownames(
  C5_core
) <- NULL


cat("\n========================================\n")
cat("=== C5 CROSS-METHOD SUPPORT ===\n")
cat("========================================\n")


cat(
  "Robust concordant C5 pathways:",
  nrow(
    C5_core
  ),
  "\n"
)


print(
  table(
    C5_core$collection
  )
)


# ============================================================
# 10.14 ADD C2 + C5 CONTEXT TO C3
#
# This addresses an important biological question:
#
# For a pathway that differs under DOX (C3),
# is that pathway:
#
# A) already different at baseline (C2)?
#
# B) showing a formal differential DOX response (C5)?
#
# C) both?
#
# D) neither at pathway-level significance?
#
# ============================================================

C2_context <- crossmethod[[
  "C2_shBclaf1_vs_shCT_at_CT"
]]


C2_context <- C2_context[
  ,
  c(
    "pathway",
    "collection",
    "GSEA_NES",
    "GSEA_FDR",
    "FDR_within_collection",
    "delta_score",
    "robust_concordant"
  ),
  drop = FALSE
]


names(
  C2_context
)[
  names(
    C2_context
  ) != "pathway" &
    names(
      C2_context
    ) != "collection"
] <- paste0(
  
  "C2_",
  
  names(
    C2_context
  )[
    names(
      C2_context
    ) != "pathway" &
      names(
        C2_context
      ) != "collection"
  ]
)


C5_context <- crossmethod[[
  "C5_interaction"
]]


C5_context <- C5_context[
  ,
  c(
    "pathway",
    "collection",
    "GSEA_NES",
    "GSEA_FDR",
    "FDR_within_collection",
    "delta_score",
    "same_direction",
    "robust_concordant"
  ),
  drop = FALSE
]


names(
  C5_context
)[
  names(
    C5_context
  ) != "pathway" &
    names(
      C5_context
    ) != "collection"
] <- paste0(
  
  "C5_",
  
  names(
    C5_context
  )[
    names(
      C5_context
    ) != "pathway" &
      names(
        C5_context
      ) != "collection"
  ]
)


C3_context <- merge(
  
  C3_core,
  
  C2_context,
  
  by = c(
    "pathway",
    "collection"
  ),
  
  all.x = TRUE
)


C3_context <- merge(
  
  C3_context,
  
  C5_context,
  
  by = c(
    "pathway",
    "collection"
  ),
  
  all.x = TRUE
)


C3_context$C2_GSEA_sig <- (
  !is.na(
    C3_context$C2_GSEA_FDR
  ) &
    C3_context$C2_GSEA_FDR < 0.05
)


C3_context$C5_GSEA_sig <- (
  !is.na(
    C3_context$C5_GSEA_FDR
  ) &
    C3_context$C5_GSEA_FDR < 0.05
)


C3_context$C2_crossmethod_support <- (
  !is.na(
    C3_context$C2_robust_concordant
  ) &
    C3_context$C2_robust_concordant
)


C3_context$C5_crossmethod_support <- (
  !is.na(
    C3_context$C5_robust_concordant
  ) &
    C3_context$C5_robust_concordant
)


# ============================================================
# 10.15 C3 BIOLOGICAL CONTEXT CLASS
# ============================================================

C3_context$context_class <- ifelse(
  
  C3_context$C2_GSEA_sig &
    C3_context$C5_GSEA_sig,
  
  "baseline_difference_plus_DOX_interaction",
  
  ifelse(
    
    !C3_context$C2_GSEA_sig &
      C3_context$C5_GSEA_sig,
    
    "DOX_interaction_supported",
    
    ifelse(
      
      C3_context$C2_GSEA_sig &
        !C3_context$C5_GSEA_sig,
      
      "persistent_background_difference_without_pathway_C5",
      
      "C3_difference_without_C2_or_C5_pathway_support"
    )
  )
)


cat("\n========================================\n")
cat("=== C3 CONTEXT CLASSIFICATION ===\n")
cat("========================================\n")


print(
  sort(
    table(
      C3_context$context_class
    ),
    decreasing = TRUE
  )
)


# ============================================================
# 10.16 BROAD BIOLOGICAL MODULE DEFINITIONS
#
# These labels are interpretive summaries.
#
# Statistics remain attached to the original pathways.
# ============================================================

module_patterns <- list(
  
  ECM_adhesion_cytoskeleton =
    paste(
      c(
        "EPITHELIAL_MESENCHYMAL",
        "EXTRACELLULAR_MATRIX",
        "(^|_)ECM(_|$)",
        "COLLAGEN",
        "INTEGRIN",
        "ITGA",
        "LAMININ",
        "SYNDECAN",
        "ADHES",
        "APICAL_JUNCTION",
        "CELL_JUNCTION",
        "ACTIN",
        "CYTOSKELETON",
        "TALIN",
        "VINCULIN",
        "(^|_)FAK(_|$)",
        "RHOA",
        "RHOG",
        "RAC1",
        "RAC_SIGNALING",
        "CDC42",
        "CELL_MOTILITY"
      ),
      collapse = "|"
    ),
  
  
  muscle_contractile =
    paste(
      c(
        "MYOGENESIS",
        "MUSCLE",
        "CONTRACTION",
        "CARDIAC",
        "DYSTROPHIN"
      ),
      collapse = "|"
    ),
  
  
  translation_RNA_ribosome =
    paste(
      c(
        "TRANSLATION",
        "RIBOSOM",
        "RRNA",
        "TRNA",
        "RNA_PROCESS",
        "MRNA",
        "RNA_EXPORT",
        "AMINOACYLATION"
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
  
  
  cell_cycle_DNA_damage =
    paste(
      c(
        "E2F",
        "CELL_CYCLE",
        "MITOTIC",
        "SPINDLE",
        "DNA_REPAIR",
        "DNA_DAMAGE",
        "CHECKPOINT",
        "NER",
        "P53",
        "(^|_)ATR(_|$)",
        "(^|_)ATM(_|$)"
      ),
      collapse = "|"
    ),
  
  
  growth_metabolism_MYC =
    paste(
      c(
        "MYC",
        "GLYCOL",
        "GLUCOSE",
        "MTOR",
        "PI3K",
        "(^|_)AKT(_|$)",
        "KRAS"
      ),
      collapse = "|"
    ),
  
  
  TGF_hypoxia_angiogenesis =
    paste(
      c(
        "TGFB",
        "TGF_BETA",
        "BMP",
        "HYPOX",
        "ANGIO"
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
  
  
  immune_inflammatory =
    paste(
      c(
        "TNFA",
        "NFKB",
        "INFLAMMAT",
        "INTERFERON",
        "IMMUNE",
        "INTERLEUKIN",
        "(^|_)IL[0-9]",
        "JAK_STAT",
        "COMPLEMENT"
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
    )
)


module_order <- names(
  module_patterns
)


assign_all_modules <- function(
    pathway
) {
  
  hit <- module_order[
    vapply(
      
      module_patterns,
      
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
  
  
  if (
    length(hit) == 0
  ) {
    
    return(
      "other"
    )
  }
  
  
  paste(
    hit,
    collapse = ";"
  )
}


assign_primary_module <- function(
    pathway
) {
  
  hit <- module_order[
    vapply(
      
      module_patterns,
      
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
  
  
  if (
    length(hit) == 0
  ) {
    
    return(
      "other"
    )
  }
  
  
  hit[1]
}


C3_context$all_modules <- vapply(
  
  C3_context$pathway,
  
  assign_all_modules,
  
  character(1)
)


C3_context$primary_module <- vapply(
  
  C3_context$pathway,
  
  assign_primary_module,
  
  character(1)
)


# ============================================================
# 10.17 LEADING EDGE PARSER
# ============================================================

parse_gene_string <- function(x) {
  
  if (
    length(x) == 0 ||
    is.na(x) ||
    x == ""
  ) {
    
    return(
      character(0)
    )
  }
  
  
  unique(
    strsplit(
      x,
      ";",
      fixed = TRUE
    )[[1]]
  )
}


# ============================================================
# 10.18 REDUNDANCY GENE SETS
#
# Primary:
# GSEA leading edge
#
# Fallback:
# full pathway membership
#
# Leading edge is contrast-specific and therefore preferred
# for redundancy reduction.
# ============================================================

C3_context$pathway_key <- paste(
  C3_context$collection,
  C3_context$pathway,
  sep = "||"
)


redundancy_gene_sets <- vector(
  "list",
  nrow(
    C3_context
  )
)


names(
  redundancy_gene_sets
) <- C3_context$pathway_key


for (
  i in seq_len(
    nrow(
      C3_context
    )
  )
) {
  
  le <- parse_gene_string(
    C3_context$leadingEdge_gene_id[i]
  )
  
  
  if (
    length(le) >= 3
  ) {
    
    genes <- le
    
  } else {
    
    genes <- all_pathways[[
      C3_context$pathway[i]
    ]]
    
    
    if (
      is.null(genes)
    ) {
      
      genes <- character(0)
    }
  }
  
  
  redundancy_gene_sets[[
    C3_context$pathway_key[i]
  ]] <- unique(
    genes
  )
}


C3_context$redundancy_gene_n <- vapply(
  
  C3_context$pathway_key,
  
  function(k) {
    
    length(
      redundancy_gene_sets[[
        k
      ]]
    )
  },
  
  integer(1)
)


# ============================================================
# 10.19 JACCARD FUNCTION
# ============================================================

jaccard_similarity <- function(
    a,
    b
) {
  
  if (
    length(a) == 0 &&
    length(b) == 0
  ) {
    
    return(0)
  }
  
  
  union_n <- length(
    union(
      a,
      b
    )
  )
  
  
  if (
    union_n == 0
  ) {
    
    return(0)
  }
  
  
  length(
    intersect(
      a,
      b
    )
  ) /
    union_n
}


make_jaccard_matrix <- function(
    keys
) {
  
  n <- length(
    keys
  )
  
  
  sim <- matrix(
    0,
    nrow = n,
    ncol = n
  )
  
  
  rownames(
    sim
  ) <- keys
  
  
  colnames(
    sim
  ) <- keys
  
  
  diag(
    sim
  ) <- 1
  
  
  if (
    n >= 2
  ) {
    
    for (
      i in seq_len(
        n - 1
      )
    ) {
      
      for (
        j in seq(
          i + 1,
          n
        )
      ) {
        
        s <- jaccard_similarity(
          
          redundancy_gene_sets[[
            keys[i]
          ]],
          
          redundancy_gene_sets[[
            keys[j]
          ]]
        )
        
        
        sim[i, j] <- s
        
        sim[j, i] <- s
      }
    }
  }
  
  
  sim
}


# ============================================================
# 10.20 CLUSTER ONE DIRECTION
#
# Complete linkage:
#
# avoids large "chain" clusters produced by simple connected
# components.
#
# Primary Jaccard threshold = 0.25
#
# Meaning:
# members of the cluster must remain relatively similar in
# leading-edge gene composition.
# ============================================================

cluster_direction <- function(
    x,
    similarity_threshold = 0.25,
    prefix = "CL"
) {
  
  if (
    nrow(x) == 0
  ) {
    
    return(
      character(0)
    )
  }
  
  
  if (
    nrow(x) == 1
  ) {
    
    return(
      setNames(
        paste0(
          prefix,
          "_001"
        ),
        x$pathway_key
      )
    )
  }
  
  
  sim <- make_jaccard_matrix(
    x$pathway_key
  )
  
  
  distance <- as.dist(
    1 -
      sim
  )
  
  
  hc <- hclust(
    distance,
    method = "complete"
  )
  
  
  raw_cluster <- cutree(
    hc,
    h = (
      1 -
        similarity_threshold
    )
  )
  
  
  # rank clusters by strongest conservative evidence
  
  cluster_score <- tapply(
    
    x$evidence_score[
      match(
        names(
          raw_cluster
        ),
        x$pathway_key
      )
    ],
    
    raw_cluster,
    
    max,
    
    na.rm = TRUE
  )
  
  
  ordered_cluster_ids <- names(
    sort(
      cluster_score,
      decreasing = TRUE
    )
  )
  
  
  clean_id <- setNames(
    
    sprintf(
      "%s_%03d",
      prefix,
      seq_along(
        ordered_cluster_ids
      )
    ),
    
    ordered_cluster_ids
  )
  
  
  setNames(
    
    unname(
      clean_id[
        as.character(
          raw_cluster
        )
      ]
    ),
    
    names(
      raw_cluster
    )
  )
}


# ============================================================
# 10.21 CLUSTER SENSITIVITY ANALYSIS
#
# We do not want the choice of Jaccard threshold to remain
# invisible.
#
# Compare:
#
# 0.15
# 0.25 primary
# 0.35
# ============================================================

cluster_sensitivity <- data.frame()


for (
  threshold in c(
    0.15,
    0.25,
    0.35
  )
) {
  
  up <- C3_context[
    C3_context$C3_direction ==
      "higher_in_shBclaf1_DOX",
    ,
    drop = FALSE
  ]
  
  
  down <- C3_context[
    C3_context$C3_direction ==
      "lower_in_shBclaf1_DOX",
    ,
    drop = FALSE
  ]
  
  
  up_clusters <- cluster_direction(
    
    up,
    
    similarity_threshold =
      threshold,
    
    prefix =
      "UP"
  )
  
  
  down_clusters <- cluster_direction(
    
    down,
    
    similarity_threshold =
      threshold,
    
    prefix =
      "DOWN"
  )
  
  
  cluster_sensitivity <- rbind(
    
    cluster_sensitivity,
    
    data.frame(
      
      jaccard_threshold =
        threshold,
      
      pathways =
        nrow(
          C3_context
        ),
      
      up_clusters =
        length(
          unique(
            up_clusters
          )
        ),
      
      down_clusters =
        length(
          unique(
            down_clusters
          )
        ),
      
      total_clusters =
        length(
          unique(
            c(
              up_clusters,
              down_clusters
            )
          )
        ),
      
      stringsAsFactors =
        FALSE
    )
  )
}


cat("\n========================================\n")
cat("=== REDUNDANCY THRESHOLD SENSITIVITY ===\n")
cat("========================================\n")


print(
  cluster_sensitivity,
  row.names = FALSE
)


# ============================================================
# 10.22 PRIMARY REDUNDANCY CLUSTERING
# ============================================================

PRIMARY_JACCARD_THRESHOLD <-
  0.25


C3_up <- C3_context[
  C3_context$C3_direction ==
    "higher_in_shBclaf1_DOX",
  ,
  drop = FALSE
]


C3_down <- C3_context[
  C3_context$C3_direction ==
    "lower_in_shBclaf1_DOX",
  ,
  drop = FALSE
]


cluster_up <- cluster_direction(
  
  C3_up,
  
  similarity_threshold =
    PRIMARY_JACCARD_THRESHOLD,
  
  prefix =
    "UP"
)


cluster_down <- cluster_direction(
  
  C3_down,
  
  similarity_threshold =
    PRIMARY_JACCARD_THRESHOLD,
  
  prefix =
    "DOWN"
)


cluster_map <- c(
  cluster_up,
  cluster_down
)


C3_context$redundancy_cluster <- unname(
  
  cluster_map[
    C3_context$pathway_key
  ]
)


if (
  anyNA(
    C3_context$redundancy_cluster
  )
) {
  
  stop(
    "Some C3 pathways were not assigned to a redundancy cluster."
  )
}


cat("\n========================================\n")
cat("=== PRIMARY REDUNDANCY CLUSTERING ===\n")
cat("========================================\n")


cat(
  "Jaccard threshold:",
  PRIMARY_JACCARD_THRESHOLD,
  "\n"
)


cat(
  "C3 pathways:",
  nrow(
    C3_context
  ),
  "\n"
)


cat(
  "Non-redundant clusters:",
  length(
    unique(
      C3_context$redundancy_cluster
    )
  ),
  "\n"
)


cat(
  "UP clusters:",
  length(
    unique(
      C3_context$redundancy_cluster[
        C3_context$C3_direction ==
          "higher_in_shBclaf1_DOX"
      ]
    )
  ),
  "\n"
)


cat(
  "DOWN clusters:",
  length(
    unique(
      C3_context$redundancy_cluster[
        C3_context$C3_direction ==
          "lower_in_shBclaf1_DOX"
      ]
    )
  ),
  "\n"
)


# ============================================================
# 10.23 TOP LEADING-EDGE GENES PER CLUSTER
# ============================================================

top_cluster_genes <- function(
    pathway_keys,
    n = 15
) {
  
  gene_lists <- redundancy_gene_sets[
    pathway_keys
  ]
  
  
  all_genes <- unlist(
    gene_lists,
    use.names = FALSE
  )
  
  
  if (
    length(
      all_genes
    ) == 0
  ) {
    
    return(
      ""
    )
  }
  
  
  counts <- sort(
    table(
      all_genes
    ),
    decreasing = TRUE
  )
  
  
  top_ids <- names(
    head(
      counts,
      n
    )
  )
  
  
  top_names <- gene_ids_to_names(
    top_ids
  )
  
  
  paste(
    paste0(
      top_names,
      "[",
      counts[
        top_ids
      ],
      "]"
    ),
    collapse = "; "
  )
}


# ============================================================
# 10.24 REDUNDANCY CLUSTER SUMMARY
# ============================================================

cluster_ids <- unique(
  C3_context$redundancy_cluster
)


cluster_summary_list <- vector(
  "list",
  length(
    cluster_ids
  )
)


for (
  i in seq_along(
    cluster_ids
  )
) {
  
  cl <- cluster_ids[i]
  
  
  x <- C3_context[
    C3_context$redundancy_cluster ==
      cl,
    ,
    drop = FALSE
  ]
  
  
  best_index <- which.max(
    x$evidence_score
  )
  
  
  representative <- x[
    best_index,
    ,
    drop = FALSE
  ]
  
  
  module_counts <- sort(
    table(
      x$primary_module
    ),
    decreasing = TRUE
  )
  
  
  cluster_module <- names(
    module_counts
  )[1]
  
  
  context_counts <- sort(
    table(
      x$context_class
    ),
    decreasing = TRUE
  )
  
  
  dominant_context <- names(
    context_counts
  )[1]
  
  
  cluster_summary_list[[i]] <- data.frame(
    
    redundancy_cluster =
      cl,
    
    direction =
      representative$C3_direction,
    
    primary_module =
      cluster_module,
    
    n_pathways =
      nrow(x),
    
    collections =
      paste(
        sort(
          unique(
            x$collection
          )
        ),
        collapse = ";"
      ),
    
    n_collections =
      length(
        unique(
          x$collection
        )
      ),
    
    representative_collection =
      representative$collection,
    
    representative_pathway =
      representative$pathway,
    
    representative_GSEA_NES =
      representative$GSEA_NES,
    
    representative_GSEA_FDR =
      representative$GSEA_FDR,
    
    representative_delta_score =
      representative$delta_score,
    
    representative_ssGSEA_FDR =
      representative$FDR_within_collection,
    
    conservative_FDR =
      representative$conservative_FDR,
    
    n_C2_GSEA_sig =
      sum(
        x$C2_GSEA_sig
      ),
    
    n_C5_GSEA_sig =
      sum(
        x$C5_GSEA_sig
      ),
    
    n_C5_crossmethod_supported =
      sum(
        x$C5_crossmethod_support
      ),
    
    dominant_context =
      dominant_context,
    
    top_leading_edge_genes =
      top_cluster_genes(
        x$pathway_key,
        n = 15
      ),
    
    stringsAsFactors =
      FALSE
  )
}


C3_cluster_summary <- do.call(
  
  rbind,
  
  cluster_summary_list
)


C3_cluster_summary <- C3_cluster_summary[
  order(
    C3_cluster_summary$direction,
    C3_cluster_summary$conservative_FDR
  ),
  ,
  drop = FALSE
]


rownames(
  C3_cluster_summary
) <- NULL


cat("\n========================================\n")
cat("=== C3 NON-REDUNDANT CLUSTER SUMMARY ===\n")
cat("========================================\n")


print(
  
  C3_cluster_summary[
    ,
    c(
      "redundancy_cluster",
      "direction",
      "primary_module",
      "n_pathways",
      "n_collections",
      "representative_collection",
      "representative_pathway",
      "conservative_FDR",
      "n_C5_GSEA_sig",
      "dominant_context"
    ),
    drop = FALSE
  ],
  
  row.names = FALSE
)


# ============================================================
# 10.25 BIOLOGICAL MODULE SUMMARY
#
# Important:
#
# Unit here = redundancy cluster
#
# not pathway count.
#
# This prevents Reactome redundancy from dominating the final
# biological interpretation.
# ============================================================

module_direction_pairs <- unique(
  C3_cluster_summary[
    ,
    c(
      "primary_module",
      "direction"
    ),
    drop = FALSE
  ]
)


module_summary_list <- vector(
  "list",
  nrow(
    module_direction_pairs
  )
)


for (
  i in seq_len(
    nrow(
      module_direction_pairs
    )
  )
) {
  
  mod <- module_direction_pairs$primary_module[i]
  
  dir <- module_direction_pairs$direction[i]
  
  
  x <- C3_cluster_summary[
    C3_cluster_summary$primary_module ==
      mod &
      C3_cluster_summary$direction ==
      dir,
    ,
    drop = FALSE
  ]
  
  
  best <- x[
    which.min(
      x$conservative_FDR
    ),
    ,
    drop = FALSE
  ]
  
  
  module_summary_list[[i]] <- data.frame(
    
    module =
      mod,
    
    direction =
      dir,
    
    n_nonredundant_clusters =
      nrow(x),
    
    total_original_pathways =
      sum(
        x$n_pathways
      ),
    
    collections =
      paste(
        sort(
          unique(
            unlist(
              strsplit(
                x$collections,
                ";",
                fixed = TRUE
              )
            )
          )
        ),
        collapse = ";"
      ),
    
    representative_pathway =
      best$representative_pathway,
    
    representative_collection =
      best$representative_collection,
    
    best_conservative_FDR =
      best$conservative_FDR,
    
    median_representative_GSEA_NES =
      median(
        x$representative_GSEA_NES
      ),
    
    median_representative_delta_score =
      median(
        x$representative_delta_score
      ),
    
    clusters_with_C5_GSEA_support =
      sum(
        x$n_C5_GSEA_sig > 0
      ),
    
    clusters_with_C5_crossmethod_support =
      sum(
        x$n_C5_crossmethod_supported > 0
      ),
    
    stringsAsFactors =
      FALSE
  )
}


C3_module_summary <- do.call(
  
  rbind,
  
  module_summary_list
)


C3_module_summary <- C3_module_summary[
  order(
    -C3_module_summary$n_nonredundant_clusters,
    C3_module_summary$best_conservative_FDR
  ),
  ,
  drop = FALSE
]


rownames(
  C3_module_summary
) <- NULL


cat("\n========================================\n")
cat("=== FINAL C3 BIOLOGICAL MODULES ===\n")
cat("========================================\n")


print(
  C3_module_summary,
  row.names = FALSE
)


# ============================================================
# 10.26 REPRESENTATIVE PATHWAY TABLE
#
# One representative pathway per redundancy cluster.
# ============================================================

representative_keys <- paste(
  
  C3_cluster_summary$representative_collection,
  
  C3_cluster_summary$representative_pathway,
  
  sep = "||"
)


C3_representatives <- C3_context[
  match(
    representative_keys,
    C3_context$pathway_key
  ),
  ,
  drop = FALSE
]


C3_representatives$redundancy_cluster <-
  C3_cluster_summary$redundancy_cluster


C3_representatives$cluster_primary_module <-
  C3_cluster_summary$primary_module


C3_representatives$cluster_top_genes <-
  C3_cluster_summary$top_leading_edge_genes


C3_representatives <- C3_representatives[
  order(
    C3_representatives$conservative_FDR
  ),
  ,
  drop = FALSE
]


rownames(
  C3_representatives
) <- NULL


# ============================================================
# 10.27 EVIDENCE TIER
#
# Tier A:
# C3 robust + formal C5 GSEA + concordant C5 ssGSEA
#
# Tier B:
# C3 robust + formal C5 GSEA
#
# Tier C:
# C3 robust + baseline C2 GSEA, no C5
#
# Tier D:
# robust C3 only at pathway level
#
# Again:
# this is interpretive prioritization,
# not an additional statistical test.
# ============================================================

C3_representatives$evidence_tier <- ifelse(
  
  C3_representatives$C5_GSEA_sig &
    C3_representatives$C5_crossmethod_support,
  
  "A_C3_plus_formal_and_crossmethod_C5",
  
  ifelse(
    
    C3_representatives$C5_GSEA_sig,
    
    "B_C3_plus_formal_C5",
    
    ifelse(
      
      C3_representatives$C2_GSEA_sig,
      
      "C_C3_plus_baseline_C2_without_C5",
      
      "D_C3_without_C2_C5_pathway_support"
    )
  )
)


cat("\n========================================\n")
cat("=== REPRESENTATIVE EVIDENCE TIERS ===\n")
cat("========================================\n")


print(
  sort(
    table(
      C3_representatives$evidence_tier
    ),
    decreasing = TRUE
  )
)


# ============================================================
# 10.28 FINAL RESEARCHER TABLE
# ============================================================

researcher_cols <- c(
  
  "cluster_primary_module",
  
  "redundancy_cluster",
  
  "C3_direction",
  
  "collection",
  
  "pathway",
  
  "GSEA_NES",
  
  "GSEA_FDR",
  
  "delta_score",
  
  "FDR_within_collection",
  
  "mean_shCT_DOX",
  
  "mean_shBclaf1_DOX",
  
  "C2_GSEA_NES",
  
  "C2_GSEA_FDR",
  
  "C5_GSEA_NES",
  
  "C5_GSEA_FDR",
  
  "C5_crossmethod_support",
  
  "context_class",
  
  "evidence_tier",
  
  "cluster_top_genes"
)


researcher_cols <- intersect(
  researcher_cols,
  names(
    C3_representatives
  )
)


C3_researcher_final <- C3_representatives[
  ,
  researcher_cols,
  drop = FALSE
]


names(
  C3_researcher_final
)[
  names(
    C3_researcher_final
  ) == "cluster_primary_module"
] <- "biological_module"


names(
  C3_researcher_final
)[
  names(
    C3_researcher_final
  ) == "pathway"
] <- "representative_pathway"


C3_researcher_final <- C3_researcher_final[
  order(
    C3_researcher_final$evidence_tier,
    C3_representatives$conservative_FDR
  ),
  ,
  drop = FALSE
]


# ============================================================
# 10.29 C5 MODULE ANNOTATION
# ============================================================

C5_core$all_modules <- vapply(
  
  C5_core$pathway,
  
  assign_all_modules,
  
  character(1)
)


C5_core$primary_module <- vapply(
  
  C5_core$pathway,
  
  assign_primary_module,
  
  character(1)
)


C5_module_summary <- as.data.frame(
  table(
    C5_core$primary_module,
    C5_core$C5_direction
  ),
  stringsAsFactors = FALSE
)


names(
  C5_module_summary
) <- c(
  "module",
  "direction",
  "n_pathways"
)


C5_module_summary <- C5_module_summary[
  C5_module_summary$n_pathways > 0,
  ,
  drop = FALSE
]


C5_module_summary <- C5_module_summary[
  order(
    -C5_module_summary$n_pathways
  ),
  ,
  drop = FALSE
]


# ============================================================
# 10.30 SELECT REPRESENTATIVES FOR FINAL HEATMAP
#
# First:
# best representative from each module/direction
#
# Then:
# fill with strongest remaining representatives up to 24.
# ============================================================

select_final_heatmap_panel <- function(
    reps,
    max_pathways = 24
) {
  
  reps <- reps[
    order(
      reps$conservative_FDR
    ),
    ,
    drop = FALSE
  ]
  
  
  key <- paste(
    
    reps$cluster_primary_module,
    
    reps$C3_direction,
    
    sep = "||"
  )
  
  
  first_per_module <- !duplicated(
    key
  )
  
  
  selected <- reps[
    first_per_module,
    ,
    drop = FALSE
  ]
  
  
  if (
    nrow(selected) <
    max_pathways
  ) {
    
    remaining <- reps[
      !reps$pathway_key %in%
        selected$pathway_key,
      ,
      drop = FALSE
    ]
    
    
    n_needed <- (
      max_pathways -
        nrow(selected)
    )
    
    
    selected <- rbind(
      
      selected,
      
      head(
        remaining,
        n_needed
      )
    )
  }
  
  
  head(
    selected,
    max_pathways
  )
}


final_heatmap_panel <- select_final_heatmap_panel(
  
  C3_representatives,
  
  max_pathways = 24
)


# ============================================================
# 10.31 HEATMAP MATRIX
# ============================================================

heatmap_pathways <- final_heatmap_panel$pathway


heatmap_matrix <- ssgsea_scores[
  heatmap_pathways,
  meta$sample_id,
  drop = FALSE
]


heatmap_z <- t(
  scale(
    t(
      heatmap_matrix
    )
  )
)


heatmap_z[
  !is.finite(
    heatmap_z
  )
] <- 0


clean_pathway_name <- function(x) {
  
  x <- sub(
    "^HALLMARK_",
    "",
    x
  )
  
  
  x <- sub(
    "^REACTOME_",
    "",
    x
  )
  
  
  x <- sub(
    "^KEGG_MEDICUS_",
    "",
    x
  )
  
  
  x
}


row_labels <- paste0(
  
  final_heatmap_panel$cluster_primary_module,
  
  " | ",
  
  clean_pathway_name(
    final_heatmap_panel$pathway
  )
)


row_labels <- make.unique(
  row_labels
)


rownames(
  heatmap_z
) <- row_labels


annotation_col <- data.frame(
  
  group =
    meta$group,
  
  construct =
    meta$construct,
  
  dox =
    meta$dox,
  
  row.names =
    meta$sample_id
)


annotation_row <- data.frame(
  
  direction =
    final_heatmap_panel$C3_direction,
  
  module =
    final_heatmap_panel$cluster_primary_module,
  
  row.names =
    row_labels
)


# ============================================================
# 10.32 FINAL CONSENSUS HEATMAP
# ============================================================

pheatmap::pheatmap(
  
  heatmap_z,
  
  cluster_rows =
    TRUE,
  
  cluster_cols =
    FALSE,
  
  annotation_col =
    annotation_col,
  
  annotation_row =
    annotation_row,
  
  show_colnames =
    TRUE,
  
  fontsize_row =
    6,
  
  fontsize_col =
    8,
  
  border_color =
    NA,
  
  main =
    "Final C3 consensus pathway programs",
  
  filename =
    file.path(
      outdir_step10,
      "plots",
      "C3_final_consensus_heatmap.png"
    ),
  
  width =
    14,
  
  height =
    11
)


# ============================================================
# 10.33 FINAL REPRESENTATIVE DOX-ONLY BOXPLOTS
#
# One strongest representative per biological module
# where possible.
# ============================================================

module_best <- C3_representatives[
  order(
    C3_representatives$conservative_FDR
  ),
  ,
  drop = FALSE
]


module_best_key <- paste(
  module_best$cluster_primary_module,
  module_best$C3_direction,
  sep = "||"
)


module_best <- module_best[
  !duplicated(
    module_best_key
  ),
  ,
  drop = FALSE
]


module_best <- head(
  module_best,
  12
)


dox_samples <- (
  meta$group %in%
    c(
      "shCT_DOX",
      "shBclaf1_DOX"
    )
)


pdf(
  
  file.path(
    outdir_step10,
    "plots",
    "C3_final_representative_pathways_DOX_only.pdf"
  ),
  
  width = 12,
  height = 9
)


par(
  mfrow = c(
    3,
    2
  ),
  mar = c(
    7,
    4,
    4,
    1
  )
)


for (
  i in seq_len(
    nrow(
      module_best
    )
  )
) {
  
  pathway <- module_best$pathway[i]
  
  
  plot_data <- data.frame(
    
    score =
      ssgsea_scores[
        pathway,
        dox_samples
      ],
    
    group =
      droplevels(
        meta$group[
          dox_samples
        ]
      )
  )
  
  
  title_text <- paste0(
    
    module_best$cluster_primary_module[i],
    
    "\n",
    
    clean_pathway_name(
      pathway
    )
  )
  
  
  boxplot(
    
    score ~ group,
    
    data =
      plot_data,
    
    las =
      2,
    
    ylab =
      "ssGSEA score",
    
    main =
      title_text,
    
    outline =
      FALSE,
    
    cex.main =
      0.8
  )
  
  
  stripchart(
    
    score ~ group,
    
    data =
      plot_data,
    
    vertical =
      TRUE,
    
    add =
      TRUE,
    
    method =
      "jitter",
    
    pch =
      19
  )
}


dev.off()


# ============================================================
# 10.34 MODULE COUNT PLOT
#
# Uses NON-REDUNDANT CLUSTERS,
# not raw pathway counts.
# ============================================================

module_plot_data <- aggregate(
  
  n_nonredundant_clusters ~
    module +
    direction,
  
  data =
    C3_module_summary,
  
  FUN =
    sum
)


module_names <- unique(
  module_plot_data$module
)


module_count_matrix <- matrix(
  
  0,
  
  nrow =
    length(
      module_names
    ),
  
  ncol =
    2,
  
  dimnames =
    list(
      module_names,
      c(
        "higher_in_shBclaf1_DOX",
        "lower_in_shBclaf1_DOX"
      )
    )
)


for (
  i in seq_len(
    nrow(
      module_plot_data
    )
  )
) {
  
  module_count_matrix[
    module_plot_data$module[i],
    module_plot_data$direction[i]
  ] <- module_plot_data$n_nonredundant_clusters[i]
}


png(
  
  file.path(
    outdir_step10,
    "plots",
    "C3_nonredundant_module_counts.png"
  ),
  
  width = 2200,
  height = 1600,
  res = 200
)


par(
  mar = c(
    5,
    16,
    4,
    2
  )
)


barplot(
  
  t(
    module_count_matrix
  ),
  
  beside =
    TRUE,
  
  horiz =
    TRUE,
  
  las =
    1,
  
  names.arg =
    rownames(
      module_count_matrix
    ),
  
  xlab =
    "Non-redundant C3 clusters",
  
  main =
    "C3 mechanistic programs after redundancy reduction",
  
  legend.text =
    colnames(
      module_count_matrix
    )
)


dev.off()


# ============================================================
# 10.35 EXPORT TABLES
# ============================================================

write.csv(
  
  crossmethod_audit,
  
  file.path(
    outdir_step10,
    "audit",
    "crossmethod_audit.csv"
  ),
  
  row.names = FALSE
)


write.csv(
  
  cluster_sensitivity,
  
  file.path(
    outdir_step10,
    "audit",
    "Jaccard_threshold_sensitivity.csv"
  ),
  
  row.names = FALSE
)


write.csv(
  
  C3_context,
  
  file.path(
    outdir_step10,
    "tables",
    "C3_robust_pathways_full_context.csv"
  ),
  
  row.names = FALSE
)


write.csv(
  
  C3_cluster_summary,
  
  file.path(
    outdir_step10,
    "tables",
    "C3_nonredundant_clusters.csv"
  ),
  
  row.names = FALSE
)


write.csv(
  
  C3_module_summary,
  
  file.path(
    outdir_step10,
    "tables",
    "C3_final_biological_modules.csv"
  ),
  
  row.names = FALSE
)


write.csv(
  
  C3_representatives,
  
  file.path(
    outdir_step10,
    "tables",
    "C3_representative_pathways.csv"
  ),
  
  row.names = FALSE
)


write.csv(
  
  C3_researcher_final,
  
  file.path(
    outdir_step10,
    "researcher",
    "C3_final_researcher_table.csv"
  ),
  
  row.names = FALSE
)


write.csv(
  
  C5_core,
  
  file.path(
    outdir_step10,
    "tables",
    "C5_crossmethod_consensus.csv"
  ),
  
  row.names = FALSE
)


write.csv(
  
  C5_module_summary,
  
  file.path(
    outdir_step10,
    "tables",
    "C5_module_summary.csv"
  ),
  
  row.names = FALSE
)


write.csv(
  
  final_heatmap_panel,
  
  file.path(
    outdir_step10,
    "tables",
    "C3_final_heatmap_panel.csv"
  ),
  
  row.names = FALSE
)


# ============================================================
# 10.36 AUTOMATIC HUMAN-READABLE SUMMARY
# ============================================================

top_modules <- head(
  C3_module_summary,
  10
)


top_module_text <- paste0(
  
  top_modules$module,
  
  " [",
  
  top_modules$direction,
  
  "; clusters=",
  
  top_modules$n_nonredundant_clusters,
  
  "]"
)


summary_text <- c(
  
  "CKQN8P - FINAL TRANSCRIPTOMIC SYNTHESIS",
  "",
  
  paste0(
    "C3 = shBclaf1_DOX - shCT_DOX."
  ),
  
  paste0(
    "Robust C3 pathways supported by both GSEA and ssGSEA ",
    "with concordant direction: ",
    nrow(
      C3_core
    ),
    "."
  ),
  
  paste0(
    "These collapse to ",
    length(
      unique(
        C3_context$redundancy_cluster
      )
    ),
    " non-redundant leading-edge clusters ",
    "at Jaccard >= ",
    PRIMARY_JACCARD_THRESHOLD,
    "."
  ),
  
  "",
  
  "Top biological modules:",
  top_module_text,
  
  "",
  
  paste0(
    "Robust concordant C5 pathways: ",
    nrow(
      C5_core
    ),
    "."
  ),
  
  "",
  
  "Interpretation constraints:",
  
  paste0(
    "- C3 compares shBclaf1_DOX against shCT_DOX."
  ),
  
  paste0(
    "- shCT samples were M. hyorhinis-positive whereas ",
    "shBclaf1 samples had no detected Mycoplasma."
  ),
  
  paste0(
    "- Therefore the observed C3 programs represent ",
    "differences between experimental backgrounds under DOX ",
    "and cannot be assigned causally to Bclaf1 alone."
  ),
  
  paste0(
    "- GSEA and ssGSEA use the same transcriptomic dataset; ",
    "their agreement is internal methodological consistency, ",
    "not independent biological replication."
  ),
  
  paste0(
    "- C5 GSEA remains the primary pathway-level interaction ",
    "test; ssGSEA C5 is complementary sample-level support."
  )
)


writeLines(
  
  summary_text,
  
  file.path(
    outdir_step10,
    "researcher",
    "CKQN8P_final_mechanistic_summary.txt"
  )
)


# ============================================================
# 10.37 PROVENANCE
# ============================================================

step10_provenance <- data.frame(
  
  parameter = c(
    
    "analysis",
    
    "primary_question",
    
    "C3_consensus_definition",
    
    "C5_primary_inference",
    
    "redundancy_basis",
    
    "redundancy_method",
    
    "primary_Jaccard_threshold",
    
    "sensitivity_thresholds",
    
    "redundancy_clustering",
    
    "module_summary_unit",
    
    "causal_limitation"
  ),
  
  value = c(
    
    "final mechanistic synthesis",
    
    "shBclaf1_DOX vs shCT_DOX",
    
    paste0(
      "GSEA FDR<0.05 + ssGSEA FDR<0.05 ",
      "+ concordant direction"
    ),
    
    "GSEA of formal C5 gene-level interaction ranking",
    
    "contrast-specific GSEA leading-edge genes",
    
    "Jaccard similarity",
    
    PRIMARY_JACCARD_THRESHOLD,
    
    "0.15;0.25;0.35",
    
    "complete-linkage hierarchical clustering",
    
    "non-redundant pathway cluster",
    
    paste0(
      "construct perfectly confounded with Mycoplasma status; ",
      "C3 is not pure causal Bclaf1 effect"
    )
  ),
  
  stringsAsFactors = FALSE
)


write.table(
  
  step10_provenance,
  
  file.path(
    outdir_step10,
    "CKQN8P_step10_provenance.tsv"
  ),
  
  sep = "\t",
  
  quote = FALSE,
  
  row.names = FALSE
)


# ============================================================
# 10.38 SAVE FINAL STATE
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
    
    ssgsea_scores =
      ssgsea_scores,
    
    crossmethod =
      crossmethod,
    
    crossmethod_audit =
      crossmethod_audit,
    
    C3_core =
      C3_core,
    
    C3_context =
      C3_context,
    
    C3_cluster_summary =
      C3_cluster_summary,
    
    C3_module_summary =
      C3_module_summary,
    
    C3_representatives =
      C3_representatives,
    
    C3_researcher_final =
      C3_researcher_final,
    
    C5_core =
      C5_core,
    
    C5_module_summary =
      C5_module_summary,
    
    cluster_sensitivity =
      cluster_sensitivity,
    
    redundancy_gene_sets =
      redundancy_gene_sets,
    
    module_patterns =
      module_patterns,
    
    final_heatmap_panel =
      final_heatmap_panel,
    
    outdir_step10 =
      outdir_step10
    
  ),
  
  file.path(
    outdir_step10,
    "CKQN8P_FINAL_STATE.rds"
  )
)


# ============================================================
# 10.39 SESSION INFO
# ============================================================

writeLines(
  
  capture.output(
    sessionInfo()
  ),
  
  file.path(
    outdir_step10,
    "sessionInfo.txt"
  )
)


# ============================================================
# 10.40 FINAL PIPELINE SUMMARY
# ============================================================

cat("\n========================================\n")
cat("=== FINAL PIPELINE SUMMARY ===\n")
cat("========================================\n")


cat(
  "C3 robust cross-method pathways:",
  nrow(
    C3_core
  ),
  "\n"
)


cat(
  "C3 robust Hallmark:",
  sum(
    C3_core$collection ==
      "Hallmark"
  ),
  "\n"
)


cat(
  "C3 robust Reactome:",
  sum(
    C3_core$collection ==
      "Reactome"
  ),
  "\n"
)


cat(
  "C3 robust KEGG:",
  sum(
    C3_core$collection ==
      "KEGG_MEDICUS"
  ),
  "\n"
)


cat(
  "\nC3 non-redundant clusters:",
  length(
    unique(
      C3_context$redundancy_cluster
    )
  ),
  "\n"
)


cat(
  "C3 biological module/direction combinations:",
  nrow(
    C3_module_summary
  ),
  "\n"
)


cat(
  "\nC3 pathways with formal C5 GSEA support:",
  sum(
    C3_context$C5_GSEA_sig
  ),
  "\n"
)


cat(
  "C3 pathways with concordant cross-method C5 support:",
  sum(
    C3_context$C5_crossmethod_support
  ),
  "\n"
)


cat(
  "\nC5 robust cross-method pathways:",
  nrow(
    C5_core
  ),
  "\n"
)


cat(
  "\nFinal researcher table rows:",
  nrow(
    C3_researcher_final
  ),
  "\n"
)


cat(
  "\nOutput directory:",
  outdir_step10,
  "\n"
)


cat(
  "\nFinal state:\n",
  file.path(
    outdir_step10,
    "CKQN8P_FINAL_STATE.rds"
  ),
  "\n"
)


cat(
  "\nResearcher-facing table:\n",
  file.path(
    outdir_step10,
    "researcher",
    "C3_final_researcher_table.csv"
  ),
  "\n"
)


cat(
  "\nMechanistic summary:\n",
  file.path(
    outdir_step10,
    "researcher",
    "CKQN8P_final_mechanistic_summary.txt"
  ),
  "\n"
)