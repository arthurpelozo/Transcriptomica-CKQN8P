# ============================================================
# CKQN8P - ETAPA 9
# SAMPLE-LEVEL PATHWAY ACTIVITY
# ssGSEA + limma pathway-level contrasts
#
# VERSÃO LOCAL - Windows / RStudio
#
# Objetivo:
#
# Transformar:
#
#     genes x samples
#
# em:
#
#     pathways x samples
#
# usando ssGSEA.
#
# Depois testar os mesmos contrastes:
#
# C1 = shCT_DOX - shCT_CT
#
# C2 = shBclaf1_CT - shCT_CT
#
# C3 = shBclaf1_DOX - shCT_DOX
#
# C4 = shBclaf1_DOX - shBclaf1_CT
#
# C5 =
# (shBclaf1_DOX - shBclaf1_CT)
# -
# (shCT_DOX - shCT_CT)
#
# C3 é a comparação solicitada pela pesquisadora.
#
# IMPORTANTE:
#
# delta_score > 0 em C3
# = maior ssGSEA score em shBclaf1_DOX
#
# delta_score < 0 em C3
# = maior ssGSEA score em shCT_DOX
#
# NÃO chamar delta_score de logFC.
#
# INPUT PRINCIPAL:
#
# step8_Reactome_KEGG/
# CKQN8P_step8_state.rds
#
# INPUT AUXILIAR:
#
# step6_Hallmark_GSEA/
# CKQN8P_step6_state.rds
#
# OUTPUT:
#
# step9_pathway_activity/
#
# ============================================================


# ============================================================
# 9.0 WORKING DIRECTORY
# ============================================================

setwd(
  "C:/Users/arthu/Downloads/Biofísica_lab_Transcriptômica/analise_Rstudio"
)


cat("\n========================================\n")
cat("CKQN8P - ETAPA 9\n")
cat("SAMPLE-LEVEL PATHWAY ACTIVITY\n")
cat("ssGSEA + LIMMA\n")
cat("========================================\n")


cat(
  "Working directory:",
  getwd(),
  "\n"
)


# ============================================================
# 9.1 PACKAGES
# ============================================================

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  
  install.packages(
    "BiocManager",
    repos = "https://cloud.r-project.org"
  )
}


bioc_packages <- c(
  "GSVA",
  "BiocParallel",
  "limma",
  "edgeR"
)


missing_bioc <- bioc_packages[
  !vapply(
    bioc_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]


if (length(missing_bioc) > 0) {
  
  BiocManager::install(
    missing_bioc,
    ask = FALSE,
    update = FALSE
  )
}


if (!requireNamespace("msigdbr", quietly = TRUE)) {
  
  install.packages(
    "msigdbr",
    repos = "https://cloud.r-project.org",
    dependencies = TRUE
  )
}


# pheatmap é apenas para figuras.
# Não é necessário para os cálculos.

if (!requireNamespace("pheatmap", quietly = TRUE)) {
  
  install.packages(
    "pheatmap",
    repos = "https://cloud.r-project.org"
  )
}


suppressPackageStartupMessages({
  
  library(GSVA)
  library(BiocParallel)
  library(limma)
  library(edgeR)
  library(msigdbr)
  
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
  "GSVA:",
  as.character(
    packageVersion("GSVA")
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
  "edgeR:",
  as.character(
    packageVersion("edgeR")
  ),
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
  "Bioconductor:",
  as.character(
    BiocManager::version()
  ),
  "\n"
)


# ============================================================
# 9.2 CARREGAR O ESTADO DA ETAPA 8
#
# Aqui preferimos sempre ler do disco para evitar depender
# de objetos antigos eventualmente presentes na memória.
# ============================================================

step8_state_file <- file.path(
  getwd(),
  "step8_Reactome_KEGG",
  "CKQN8P_step8_state.rds"
)


if (!file.exists(step8_state_file)) {
  
  stop(
    "Step 8 state not found:\n",
    step8_state_file
  )
}


step8_state <- readRDS(
  step8_state_file
)


required_step8_objects <- c(
  "meta",
  "dge",
  "results",
  "hallmark_results",
  "reactome_collection",
  "kegg_collection",
  "reactome_results",
  "kegg_results"
)


missing_step8 <- required_step8_objects[
  !vapply(
    required_step8_objects,
    function(x) {
      !is.null(
        step8_state[[x]]
      )
    },
    logical(1)
  )
]


if (length(missing_step8) > 0) {
  
  stop(
    "Objects missing from Step 8 state:\n",
    paste(
      missing_step8,
      collapse = "\n"
    )
  )
}


meta <-
  step8_state$meta


dge <-
  step8_state$dge


results <-
  step8_state$results


hallmark_results <-
  step8_state$hallmark_results


reactome_collection <-
  step8_state$reactome_collection


kegg_collection <-
  step8_state$kegg_collection


reactome_results <-
  step8_state$reactome_results


kegg_results <-
  step8_state$kegg_results


if (!is.null(
  step8_state$BCLAF1_ID
)) {
  
  BCLAF1_ID <-
    step8_state$BCLAF1_ID
  
} else {
  
  BCLAF1_ID <-
    "ENSRNOG00000058050"
}


cat(
  "Step 8 state loaded successfully.\n"
)


# ============================================================
# 9.3 INPUT VALIDATION
# ============================================================

expected_groups <- c(
  "shCT_CT",
  "shCT_DOX",
  "shBclaf1_CT",
  "shBclaf1_DOX"
)


meta$group <- factor(
  as.character(
    meta$group
  ),
  levels = expected_groups
)


if (!"mycoplasma" %in% names(meta)) {
  
  meta$mycoplasma <- ifelse(
    meta$construct == "shCT",
    "M_hyorhinis_detected",
    "not_detected"
  )
}


if (
  nrow(meta) != 16
) {
  
  stop(
    "Expected 16 samples."
  )
}


if (
  nrow(dge) != 12232
) {
  
  warning(
    "Expected 12,232 edgeR genes; found ",
    nrow(dge)
  )
}


if (
  !identical(
    colnames(dge),
    as.character(
      meta$sample_id
    )
  )
) {
  
  stop(
    "Sample order mismatch between dge and metadata."
  )
}


tested_gene_ids <- as.character(
  dge$genes$gene_id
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


print(
  table(
    meta$group
  )
)


# ============================================================
# 9.4 OUTPUT DIRECTORIES
# ============================================================

outdir_step9 <- file.path(
  getwd(),
  "step9_pathway_activity"
)


dir.create(
  outdir_step9,
  recursive = TRUE,
  showWarnings = FALSE
)


step9_subdirs <- c(
  "scores",
  "contrasts",
  "C3_focus",
  "C5_focus",
  "plots"
)


for (x in step9_subdirs) {
  
  dir.create(
    file.path(
      outdir_step9,
      x
    ),
    recursive = TRUE,
    showWarnings = FALSE
  )
}


cat(
  "Output directory:",
  outdir_step9,
  "\n"
)


# ============================================================
# 9.5 CREATE NORMALIZED EXPRESSION MATRIX
#
# TMM-normalized logCPM
#
# prior.count = 2
#
# This is the same normalized expression scale used in the
# earlier exploratory QC.
# ============================================================

logCPM_step9 <- edgeR::cpm(
  
  dge,
  
  log = TRUE,
  
  prior.count = 2,
  
  normalized.lib.sizes = TRUE
)


rownames(
  logCPM_step9
) <- as.character(
  dge$genes$gene_id
)


colnames(
  logCPM_step9
) <- as.character(
  meta$sample_id
)


cat("\n========================================\n")
cat("=== logCPM INPUT ===\n")
cat("========================================\n")


cat(
  "Dimensions:",
  nrow(logCPM_step9),
  "x",
  ncol(logCPM_step9),
  "\n"
)


cat(
  "NA values:",
  sum(
    is.na(
      logCPM_step9
    )
  ),
  "\n"
)


cat(
  "All finite:",
  all(
    is.finite(
      logCPM_step9
    )
  ),
  "\n"
)


# ============================================================
# 9.6 HALLMARK PATHWAYS
#
# Preferimos recuperar exatamente os gene sets utilizados na
# Etapa 6.
#
# Caso o arquivo não exista, reconstruímos com msigdbr.
# ============================================================

step6_state_file <- file.path(
  getwd(),
  "step6_Hallmark_GSEA",
  "CKQN8P_step6_state.rds"
)


hallmark_pathways <- NULL


if (
  file.exists(
    step6_state_file
  )
) {
  
  step6_state <- readRDS(
    step6_state_file
  )
  
  
  if (!is.null(
    step6_state$hallmark_pathways
  )) {
    
    hallmark_pathways <-
      step6_state$hallmark_pathways
    
    
    cat(
      "\nHallmark gene sets loaded from Step 6 state.\n"
    )
  }
}


# ------------------------------------------------------------
# Fallback
# ------------------------------------------------------------

if (is.null(
  hallmark_pathways
)) {
  
  cat(
    "\nReconstructing Hallmark gene sets from msigdbr...\n"
  )
  
  
  hallmark_raw <- msigdbr::msigdbr(
    
    db_species =
      "HS",
    
    species =
      "Rattus norvegicus",
    
    collection =
      "H"
  )
  
  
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
      
      stringsAsFactors =
        FALSE
    )
  )
  
  
  hallmark_pairs <- hallmark_pairs[
    !is.na(
      hallmark_pairs$gene_id
    ) &
      hallmark_pairs$gene_id != "" &
      hallmark_pairs$gene_id %in%
      tested_gene_ids,
    ,
    drop = FALSE
  ]
  
  
  hallmark_pathways <- split(
    
    hallmark_pairs$gene_id,
    
    hallmark_pairs$pathway
  )
  
  
  hallmark_pathways <- lapply(
    hallmark_pathways,
    unique
  )
}


# ============================================================
# 9.7 RESTRICT ALL GENE SETS TO STEP 9 UNIVERSE
# ============================================================

restrict_pathways <- function(
    pathways,
    universe,
    min_size = 15,
    max_size = 500
) {
  
  pathways <- lapply(
    
    pathways,
    
    function(x) {
      
      unique(
        intersect(
          x,
          universe
        )
      )
    }
  )
  
  
  sizes <- vapply(
    pathways,
    length,
    integer(1)
  )
  
  
  keep <- (
    sizes >= min_size &
      sizes <= max_size
  )
  
  
  pathways[
    keep
  ]
}


hallmark_pathways <- restrict_pathways(
  hallmark_pathways,
  tested_gene_ids
)


reactome_pathways <- restrict_pathways(
  reactome_collection$pathways,
  tested_gene_ids
)


kegg_pathways <- restrict_pathways(
  kegg_collection$pathways,
  tested_gene_ids
)


cat("\n========================================\n")
cat("=== PATHWAY SETS ===\n")
cat("========================================\n")


cat(
  "Hallmark:",
  length(
    hallmark_pathways
  ),
  "\n"
)


cat(
  "Reactome:",
  length(
    reactome_pathways
  ),
  "\n"
)


cat(
  "KEGG MEDICUS:",
  length(
    kegg_pathways
  ),
  "\n"
)


# Esperado:
#
# Hallmark       49
# Reactome       898
# KEGG MEDICUS   112


# ============================================================
# 9.8 COMBINE PATHWAY COLLECTIONS
# ============================================================

all_pathways <- c(
  
  hallmark_pathways,
  
  reactome_pathways,
  
  kegg_pathways
)


if (
  anyDuplicated(
    names(
      all_pathways
    )
  )
) {
  
  duplicated_pathway_names <- unique(
    names(all_pathways)[
      duplicated(
        names(all_pathways)
      )
    ]
  )
  
  
  stop(
    "Duplicated pathway names across collections:\n",
    paste(
      duplicated_pathway_names,
      collapse = "\n"
    )
  )
}


pathway_collection <- data.frame(
  
  pathway = c(
    names(
      hallmark_pathways
    ),
    names(
      reactome_pathways
    ),
    names(
      kegg_pathways
    )
  ),
  
  collection = c(
    
    rep(
      "Hallmark",
      length(
        hallmark_pathways
      )
    ),
    
    rep(
      "Reactome",
      length(
        reactome_pathways
      )
    ),
    
    rep(
      "KEGG_MEDICUS",
      length(
        kegg_pathways
      )
    )
  ),
  
  stringsAsFactors = FALSE
)


pathway_collection$size <- vapply(
  
  all_pathways[
    pathway_collection$pathway
  ],
  
  length,
  
  integer(1)
)


cat(
  "\nTotal pathways:",
  length(
    all_pathways
  ),
  "\n"
)


if (
  length(
    all_pathways
  ) != 1059
) {
  
  warning(
    "Expected approximately 1,059 pathways ",
    "(49 Hallmark + 898 Reactome + 112 KEGG); found ",
    length(
      all_pathways
    )
  )
}


# ============================================================
# 9.9 RUN ssGSEA
#
# Primary pathway activity analysis.
#
# alpha = 0.25
# normalize = TRUE
#
# SerialParam:
# avoids unnecessary parallel serialization warnings.
# ============================================================

cat("\n========================================\n")
cat("=== RUNNING ssGSEA ===\n")
cat("========================================\n")


if (
  !exists(
    "ssgseaParam",
    where = asNamespace(
      "GSVA"
    ),
    inherits = FALSE
  )
) {
  
  stop(
    paste0(
      "This GSVA version does not expose ssgseaParam(). ",
      "Please update GSVA/Bioconductor."
    )
  )
}


ssgsea_param <- GSVA::ssgseaParam(
  
  exprData =
    logCPM_step9,
  
  geneSets =
    all_pathways,
  
  minSize =
    15,
  
  maxSize =
    500,
  
  alpha =
    0.25,
  
  normalize =
    TRUE
)


ssgsea_scores <- GSVA::gsva(
  
  ssgsea_param,
  
  verbose = TRUE,
  
  BPPARAM =
    BiocParallel::SerialParam()
)


ssgsea_scores <- as.matrix(
  ssgsea_scores
)


cat("\n========================================\n")
cat("=== ssGSEA SCORE MATRIX ===\n")
cat("========================================\n")


cat(
  "Dimensions:",
  nrow(
    ssgsea_scores
  ),
  "pathways x",
  ncol(
    ssgsea_scores
  ),
  "samples\n"
)


cat(
  "NA scores:",
  sum(
    is.na(
      ssgsea_scores
    )
  ),
  "\n"
)


cat(
  "All finite:",
  all(
    is.finite(
      ssgsea_scores
    )
  ),
  "\n"
)


cat(
  "Pathways requested:",
  length(
    all_pathways
  ),
  "\n"
)


cat(
  "Pathways returned:",
  nrow(
    ssgsea_scores
  ),
  "\n"
)


# ============================================================
# 9.10 UPDATE COLLECTION TABLE TO ACTUAL RETURNED SETS
# ============================================================

pathway_collection <- pathway_collection[
  pathway_collection$pathway %in%
    rownames(
      ssgsea_scores
    ),
  ,
  drop = FALSE
]


pathway_collection <- pathway_collection[
  match(
    rownames(
      ssgsea_scores
    ),
    pathway_collection$pathway
  ),
  ,
  drop = FALSE
]


stopifnot(
  identical(
    pathway_collection$pathway,
    rownames(
      ssgsea_scores
    )
  )
)


# ============================================================
# 9.11 EXPORT RAW SAMPLE-LEVEL SCORES
# ============================================================

ssgsea_wide <- data.frame(
  
  pathway =
    rownames(
      ssgsea_scores
    ),
  
  collection =
    pathway_collection$collection,
  
  pathway_size =
    pathway_collection$size,
  
  ssgsea_scores,
  
  check.names =
    FALSE,
  
  stringsAsFactors =
    FALSE
)


write.csv(
  
  ssgsea_wide,
  
  file.path(
    outdir_step9,
    "scores",
    "CKQN8P_ssGSEA_scores_by_sample.csv"
  ),
  
  row.names = FALSE
)


# ============================================================
# 9.12 LONG-FORM SAMPLE SCORE TABLE
# ============================================================

score_long_list <- vector(
  "list",
  ncol(
    ssgsea_scores
  )
)


for (
  i in seq_len(
    ncol(
      ssgsea_scores
    )
  )
) {
  
  sid <- colnames(
    ssgsea_scores
  )[i]
  
  
  meta_row <- meta[
    meta$sample_id ==
      sid,
    ,
    drop = FALSE
  ]
  
  
  score_long_list[[i]] <- data.frame(
    
    pathway =
      rownames(
        ssgsea_scores
      ),
    
    collection =
      pathway_collection$collection,
    
    sample_id =
      sid,
    
    group =
      as.character(
        meta_row$group
      ),
    
    construct =
      as.character(
        meta_row$construct
      ),
    
    dox =
      as.character(
        meta_row$dox
      ),
    
    mycoplasma =
      as.character(
        meta_row$mycoplasma
      ),
    
    score =
      ssgsea_scores[
        ,
        i
      ],
    
    stringsAsFactors =
      FALSE
  )
}


ssgsea_long <- do.call(
  rbind,
  score_long_list
)


rownames(
  ssgsea_long
) <- NULL


write.csv(
  
  ssgsea_long,
  
  file.path(
    outdir_step9,
    "scores",
    "CKQN8P_ssGSEA_scores_long.csv"
  ),
  
  row.names = FALSE
)


# ============================================================
# 9.13 GROUP MEANS AND SD
# ============================================================

group_levels <- levels(
  meta$group
)


group_mean <- sapply(
  
  group_levels,
  
  function(g) {
    
    rowMeans(
      ssgsea_scores[
        ,
        meta$group == g,
        drop = FALSE
      ]
    )
  }
)


group_sd <- sapply(
  
  group_levels,
  
  function(g) {
    
    apply(
      ssgsea_scores[
        ,
        meta$group == g,
        drop = FALSE
      ],
      1,
      sd
    )
  }
)


rownames(
  group_mean
) <- rownames(
  ssgsea_scores
)


rownames(
  group_sd
) <- rownames(
  ssgsea_scores
)


colnames(
  group_mean
) <- group_levels


colnames(
  group_sd
) <- group_levels


group_summary <- data.frame(
  
  pathway =
    rownames(
      ssgsea_scores
    ),
  
  collection =
    pathway_collection$collection,
  
  stringsAsFactors =
    FALSE
)


for (g in group_levels) {
  
  group_summary[[
    paste0(
      "mean_",
      g
    )
  ]] <- group_mean[
    ,
    g
  ]
  
  
  group_summary[[
    paste0(
      "sd_",
      g
    )
  ]] <- group_sd[
    ,
    g
  ]
}


write.csv(
  
  group_summary,
  
  file.path(
    outdir_step9,
    "scores",
    "CKQN8P_ssGSEA_group_summary.csv"
  ),
  
  row.names = FALSE
)


# ============================================================
# 9.14 PATHWAY-LEVEL DESIGN
# ============================================================

design_pathway <- model.matrix(
  
  ~ 0 + group,
  
  data =
    meta
)


colnames(
  design_pathway
) <- levels(
  meta$group
)


rownames(
  design_pathway
) <- meta$sample_id


contrast_pathway <- limma::makeContrasts(
  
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
  
  levels =
    design_pathway
)


cat("\n========================================\n")
cat("=== PATHWAY DESIGN ===\n")
cat("========================================\n")


cat(
  "Design rank:",
  qr(
    design_pathway
  )$rank,
  "/",
  ncol(
    design_pathway
  ),
  "\n"
)


print(
  contrast_pathway
)


# ============================================================
# 9.15 LIMMA ON ssGSEA SCORES
#
# IMPORTANT:
#
# limma's output column is normally called logFC.
#
# Here it is NOT log fold change.
#
# It is a DIFFERENCE IN ssGSEA SCORE.
#
# Therefore we rename it delta_score.
# ============================================================

fit_pathway <- limma::lmFit(
  
  ssgsea_scores,
  
  design_pathway
)


fit_pathway <- limma::contrasts.fit(
  
  fit_pathway,
  
  contrast_pathway
)


fit_pathway <- limma::eBayes(
  
  fit_pathway,
  
  robust = TRUE
)


# ============================================================
# 9.16 EXTRACT PATHWAY CONTRAST RESULTS
# ============================================================

pathway_results <- list()


extract_pathway_result <- function(
    contrast_name
) {
  
  tab <- limma::topTable(
    
    fit_pathway,
    
    coef =
      contrast_name,
    
    number =
      Inf,
    
    sort.by =
      "none",
    
    adjust.method =
      "BH"
  )
  
  
  tab$pathway <- rownames(
    tab
  )
  
  
  rownames(
    tab
  ) <- NULL
  
  
  names(tab)[
    names(tab) ==
      "logFC"
  ] <- "delta_score"
  
  
  names(tab)[
    names(tab) ==
      "AveExpr"
  ] <- "mean_ssGSEA_score"
  
  
  names(tab)[
    names(tab) ==
      "adj.P.Val"
  ] <- "FDR_global"
  
  
  tab$collection <- pathway_collection$collection[
    match(
      tab$pathway,
      pathway_collection$pathway
    )
  ]
  
  
  tab$pathway_size <- pathway_collection$size[
    match(
      tab$pathway,
      pathway_collection$pathway
    )
  ]
  
  
  # ----------------------------------------------------------
  # FDR within each pathway database
  # ----------------------------------------------------------
  
  tab$FDR_within_collection <- ave(
    
    tab$P.Value,
    
    tab$collection,
    
    FUN = function(p) {
      
      p.adjust(
        p,
        method = "BH"
      )
    }
  )
  
  
  # ----------------------------------------------------------
  # Group means
  # ----------------------------------------------------------
  
  for (g in group_levels) {
    
    tab[[
      paste0(
        "mean_",
        g
      )
    ]] <- group_mean[
      tab$pathway,
      g
    ]
    
    
    tab[[
      paste0(
        "sd_",
        g
      )
    ]] <- group_sd[
      tab$pathway,
      g
    ]
  }
  
  
  tab$contrast <-
    contrast_name
  
  
  tab
}


for (
  nm in colnames(
    contrast_pathway
  )
) {
  
  pathway_results[[
    nm
  ]] <- extract_pathway_result(
    nm
  )
}


# ============================================================
# 9.17 EXPORT ALL CONTRASTS
# ============================================================

for (
  nm in names(
    pathway_results
  )
) {
  
  write.csv(
    
    pathway_results[[
      nm
    ]],
    
    file.path(
      outdir_step9,
      "contrasts",
      paste0(
        nm,
        "_ssGSEA_limma.csv"
      )
    ),
    
    row.names = FALSE
  )
}


pathway_results_all <- do.call(
  
  rbind,
  
  pathway_results
)


rownames(
  pathway_results_all
) <- NULL


write.csv(
  
  pathway_results_all,
  
  file.path(
    outdir_step9,
    "CKQN8P_ssGSEA_limma_all_contrasts.csv"
  ),
  
  row.names = FALSE
)


# ============================================================
# 9.18 SUMMARY FUNCTION
# ============================================================

summarize_pathway_contrast <- function(
    contrast_name
) {
  
  x <- pathway_results[[
    contrast_name
  ]]
  
  
  do.call(
    
    rbind,
    
    lapply(
      
      unique(
        x$collection
      ),
      
      function(coll) {
        
        y <- x[
          x$collection ==
            coll,
          ,
          drop = FALSE
        ]
        
        
        sig_within <- (
          !is.na(
            y$FDR_within_collection
          ) &
            y$FDR_within_collection < 0.05
        )
        
        
        sig_global <- (
          !is.na(
            y$FDR_global
          ) &
            y$FDR_global < 0.05
        )
        
        
        data.frame(
          
          contrast =
            contrast_name,
          
          collection =
            coll,
          
          tested =
            nrow(y),
          
          FDR05_within_collection =
            sum(
              sig_within
            ),
          
          positive_within =
            sum(
              sig_within &
                y$delta_score > 0
            ),
          
          negative_within =
            sum(
              sig_within &
                y$delta_score < 0
            ),
          
          FDR05_global =
            sum(
              sig_global
            ),
          
          stringsAsFactors =
            FALSE
        )
      }
    )
  )
}


pathway_contrast_summary <- do.call(
  
  rbind,
  
  lapply(
    names(
      pathway_results
    ),
    summarize_pathway_contrast
  )
)


rownames(
  pathway_contrast_summary
) <- NULL


cat("\n========================================\n")
cat("=== ssGSEA PATHWAY CONTRAST SUMMARY ===\n")
cat("========================================\n")


print(
  pathway_contrast_summary,
  row.names = FALSE
)


write.table(
  
  pathway_contrast_summary,
  
  file.path(
    outdir_step9,
    "CKQN8P_ssGSEA_contrast_summary.tsv"
  ),
  
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)


# ============================================================
# 9.19 C3 FOCUS
#
# C3 =
# shBclaf1_DOX - shCT_DOX
#
# This is the comparison requested by the researcher.
# ============================================================

C3_ssgsea <- pathway_results[[
  "C3_shBclaf1_vs_shCT_at_DOX"
]]


C3_ssgsea <- C3_ssgsea[
  order(
    C3_ssgsea$FDR_within_collection,
    -abs(
      C3_ssgsea$delta_score
    ),
    na.last = TRUE
  ),
  ,
  drop = FALSE
]


C3_sig <- C3_ssgsea[
  !is.na(
    C3_ssgsea$FDR_within_collection
  ) &
    C3_ssgsea$FDR_within_collection < 0.05,
  ,
  drop = FALSE
]


cat("\n========================================\n")
cat("=== C3 ssGSEA SUMMARY ===\n")
cat("========================================\n")


cat(
  "Comparison: shBclaf1_DOX - shCT_DOX\n"
)


for (
  coll in c(
    "Hallmark",
    "Reactome",
    "KEGG_MEDICUS"
  )
) {
  
  x <- C3_sig[
    C3_sig$collection ==
      coll,
    ,
    drop = FALSE
  ]
  
  
  cat(
    "\n",
    coll,
    "\n",
    sep = ""
  )
  
  
  cat(
    "Significant:",
    nrow(x),
    "\n"
  )
  
  
  cat(
    "Higher in shBclaf1_DOX:",
    sum(
      x$delta_score > 0
    ),
    "\n"
  )
  
  
  cat(
    "Lower in shBclaf1_DOX:",
    sum(
      x$delta_score < 0
    ),
    "\n"
  )
}


# ============================================================
# 9.20 TOP C3 BY COLLECTION
# ============================================================

cat("\n========================================\n")
cat("=== TOP C3 PATHWAY ACTIVITY - HALLMARK ===\n")
cat("========================================\n")


print(
  
  head(
    C3_ssgsea[
      C3_ssgsea$collection ==
        "Hallmark",
      c(
        "pathway",
        "delta_score",
        "t",
        "P.Value",
        "FDR_within_collection",
        "mean_shCT_DOX",
        "mean_shBclaf1_DOX"
      ),
      drop = FALSE
    ],
    20
  ),
  
  row.names = FALSE
)


cat("\n========================================\n")
cat("=== TOP C3 PATHWAY ACTIVITY - REACTOME ===\n")
cat("========================================\n")


print(
  
  head(
    C3_ssgsea[
      C3_ssgsea$collection ==
        "Reactome",
      c(
        "pathway",
        "delta_score",
        "t",
        "P.Value",
        "FDR_within_collection",
        "mean_shCT_DOX",
        "mean_shBclaf1_DOX"
      ),
      drop = FALSE
    ],
    30
  ),
  
  row.names = FALSE
)


cat("\n========================================\n")
cat("=== TOP C3 PATHWAY ACTIVITY - KEGG ===\n")
cat("========================================\n")


print(
  
  head(
    C3_ssgsea[
      C3_ssgsea$collection ==
        "KEGG_MEDICUS",
      c(
        "pathway",
        "delta_score",
        "t",
        "P.Value",
        "FDR_within_collection",
        "mean_shCT_DOX",
        "mean_shBclaf1_DOX"
      ),
      drop = FALSE
    ],
    20
  ),
  
  row.names = FALSE
)


write.csv(
  
  C3_ssgsea,
  
  file.path(
    outdir_step9,
    "C3_focus",
    "C3_all_pathway_activity.csv"
  ),
  
  row.names = FALSE
)


write.csv(
  
  C3_sig,
  
  file.path(
    outdir_step9,
    "C3_focus",
    "C3_pathway_activity_FDR05.csv"
  ),
  
  row.names = FALSE
)


# ============================================================
# 9.21 C5 FOCUS
# ============================================================

C5_ssgsea <- pathway_results[[
  "C5_interaction"
]]


C5_ssgsea <- C5_ssgsea[
  order(
    C5_ssgsea$FDR_within_collection,
    -abs(
      C5_ssgsea$delta_score
    ),
    na.last = TRUE
  ),
  ,
  drop = FALSE
]


C5_sig <- C5_ssgsea[
  !is.na(
    C5_ssgsea$FDR_within_collection
  ) &
    C5_ssgsea$FDR_within_collection < 0.05,
  ,
  drop = FALSE
]


cat("\n========================================\n")
cat("=== C5 ssGSEA SUMMARY ===\n")
cat("========================================\n")


for (
  coll in c(
    "Hallmark",
    "Reactome",
    "KEGG_MEDICUS"
  )
) {
  
  x <- C5_sig[
    C5_sig$collection ==
      coll,
    ,
    drop = FALSE
  ]
  
  
  cat(
    "\n",
    coll,
    "\n",
    sep = ""
  )
  
  
  cat(
    "Significant interaction scores:",
    nrow(x),
    "\n"
  )
  
  
  cat(
    "Positive:",
    sum(
      x$delta_score > 0
    ),
    "\n"
  )
  
  
  cat(
    "Negative:",
    sum(
      x$delta_score < 0
    ),
    "\n"
  )
}


write.csv(
  
  C5_ssgsea,
  
  file.path(
    outdir_step9,
    "C5_focus",
    "C5_all_pathway_activity.csv"
  ),
  
  row.names = FALSE
)


write.csv(
  
  C5_sig,
  
  file.path(
    outdir_step9,
    "C5_focus",
    "C5_pathway_activity_FDR05.csv"
  ),
  
  row.names = FALSE
)


# ============================================================
# 9.22 GSEA vs ssGSEA CONSISTENCY
#
# GSEA:
# pathway enrichment in ranked differential-expression signal
#
# ssGSEA + limma:
# sample-level pathway score difference
#
# Same transcriptomic data, different representation.
# ============================================================

get_gsea_table <- function(
    result_object,
    contrast_name,
    collection_name
) {
  
  x <- result_object[[
    contrast_name
  ]]$table
  
  
  data.frame(
    
    pathway =
      x$pathway,
    
    collection =
      collection_name,
    
    GSEA_NES =
      x$NES,
    
    GSEA_FDR =
      x$padj,
    
    stringsAsFactors =
      FALSE
  )
}


# ------------------------------------------------------------
# C3 GSEA
# ------------------------------------------------------------

C3_gsea <- rbind(
  
  get_gsea_table(
    hallmark_results,
    "C3_shBclaf1_vs_shCT_at_DOX",
    "Hallmark"
  ),
  
  get_gsea_table(
    reactome_results,
    "C3_shBclaf1_vs_shCT_at_DOX",
    "Reactome"
  ),
  
  get_gsea_table(
    kegg_results,
    "C3_shBclaf1_vs_shCT_at_DOX",
    "KEGG_MEDICUS"
  )
)


C3_crossmethod <- merge(
  
  C3_ssgsea,
  
  C3_gsea,
  
  by = c(
    "pathway",
    "collection"
  ),
  
  all = FALSE
)


C3_crossmethod$same_direction <- (
  sign(
    C3_crossmethod$delta_score
  ) ==
    sign(
      C3_crossmethod$GSEA_NES
    )
)


C3_crossmethod$sig_GSEA <- (
  !is.na(
    C3_crossmethod$GSEA_FDR
  ) &
    C3_crossmethod$GSEA_FDR < 0.05
)


C3_crossmethod$sig_ssGSEA <- (
  !is.na(
    C3_crossmethod$FDR_within_collection
  ) &
    C3_crossmethod$FDR_within_collection < 0.05
)


C3_crossmethod$sig_both <- (
  C3_crossmethod$sig_GSEA &
    C3_crossmethod$sig_ssGSEA
)


# ------------------------------------------------------------
# C5 GSEA
# ------------------------------------------------------------

C5_gsea <- rbind(
  
  get_gsea_table(
    hallmark_results,
    "C5_interaction",
    "Hallmark"
  ),
  
  get_gsea_table(
    reactome_results,
    "C5_interaction",
    "Reactome"
  ),
  
  get_gsea_table(
    kegg_results,
    "C5_interaction",
    "KEGG_MEDICUS"
  )
)


C5_crossmethod <- merge(
  
  C5_ssgsea,
  
  C5_gsea,
  
  by = c(
    "pathway",
    "collection"
  ),
  
  all = FALSE
)


C5_crossmethod$same_direction <- (
  sign(
    C5_crossmethod$delta_score
  ) ==
    sign(
      C5_crossmethod$GSEA_NES
    )
)


C5_crossmethod$sig_GSEA <- (
  !is.na(
    C5_crossmethod$GSEA_FDR
  ) &
    C5_crossmethod$GSEA_FDR < 0.05
)


C5_crossmethod$sig_ssGSEA <- (
  !is.na(
    C5_crossmethod$FDR_within_collection
  ) &
    C5_crossmethod$FDR_within_collection < 0.05
)


C5_crossmethod$sig_both <- (
  C5_crossmethod$sig_GSEA &
    C5_crossmethod$sig_ssGSEA
)


# ============================================================
# 9.23 CROSS-METHOD SUMMARY
# ============================================================

crossmethod_summary <- data.frame()


for (
  contrast_label in c(
    "C3",
    "C5"
  )
) {
  
  x <- if (
    contrast_label ==
    "C3"
  ) {
    
    C3_crossmethod
    
  } else {
    
    C5_crossmethod
  }
  
  
  for (
    coll in unique(
      x$collection
    )
  ) {
    
    y <- x[
      x$collection ==
        coll,
      ,
      drop = FALSE
    ]
    
    
    both <- (
      y$sig_both
    )
    
    
    crossmethod_summary <- rbind(
      
      crossmethod_summary,
      
      data.frame(
        
        contrast =
          contrast_label,
        
        collection =
          coll,
        
        pathways =
          nrow(y),
        
        pearson_delta_vs_NES =
          cor(
            y$delta_score,
            y$GSEA_NES,
            method = "pearson"
          ),
        
        spearman_delta_vs_NES =
          cor(
            y$delta_score,
            y$GSEA_NES,
            method = "spearman"
          ),
        
        significant_both =
          sum(both),
        
        same_direction_both =
          sum(
            both &
              y$same_direction
          ),
        
        opposite_direction_both =
          sum(
            both &
              !y$same_direction
          ),
        
        stringsAsFactors =
          FALSE
      )
    )
  }
}


cat("\n========================================\n")
cat("=== GSEA vs ssGSEA CONSISTENCY ===\n")
cat("========================================\n")


print(
  crossmethod_summary,
  row.names = FALSE
)


write.csv(
  
  C3_crossmethod,
  
  file.path(
    outdir_step9,
    "C3_focus",
    "C3_GSEA_vs_ssGSEA.csv"
  ),
  
  row.names = FALSE
)


write.csv(
  
  C5_crossmethod,
  
  file.path(
    outdir_step9,
    "C5_focus",
    "C5_GSEA_vs_ssGSEA.csv"
  ),
  
  row.names = FALSE
)


write.table(
  
  crossmethod_summary,
  
  file.path(
    outdir_step9,
    "GSEA_vs_ssGSEA_consistency_summary.tsv"
  ),
  
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)


# ============================================================
# 9.24 PRIORITY BIOLOGICAL MODULES
#
# Same biological module logic adopted in corrected Step 8.
#
# This affects interpretation only.
# It does NOT alter statistics.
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
  
  
  if (
    length(hits) == 0
  ) {
    
    return(
      "other"
    )
  }
  
  
  paste(
    hits,
    collapse = ";"
  )
}


C3_ssgsea$priority_module <- vapply(
  
  C3_ssgsea$pathway,
  
  assign_priority_modules,
  
  character(1)
)


C5_ssgsea$priority_module <- vapply(
  
  C5_ssgsea$pathway,
  
  assign_priority_modules,
  
  character(1)
)


C3_priority <- C3_ssgsea[
  C3_ssgsea$priority_module !=
    "other" &
    C3_ssgsea$FDR_within_collection < 0.05,
  ,
  drop = FALSE
]


C5_priority <- C5_ssgsea[
  C5_ssgsea$priority_module !=
    "other" &
    C5_ssgsea$FDR_within_collection < 0.05,
  ,
  drop = FALSE
]


write.csv(
  
  C3_priority,
  
  file.path(
    outdir_step9,
    "C3_focus",
    "C3_priority_pathway_activity.csv"
  ),
  
  row.names = FALSE
)


write.csv(
  
  C5_priority,
  
  file.path(
    outdir_step9,
    "C5_focus",
    "C5_priority_pathway_activity.csv"
  ),
  
  row.names = FALSE
)


# ============================================================
# 9.25 PCA OF SAMPLE-LEVEL PATHWAY SCORES
#
# Standardize each pathway across samples before PCA so that
# pathways with wider raw score range do not dominate.
# ============================================================

score_z <- t(
  scale(
    t(
      ssgsea_scores
    )
  )
)


score_z[
  !is.finite(
    score_z
  )
] <- 0


pathway_pca <- prcomp(
  
  t(
    score_z
  ),
  
  center = TRUE,
  
  scale. = FALSE
)


pathway_pca_variance <- (
  100 *
    pathway_pca$sdev^2 /
    sum(
      pathway_pca$sdev^2
    )
)


pathway_pca_df <- data.frame(
  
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
  
  PC1 =
    pathway_pca$x[
      ,
      1
    ],
  
  PC2 =
    pathway_pca$x[
      ,
      2
    ],
  
  stringsAsFactors =
    FALSE
)


cat("\n========================================\n")
cat("=== PATHWAY PCA ===\n")
cat("========================================\n")


cat(
  "PC1:",
  round(
    pathway_pca_variance[1],
    2
  ),
  "%\n"
)


cat(
  "PC2:",
  round(
    pathway_pca_variance[2],
    2
  ),
  "%\n"
)


# ============================================================
# 9.26 PCA PLOT
# ============================================================

png(
  
  file.path(
    outdir_step9,
    "plots",
    "ssGSEA_pathway_PCA.png"
  ),
  
  width = 1800,
  height = 1600,
  res = 200
)


plot(
  
  pathway_pca_df$PC1,
  
  pathway_pca_df$PC2,
  
  pch = 19,
  
  cex = 1.4,
  
  col = as.integer(
    pathway_pca_df$group
  ),
  
  xlab = paste0(
    "PC1 (",
    round(
      pathway_pca_variance[1],
      2
    ),
    "%)"
  ),
  
  ylab = paste0(
    "PC2 (",
    round(
      pathway_pca_variance[2],
      2
    ),
    "%)"
  ),
  
  main =
    "CKQN8P - ssGSEA pathway activity PCA"
)


text(
  
  pathway_pca_df$PC1,
  
  pathway_pca_df$PC2,
  
  labels = sub(
    "CKQN8P_",
    "",
    pathway_pca_df$sample_id
  ),
  
  pos = 3,
  
  cex = 0.8
)


legend(
  
  "topright",
  
  legend =
    levels(
      meta$group
    ),
  
  col =
    seq_along(
      levels(
        meta$group
      )
    ),
  
  pch = 19,
  
  bty = "n"
)


dev.off()


write.csv(
  
  pathway_pca_df,
  
  file.path(
    outdir_step9,
    "scores",
    "ssGSEA_pathway_PCA_coordinates.csv"
  ),
  
  row.names = FALSE
)


# ============================================================
# 9.27 SELECT BALANCED C3 PANEL FOR VISUALIZATION
#
# We deliberately avoid allowing Reactome's much larger
# collection to completely dominate the figure.
#
# Target:
#
# 8 Hallmark
# 12 Reactome
# 7 KEGG
# ============================================================

select_top_collection <- function(
    x,
    collection_name,
    n
) {
  
  y <- x[
    x$collection ==
      collection_name,
    ,
    drop = FALSE
  ]
  
  
  y <- y[
    order(
      y$FDR_within_collection,
      -abs(
        y$delta_score
      )
    ),
    ,
    drop = FALSE
  ]
  
  
  sig <- y[
    !is.na(
      y$FDR_within_collection
    ) &
      y$FDR_within_collection < 0.05,
    ,
    drop = FALSE
  ]
  
  
  if (
    nrow(sig) >= n
  ) {
    
    return(
      head(
        sig$pathway,
        n
      )
    )
  }
  
  
  head(
    y$pathway,
    n
  )
}


C3_heatmap_pathways <- unique(
  c(
    
    select_top_collection(
      C3_ssgsea,
      "Hallmark",
      8
    ),
    
    select_top_collection(
      C3_ssgsea,
      "Reactome",
      12
    ),
    
    select_top_collection(
      C3_ssgsea,
      "KEGG_MEDICUS",
      7
    )
  )
)


C3_heatmap_matrix <- ssgsea_scores[
  C3_heatmap_pathways,
  meta$sample_id,
  drop = FALSE
]


# row z-score

C3_heatmap_matrix_z <- t(
  scale(
    t(
      C3_heatmap_matrix
    )
  )
)


C3_heatmap_matrix_z[
  !is.finite(
    C3_heatmap_matrix_z
  )
] <- 0


# cleaner labels

C3_heatmap_labels <- rownames(
  C3_heatmap_matrix_z
)


C3_heatmap_labels <- sub(
  "^HALLMARK_",
  "",
  C3_heatmap_labels
)


C3_heatmap_labels <- sub(
  "^REACTOME_",
  "",
  C3_heatmap_labels
)


C3_heatmap_labels <- sub(
  "^KEGG_MEDICUS_",
  "",
  C3_heatmap_labels
)


C3_heatmap_labels <- make.unique(
  C3_heatmap_labels
)


rownames(
  C3_heatmap_matrix_z
) <- C3_heatmap_labels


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


# ============================================================
# 9.28 C3 HEATMAP
# ============================================================

pheatmap::pheatmap(
  
  C3_heatmap_matrix_z,
  
  cluster_rows =
    TRUE,
  
  cluster_cols =
    FALSE,
  
  annotation_col =
    annotation_col,
  
  show_colnames =
    TRUE,
  
  fontsize_row =
    6,
  
  fontsize_col =
    8,
  
  border_color =
    NA,
  
  main =
    "C3-focused ssGSEA pathway activity",
  
  filename =
    file.path(
      outdir_step9,
      "plots",
      "C3_ssGSEA_pathway_heatmap.png"
    ),
  
  width =
    12,
  
  height =
    10
)


# ============================================================
# 9.29 C3 DOX-ONLY BOXPLOTS
#
# Directly visualizes the comparison requested by the
# researcher:
#
# shCT_DOX vs shBclaf1_DOX
# ============================================================

C3_boxplot_pathways <- unique(
  c(
    
    select_top_collection(
      C3_ssgsea,
      "Hallmark",
      3
    ),
    
    select_top_collection(
      C3_ssgsea,
      "Reactome",
      4
    ),
    
    select_top_collection(
      C3_ssgsea,
      "KEGG_MEDICUS",
      3
    )
  )
)


dox_samples <- meta$dox ==
  "DOX"


pdf(
  
  file.path(
    outdir_step9,
    "plots",
    "C3_top_pathway_activity_DOX_only_boxplots.pdf"
  ),
  
  width = 11,
  height = 8.5
)


par(
  mfrow = c(
    2,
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
  pathway in C3_boxplot_pathways
) {
  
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
  
  
  pathway_label <- sub(
    "^HALLMARK_",
    "",
    pathway
  )
  
  
  pathway_label <- sub(
    "^REACTOME_",
    "",
    pathway_label
  )
  
  
  pathway_label <- sub(
    "^KEGG_MEDICUS_",
    "",
    pathway_label
  )
  
  
  boxplot(
    
    score ~ group,
    
    data =
      plot_data,
    
    las = 2,
    
    ylab =
      "ssGSEA score",
    
    main =
      pathway_label,
    
    outline =
      FALSE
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
# 9.30 EXPORT VISUALIZATION PANEL
# ============================================================

C3_visualization_panel <- C3_ssgsea[
  C3_ssgsea$pathway %in%
    C3_heatmap_pathways,
  ,
  drop = FALSE
]


write.csv(
  
  C3_visualization_panel,
  
  file.path(
    outdir_step9,
    "C3_focus",
    "C3_visualization_pathway_panel.csv"
  ),
  
  row.names = FALSE
)


# ============================================================
# 9.31 CREATE RESEARCHER-FACING C3 TABLE
#
# This is probably the most useful single table for answering:
#
# "doxo shBclaf1 vs doxo H9c2"
# ============================================================

C3_researcher_table <- C3_crossmethod[
  ,
  c(
    "collection",
    "pathway",
    "mean_shCT_DOX",
    "mean_shBclaf1_DOX",
    "delta_score",
    "P.Value",
    "FDR_within_collection",
    "GSEA_NES",
    "GSEA_FDR",
    "same_direction"
  ),
  drop = FALSE
]


C3_researcher_table <- C3_researcher_table[
  order(
    C3_researcher_table$FDR_within_collection,
    C3_researcher_table$GSEA_FDR,
    -abs(
      C3_researcher_table$delta_score
    )
  ),
  ,
  drop = FALSE
]


write.csv(
  
  C3_researcher_table,
  
  file.path(
    outdir_step9,
    "C3_focus",
    "C3_researcher_pathway_activity_table.csv"
  ),
  
  row.names = FALSE
)


# ============================================================
# 9.32 PROVENANCE
# ============================================================

step9_provenance <- data.frame(
  
  parameter = c(
    
    "analysis",
    
    "primary_method",
    
    "expression_input",
    
    "input_genes",
    
    "samples",
    
    "Hallmark_sets",
    
    "Reactome_sets",
    
    "KEGG_MEDICUS_sets",
    
    "total_gene_sets",
    
    "ssGSEA_alpha",
    
    "ssGSEA_normalize",
    
    "ssGSEA_minSize",
    
    "ssGSEA_maxSize",
    
    "parallelization",
    
    "pathway_statistics",
    
    "pathway_FDR_primary",
    
    "C3_definition",
    
    "C5_definition",
    
    "MSigDB_Reactome_version",
    
    "MSigDB_KEGG_version",
    
    "GSVA_version",
    
    "limma_version"
  ),
  
  value = c(
    
    "sample-level pathway enrichment/activity",
    
    "ssGSEA",
    
    "TMM-normalized logCPM, prior.count=2",
    
    nrow(
      logCPM_step9
    ),
    
    ncol(
      logCPM_step9
    ),
    
    length(
      hallmark_pathways
    ),
    
    length(
      reactome_pathways
    ),
    
    length(
      kegg_pathways
    ),
    
    length(
      all_pathways
    ),
    
    0.25,
    
    TRUE,
    
    15,
    
    500,
    
    "BiocParallel SerialParam",
    
    "limma on ssGSEA scores",
    
    "BH FDR within collection",
    
    "shBclaf1_DOX - shCT_DOX",
    
    paste0(
      "(shBclaf1_DOX-shBclaf1_CT) - ",
      "(shCT_DOX-shCT_CT)"
    ),
    
    paste(
      reactome_collection$db_version,
      collapse = ";"
    ),
    
    paste(
      kegg_collection$db_version,
      collapse = ";"
    ),
    
    as.character(
      packageVersion(
        "GSVA"
      )
    ),
    
    as.character(
      packageVersion(
        "limma"
      )
    )
  ),
  
  stringsAsFactors = FALSE
)


write.table(
  
  step9_provenance,
  
  file.path(
    outdir_step9,
    "CKQN8P_step9_provenance.tsv"
  ),
  
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)


# ============================================================
# 9.33 SAVE STATE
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
    
    logCPM =
      logCPM_step9,
    
    hallmark_pathways =
      hallmark_pathways,
    
    reactome_pathways =
      reactome_pathways,
    
    kegg_pathways =
      kegg_pathways,
    
    all_pathways =
      all_pathways,
    
    pathway_collection =
      pathway_collection,
    
    ssgsea_scores =
      ssgsea_scores,
    
    group_mean =
      group_mean,
    
    group_sd =
      group_sd,
    
    design_pathway =
      design_pathway,
    
    contrast_pathway =
      contrast_pathway,
    
    fit_pathway =
      fit_pathway,
    
    pathway_results =
      pathway_results,
    
    pathway_contrast_summary =
      pathway_contrast_summary,
    
    C3_ssgsea =
      C3_ssgsea,
    
    C3_sig =
      C3_sig,
    
    C5_ssgsea =
      C5_ssgsea,
    
    C5_sig =
      C5_sig,
    
    C3_crossmethod =
      C3_crossmethod,
    
    C5_crossmethod =
      C5_crossmethod,
    
    crossmethod_summary =
      crossmethod_summary,
    
    C3_priority =
      C3_priority,
    
    C5_priority =
      C5_priority,
    
    pathway_pca =
      pathway_pca,
    
    pathway_pca_df =
      pathway_pca_df,
    
    C3_visualization_panel =
      C3_visualization_panel,
    
    C3_researcher_table =
      C3_researcher_table,
    
    outdir_step9 =
      outdir_step9
    
  ),
  
  file.path(
    outdir_step9,
    "CKQN8P_step9_state.rds"
  )
)


# ============================================================
# 9.34 SESSION INFO
# ============================================================

writeLines(
  
  capture.output(
    sessionInfo()
  ),
  
  file.path(
    outdir_step9,
    "sessionInfo.txt"
  )
)


# ============================================================
# 9.35 FINAL SUMMARY
# ============================================================

cat("\n========================================\n")
cat("=== STEP 9 SUMMARY ===\n")
cat("========================================\n")


cat(
  "Input genes:",
  nrow(
    logCPM_step9
  ),
  "\n"
)


cat(
  "Samples:",
  ncol(
    logCPM_step9
  ),
  "\n"
)


cat(
  "Hallmark pathways:",
  length(
    hallmark_pathways
  ),
  "\n"
)


cat(
  "Reactome pathways:",
  length(
    reactome_pathways
  ),
  "\n"
)


cat(
  "KEGG MEDICUS pathways:",
  length(
    kegg_pathways
  ),
  "\n"
)


cat(
  "Total pathways:",
  length(
    all_pathways
  ),
  "\n"
)


cat(
  "ssGSEA pathways returned:",
  nrow(
    ssgsea_scores
  ),
  "\n"
)


cat("\nC3 significant pathway activity:\n")


for (
  coll in c(
    "Hallmark",
    "Reactome",
    "KEGG_MEDICUS"
  )
) {
  
  x <- C3_sig[
    C3_sig$collection ==
      coll,
    ,
    drop = FALSE
  ]
  
  
  cat(
    coll,
    ":",
    nrow(x),
    "(",
    sum(
      x$delta_score > 0
    ),
    "higher in shBclaf1_DOX,",
    sum(
      x$delta_score < 0
    ),
    "lower )\n"
  )
}


cat("\nC5 significant pathway interactions:\n")


for (
  coll in c(
    "Hallmark",
    "Reactome",
    "KEGG_MEDICUS"
  )
) {
  
  x <- C5_sig[
    C5_sig$collection ==
      coll,
    ,
    drop = FALSE
  ]
  
  
  cat(
    coll,
    ":",
    nrow(x),
    "\n"
  )
}


cat("\nPathway PCA:\n")


cat(
  "PC1:",
  round(
    pathway_pca_variance[1],
    2
  ),
  "%\n"
)


cat(
  "PC2:",
  round(
    pathway_pca_variance[2],
    2
  ),
  "%\n"
)


cat(
  "\nOutput directory:",
  outdir_step9,
  "\n"
)


cat(
  "\nState file:\n",
  file.path(
    outdir_step9,
    "CKQN8P_step9_state.rds"
  ),
  "\n"
)