# =============================================================================
# CKQN8P — Exporta vias × genes para a planilha de consulta
# Junta, para as 1059 vias testadas (Hallmark 49, Reactome 898, KEGG MEDICUS 112):
#   - membros de cada via no universo testado (12.232 genes)
#   - GSEA (fgsea) nos 5 contrastes, ssGSEA+limma em C3 e C5
#   - genes de leading edge em C3 e C5
#   - status de via robusta em C3, módulo e grupo não redundante (etapa 10)
#   - estatísticas edgeR de cada gene nos 5 contrastes
# Nada é recalculado: só leitura dos resultados das etapas 3, 6, 8, 9 e 10.
# Execução (a partir de analise_Rstudio/): Rscript planilha_vias_genes/exportar_vias_genes.R
# Saída: planilha_vias_genes/tmp/*.tsv (lidas por montar_planilha.py)
# =============================================================================

suppressPackageStartupMessages(library(edgeR))
out <- "planilha_vias_genes/tmp"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

CON <- c(C1 = "C1_DOX_in_shCT", C2 = "C2_shBclaf1_vs_shCT_at_CT",
         C3 = "C3_shBclaf1_vs_shCT_at_DOX", C4 = "C4_DOX_in_shBclaf1",
         C5 = "C5_interaction")

s9 <- readRDS("step9_pathway_activity/CKQN8P_step9_state.rds")
sets <- s9$all_pathways
coll <- s9$pathway_collection
stopifnot(length(sets) == 1059, all(names(sets) %in% coll$pathway))

# --- GSEA (fgsea) nos 5 contrastes -------------------------------------------
read_gsea <- function(k) {
  h <- read.csv("step6_Hallmark_GSEA/CKQN8P_Hallmark_fgsea_all_contrasts.csv")
  h <- h[h$contrast == CON[[k]], ]
  r <- read.csv(file.path("step8_Reactome_KEGG/Reactome", paste0(CON[[k]], "_Reactome_fgsea.csv")))
  g <- read.csv(file.path("step8_Reactome_KEGG/KEGG_MEDICUS", paste0(CON[[k]], "_KEGG_MEDICUS_fgsea.csv")))
  cols <- c("pathway", "NES", "padj", "leadingEdge_gene_id")
  x <- rbind(h[, cols], r[, cols], g[, cols])
  stopifnot(!anyDuplicated(x$pathway))
  names(x)[2:4] <- paste0(c("NES_", "FDR_", "LE_"), k)
  x
}
gsea <- Reduce(function(a, b) merge(a, b, by = "pathway", all = TRUE), lapply(names(CON), read_gsea))
stopifnot(nrow(gsea) == 1059)

# --- ssGSEA + limma (C3 e C5) ------------------------------------------------
ss <- function(k) {
  x <- s9$pathway_results[[CON[[k]]]]
  data.frame(pathway = x$pathway, d = x$delta_score, f = x$FDR_within_collection) |>
    setNames(c("pathway", paste0("ssGSEA_delta_", k), paste0("ssGSEA_FDR_", k)))
}
ssg <- merge(ss("C3"), ss("C5"), by = "pathway")

# --- via robusta em C3, módulo, grupo (etapa 10) ------------------------------
rob <- read.csv("step10_final_synthesis/tables/C3_robust_pathways_full_context.csv")
rob <- rob[, c("pathway", "primary_module", "redundancy_cluster", "context_class")]
rep68 <- read.csv("step10_final_synthesis/tables/C3_representative_pathways.csv")
rob$representante <- rob$pathway %in% rep68$pathway

vias <- merge(coll, gsea, by = "pathway")
vias <- merge(vias, ssg, by = "pathway", all.x = TRUE)
vias <- merge(vias, rob, by = "pathway", all.x = TRUE)
vias$robusta_C3 <- !is.na(vias$primary_module)
stopifnot(sum(vias$robusta_C3) == 125, nrow(vias) == 1059)

# --- membros de cada via -------------------------------------------------------
memb <- data.frame(pathway = rep(names(sets), lengths(sets)), gene_id = unlist(sets, use.names = FALSE))
le_flag <- function(k) {
  le <- strsplit(setNames(gsea[[paste0("LE_", k)]], gsea$pathway), ";")
  key <- paste(rep(names(le), lengths(le)), unlist(le))
  paste(memb$pathway, memb$gene_id) %in% key
}
memb$LE_C3 <- le_flag("C3")
memb$LE_C5 <- le_flag("C5")

# --- estatísticas por gene (edgeR) --------------------------------------------
genes <- NULL
for (k in names(CON)) {
  e <- read.csv(file.path("step3_edgeR", paste0(CON[[k]], "_edgeR_full.csv")))
  e <- e[, c("gene_id", "gene_name", "logCPM", "logFC", "FDR")]
  names(e)[4:5] <- paste0(c("logFC_", "FDR_"), k)
  if (is.null(genes)) genes <- e else genes <- merge(genes, e[, c("gene_id", paste0(c("logFC_", "FDR_"), k))], by = "gene_id")
}
stopifnot(nrow(genes) == 12232, all(memb$gene_id %in% genes$gene_id))

vias$n_genes <- lengths(sets)[vias$pathway]
vias$n_LE_C3 <- tapply(memb$LE_C3, memb$pathway, sum)[vias$pathway]
vias$n_LE_C5 <- tapply(memb$LE_C5, memb$pathway, sum)[vias$pathway]
vias <- vias[, setdiff(names(vias), paste0("LE_", names(CON)))]

write.table(vias, file.path(out, "vias.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
write.table(memb, file.path(out, "membros.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(genes, file.path(out, "genes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
cat("vias:", nrow(vias), " pares via-gene:", nrow(memb), " genes:", nrow(genes), "\n")
