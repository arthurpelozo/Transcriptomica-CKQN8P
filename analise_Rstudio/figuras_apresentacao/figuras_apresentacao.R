# =============================================================================
# CKQN8P — Figuras para apresentação científica
# Gera todas as figuras em um estilo único a partir dos resultados das etapas
# 2–10 (nenhuma estatística é recalculada, exceto logCPM/z-score para o
# heatmap de genes e a correlação PC2 x mapeamento, ambos descritivos).
#
# Execução (a partir de analise_Rstudio/):
#   Rscript figuras_apresentacao/figuras_apresentacao.R
# Saída: figuras_apresentacao/png (300 dpi) e figuras_apresentacao/pdf (vetor)
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2); library(ggrepel); library(patchwork)
  library(dplyr); library(tidyr); library(scales)
  library(igraph); library(ggraph); library(edgeR)
})

set.seed(20261120)
OUT_PNG <- "figuras_apresentacao/png"
OUT_PDF <- "figuras_apresentacao/pdf"
dir.create(OUT_PNG, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_PDF, recursive = TRUE, showWarnings = FALSE)

# -----------------------------------------------------------------------------
# Paleta (validada: CVD all-pairs ΔE >= 17, normal-vision >= 19.5)
#   matiz = constructo (azul shCT, laranja/vermelho shBclaf1)
#   claro = CT, escuro = DOX
# Divergente: azul (maior em shCT_DOX / menor em shBclaf1_DOX) <-> vermelho
# -----------------------------------------------------------------------------
GRP_LEVELS <- c("shCT_CT", "shCT_DOX", "shBclaf1_CT", "shBclaf1_DOX")
GRP_COL <- c(shCT_CT = "#5598e7", shCT_DOX = "#184f95",
             shBclaf1_CT = "#eb6834", shBclaf1_DOX = "#a8262b")
GRP_LAB <- c(shCT_CT = "shCT · CT", shCT_DOX = "shCT · DOX",
             shBclaf1_CT = "shBclaf1 · CT", shBclaf1_DOX = "shBclaf1 · DOX")
DIV_LO  <- "#2a78d6"; DIV_HI <- "#e34948"; DIV_MID <- "#f0efec"
DIV_LO_D <- "#184f95"; DIV_HI_D <- "#a8262b"
COLL_COL <- c(Hallmark = "#1baf7a", Reactome = "#6250d6", KEGG_MEDICUS = "#eda100")
COLL_SHP <- c(Hallmark = 16, Reactome = 15, KEGG_MEDICUS = 17)
INK <- "#0b0b0b"; INK2 <- "#52514e"; MUTED <- "#898781"
GRID <- "#e1e0d9"; AXIS <- "#c3c2b7"; NEUTRAL <- "#bdbcb6"
FONT <- "Arial"

theme_pres <- function(base = 14) {
  theme_minimal(base_size = base, base_family = FONT) +
    theme(
      plot.background  = element_rect(fill = "white", colour = NA),
      panel.background = element_rect(fill = "white", colour = NA),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = GRID, linewidth = 0.3),
      axis.line        = element_line(colour = AXIS, linewidth = 0.4),
      axis.ticks       = element_line(colour = AXIS, linewidth = 0.4),
      axis.text        = element_text(colour = INK2),
      axis.title       = element_text(colour = INK),
      plot.title       = element_text(colour = INK, face = "bold", size = base + 3),
      plot.subtitle    = element_text(colour = INK2, size = base - 1),
      plot.caption     = element_text(colour = MUTED, size = base - 4, hjust = 0),
      plot.title.position = "plot", plot.caption.position = "plot",
      legend.title     = element_text(colour = INK2, size = base - 2),
      legend.text      = element_text(colour = INK, size = base - 2),
      strip.text       = element_text(colour = INK, face = "bold", size = base - 1, hjust = 0),
      plot.tag         = element_text(colour = INK, face = "bold", size = base + 4)
    )
}
theme_set(theme_pres())

save_fig <- function(p, name, w = 10, h = 5.625) {
  ggsave(file.path(OUT_PNG, paste0(name, ".png")), p, width = w, height = h,
         dpi = 300, device = ragg::agg_png, bg = "white")
  ggsave(file.path(OUT_PDF, paste0(name, ".pdf")), p, width = w, height = h,
         device = cairo_pdf, bg = "white")
  message("ok: ", name)
}

fmt_int <- function(x) format(x, big.mark = ".", decimal.mark = ",", scientific = FALSE, trim = TRUE)
fmt_dec <- function(x, d = 2) formatC(x, format = "f", digits = d, decimal.mark = ",")

pretty_path <- function(x) {
  x <- sub("^(HALLMARK|REACTOME|KEGG_MEDICUS_REFERENCE|KEGG_MEDICUS)_", "", x)
  x <- gsub("_", " ", x)
  x <- tools::toTitleCase(tolower(x))
  x <- gsub("\\bEcm\\b", "ECM", x); x <- gsub("\\bMyc\\b", "MYC", x)
  x <- gsub("\\bE2f\\b", "E2F", x); x <- gsub("\\bRrna\\b", "rRNA", x)
  x <- gsub("\\bTrna\\b", "tRNA", x); x <- gsub("\\bDna\\b", "DNA", x)
  x <- gsub("\\bRna\\b", "RNA", x); x <- gsub("\\bUv\\b", "UV", x)
  x <- gsub("\\bMtorc1\\b", "mTORC1", x); x <- gsub("\\bItga b\\b", "ITGA/B", x)
  x <- gsub("\\bFak\\b", "FAK", x); x <- gsub("\\bCdc42\\b", "CDC42", x)
  x <- gsub("\\bRac\\b", "RAC", x); x <- gsub("\\bRhoa\\b", "RHOA", x)
  x <- gsub("\\bRhog\\b", "RHOG", x); x <- gsub("\\bRhogef\\b", "RHOGEF", x)
  x <- gsub("\\bRhogap\\b", "RHOGAP", x); x <- gsub("\\bTgf\\b", "TGF", x)
  x <- gsub("\\bIl2\\b", "IL2", x); x <- gsub("\\bStat5\\b", "STAT5", x)
  x <- gsub("\\bKras\\b", "KRAS", x); x <- gsub("\\bI Biogenesis\\b", "I Biogenesis", x)
  x <- gsub("Complex i ", "Complex I ", x)
  x
}

MODULE_LAB <- c(
  ECM_adhesion_cytoskeleton = "ECM / adesão / citoesqueleto",
  muscle_contractile        = "Programa contrátil",
  TGF_hypoxia_angiogenesis  = "TGF / hipóxia / angiogênese",
  immune_inflammatory       = "Imune / inflamatório",
  growth_metabolism_MYC     = "MYC / crescimento / metabolismo",
  translation_RNA_ribosome  = "RNA / tradução / ribossomo",
  mitochondrial_respiration = "Respiração mitocondrial",
  cell_cycle_DNA_damage     = "Ciclo celular / DNA",
  other                     = "Outros")

# -----------------------------------------------------------------------------
# Dados
# -----------------------------------------------------------------------------
map_s   <- read.csv("step2_QC/mapping_QC_by_sample.csv")
pca     <- read.csv("step2_QC/PCA_coordinates.csv")
wcor    <- read.csv("step2_QC/within_group_correlations.csv")
degsum  <- read.delim("step3_edgeR/CKQN8P_edgeR_contrast_summary.tsv")
bcl     <- read.csv("step4_Bclaf1_DOX_C5/Bclaf1_expression_by_sample.csv")
c1c4    <- read.csv("step4_Bclaf1_DOX_C5/DOX_response_C1_vs_C4.csv")
c3      <- read.csv("step3_edgeR/C3_shBclaf1_vs_shCT_at_DOX_edgeR_full.csv")
vend_s  <- read.delim("step5_vendor_validation/CKQN8P_ours_vs_vendor_summary.tsv")
vend3   <- read.csv("step5_vendor_validation/C3_shBclaf1_vs_shCT_at_DOX_ours_vs_vendor_merged.csv")
hdec    <- read.csv("step7_Hallmark_decomposition/Hallmark_all_contrasts_decomposition.csv")
gvs     <- read.csv("step9_pathway_activity/C3_focus/C3_GSEA_vs_ssGSEA.csv")
scores  <- read.csv("step9_pathway_activity/scores/CKQN8P_ssGSEA_scores_long.csv")
clus    <- read.csv("step10_final_synthesis/tables/C3_nonredundant_clusters.csv")
rep68   <- read.csv("step10_final_synthesis/tables/C3_representative_pathways.csv")
nodes   <- read.delim("step10_final_synthesis/final_pathway_gene_analysis/tables/Figure_D_network_nodes.tsv")
edges   <- read.delim("step10_final_synthesis/final_pathway_gene_analysis/tables/Figure_D_network_edges.tsv")
dge     <- readRDS("step3_edgeR/CKQN8P_final_DGEList.rds")

grp_factor <- function(x) factor(x, levels = GRP_LEVELS)

# =============================================================================
# 01 — Desenho experimental 2x2 e contrastes
# =============================================================================
box <- data.frame(
  group = GRP_LEVELS,
  x = c(1, 2, 1, 2), y = c(2, 2, 1, 1),
  lab = c("shCT · CT\nCKQN8P_1–4", "shCT · DOX\nCKQN8P_5–8",
          "shBclaf1 · CT\nCKQN8P_9–12", "shBclaf1 · DOX\nCKQN8P_13–16"))
w <- 0.34; h <- 0.27
arr <- data.frame(
  x    = c(1 + w, 1, 2, 1 + w),
  xend = c(2 - w, 1, 2, 2 - w),
  y    = c(2, 2 - h, 2 - h, 1),
  yend = c(2, 1 + h, 1 + h, 1),
  lab  = c("C1", "C2", "C3", "C4"),
  lx = c(1.5, 0.80, 2.20, 1.5), ly = c(2.09, 1.5, 1.5, 0.91),
  desc = c("DOX em\nshCT", "shBclaf1 vs shCT\nsem DOX", "shBclaf1 vs shCT\nsob DOX", "DOX em\nshBclaf1"))
p01 <- ggplot() +
  geom_tile(data = box, aes(x, y, fill = group), width = 2 * w, height = 2 * h,
            colour = "white", linewidth = 1.2) +
  geom_text(data = box, aes(x, y, label = lab), colour = "white", family = FONT,
            fontface = "bold", size = 5, lineheight = 1.05) +
  geom_segment(data = arr, aes(x = x, xend = xend, y = y, yend = yend),
               colour = INK2, linewidth = 0.7,
               arrow = arrow(length = unit(2.5, "mm"), type = "closed")) +
  geom_label(data = arr, aes(lx, ly, label = lab), family = FONT, fontface = "bold",
             size = 4.6, border.colour = NA, fill = "white",
             colour = ifelse(arr$lab == "C3", DIV_HI_D, INK)) +
  geom_text(data = arr, aes(lx + c(0, -0.07, 0.07, 0), ly + c(0.09, 0, 0, -0.09),
                            label = desc,
                            hjust = c(0.5, 1, 0, 0.5), vjust = c(0, 0.5, 0.5, 1)),
            family = FONT, size = 3.7, lineheight = 0.95,
            colour = ifelse(arr$lab == "C3", DIV_HI_D, INK2),
            fontface = ifelse(arr$lab == "C3", "bold", "plain")) +
  annotate("text", x = 2.27, y = 1.36, label = "contraste prioritário", hjust = 0,
           family = FONT, size = 3.5, colour = DIV_HI_D, fontface = "italic") +
  annotate("label", x = 1.5, y = 0.42,
           label = "C5 (interação) = C4 − C1 = C3 − C2\n“A resposta à DOX difere entre os dois contextos?”",
           family = FONT, size = 4.2, colour = INK, fill = "#f6f5f2", border.colour = NA,
           lineheight = 1.05, label.padding = unit(3, "mm")) +
  annotate("text", x = c(1, 2), y = 2.62, label = c("Controle (CT)", "Doxorrubicina (DOX)"),
           family = FONT, size = 4.6, colour = INK, fontface = "bold") +
  annotate("text", x = 0.22, y = c(2, 1), label = c("shCT", "shBclaf1"),
           family = FONT, size = 4.6, colour = INK, fontface = "bold", angle = 90) +
  scale_fill_manual(values = GRP_COL, guide = "none") +
  coord_cartesian(xlim = c(0.1, 2.75), ylim = c(0.25, 2.7), clip = "off") +
  labs(caption = "H9c2 (Rattus norvegicus) · 4 réplicas por grupo · RNA-seq 3′ single-end com UMI · 314,8 milhões de reads") +
  theme_void(base_family = FONT) +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        plot.caption = element_text(colour = MUTED, size = 10, hjust = 0.5),
        plot.margin = margin(10, 10, 10, 10))
save_fig(p01, "01_desenho_experimental", w = 10, h = 6.2)

# =============================================================================
# 02 — Pipeline analítico
# =============================================================================
steps <- data.frame(
  id = 1:10,
  phase = c(rep("Processamento", 4), rep("Expressão gênica", 3), rep("Vias biológicas", 3)),
  title = c("FASTQ (16)", "QC + fastp", "STAR → UMI-tools", "featureCounts",
            "Matriz + auditoria", "filterByExpr + TMM", "edgeR · 5 contrastes",
            "GSEA (fgsea)", "ssGSEA + limma", "Integração"),
  sub = c("314,8 M reads", "Q30 95,6→97,1%", "GRCr8 + ERCC\nforward-stranded", "piloto CKQN8P_1\nr = 0,99945",
          "43.452 genes", "12.232 genes\ntestados", "FDR < 0,05\nBenjamini–Hochberg",
          "Hallmark · Reactome\nKEGG MEDICUS", "1.059 vias\n× 16 amostras", "125 vias → 68 grupos\nJaccard ≥ 0,25"))
steps$col <- c(1:4, 1:3, 1:3)
steps$row <- c(rep(3, 4), rep(2, 3), rep(1, 3))
steps$x <- steps$col * 2.6
BOXW <- 2.3
PH_COL <- c("Processamento" = "#52514e", "Expressão gênica" = "#184f95", "Vias biológicas" = "#a8262b")
links <- steps %>% group_by(phase) %>% arrange(col) %>%
  mutate(xend = lead(x), yend = lead(row)) %>% filter(!is.na(xend)) %>% ungroup()
p02 <- ggplot(steps) +
  geom_segment(data = links, aes(x = x + BOXW / 2, xend = xend - BOXW / 2, y = row, yend = yend),
               colour = AXIS, linewidth = 0.8, arrow = arrow(length = unit(2.2, "mm"), type = "closed")) +
  annotate("segment", x = 4 * 2.6, xend = 1 * 2.6, y = 2.62, yend = 2.38, colour = AXIS,
           linewidth = 0.8, arrow = arrow(length = unit(2.2, "mm"), type = "closed")) +
  annotate("segment", x = 3 * 2.6, xend = 1 * 2.6, y = 1.62, yend = 1.38, colour = AXIS,
           linewidth = 0.8, arrow = arrow(length = unit(2.2, "mm"), type = "closed")) +
  geom_tile(aes(x, row, colour = phase), width = BOXW, height = 0.62, fill = "white", linewidth = 0.9) +
  geom_text(aes(x, row + 0.1, label = title), family = FONT, fontface = "bold", size = 3.8, colour = INK) +
  geom_text(aes(x, row - 0.13, label = sub), family = FONT, size = 3.2, colour = INK2, lineheight = 0.9) +
  geom_text(data = distinct(steps, phase, row), aes(x = 0.9, y = row, label = phase, colour = phase),
            family = FONT, fontface = "bold", size = 4.2, hjust = 1) +
  annotate("text", x = 7.8 + 1.3, y = 2.42, hjust = 0, label = "Validação vs fornecedor:\nPearson logFC ≥ 0,9999",
           family = FONT, size = 3.2, colour = INK2, lineheight = 0.9) +
  scale_colour_manual(values = PH_COL, guide = "none") +
  coord_cartesian(xlim = c(-1.6, 11.6), ylim = c(0.6, 3.4), clip = "off") +
  labs(caption = "Etapa piloto (CKQN8P_1) reproduzida no Galaxy; análise completa em R 4.5.1 (edgeR 4.8.0, fgsea 1.36.0, GSVA 2.4.1, limma 3.66.0, MSigDB 2025.1.Hs)") +
  theme_void(base_family = FONT) +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        plot.caption = element_text(colour = MUTED, size = 9.5, hjust = 0.5),
        plot.margin = margin(10, 14, 10, 10))
save_fig(p02, "02_pipeline", w = 11, h = 5.2)

# =============================================================================
# 03 — Validação técnica (piloto + fornecedor)
# =============================================================================
pilot <- data.frame(
  metric = c("Mapeamento total (%)", "Soma das contagens (M)", "Genes com contagem > 0"),
  vendor = c(77.74, 6.301, 18151), ours = c(77.20, 6.268, 18495))
pilot$lab_v <- c("77,7", "6,301", "18.151"); pilot$lab_o <- c("77,2", "6,268", "18.495")
pA <- ggplot(pilot, aes(y = factor(metric, levels = rev(metric)))) +
  geom_text(aes(x = 1, label = lab_v), family = FONT, size = 5.4, colour = INK) +
  geom_text(aes(x = 2, label = lab_o), family = FONT, size = 5.4, colour = INK, fontface = "bold") +
  annotate("text", x = c(1, 2), y = 3.65, label = c("Fornecedor", "Independente"),
           family = FONT, size = 3.9, colour = INK2) +
  annotate("text", x = 1.5, y = 0.25, family = FONT, size = 3.9, colour = INK, lineheight = 1.1,
           label = "Contagens gene a gene: Pearson 0,99945 · Spearman 0,987\nDiferença total −0,53% · 97,3% dos genes (≥10 contagens) a ±0,25 log2") +
  scale_x_continuous(limits = c(0.5, 2.5)) +
  coord_cartesian(ylim = c(0, 3.8), clip = "off") +
  labs(tag = "A", title = "Piloto CKQN8P_1: FASTQ → contagens", y = NULL, x = NULL) +
  theme_pres(13) + theme(axis.line = element_blank(), axis.ticks = element_blank(),
                         axis.text.x = element_blank(), panel.grid.major = element_blank(),
                         axis.text.y = element_text(colour = INK, size = 12))
r3 <- cor(vend3$logFC_ours, vend3$logFC_vendor)
pB <- ggplot(vend3, aes(logFC_vendor, logFC_ours)) +
  geom_abline(slope = 1, intercept = 0, colour = AXIS, linewidth = 0.5, linetype = "22") +
  geom_point(size = 0.6, alpha = 0.35, colour = DIV_LO_D, stroke = 0) +
  annotate("text", x = -7.5, y = 9, hjust = 0, family = FONT, size = 4, colour = INK,
           label = paste0("Pearson r = ", fmt_dec(r3, 4), "\n", fmt_int(nrow(vend3)), " genes em comum")) +
  coord_equal() +
  labs(tag = "B", title = "C3: logFC local vs fornecedor", x = "log2FC (fornecedor)", y = "log2FC (análise local)") +
  theme_pres(13)
vj <- vend_s %>% transmute(contrast = sub("_.*", "", contrast), Pearson = pearson_logFC,
                           `Mesma direção` = percent_same_direction / 100, Jaccard = jaccard_FDR05) %>%
  pivot_longer(-contrast)
vj$name <- factor(vj$name, levels = rev(c("Pearson", "Mesma direção", "Jaccard")),
                  labels = rev(c("Pearson (log2FC)", "Genes com mesma direção", "Jaccard (genes FDR < 0,05)")))
vj$lab <- ifelse(grepl("Pearson", vj$name), fmt_dec(vj$value, 4),
                 ifelse(grepl("direção", vj$name), paste0(fmt_dec(100 * vj$value, 1), "%"), fmt_dec(vj$value, 3)))
pC <- ggplot(vj, aes(contrast, name)) +
  geom_tile(fill = "#eef3fa", colour = "white", linewidth = 2) +
  geom_text(aes(label = lab), family = FONT, size = 5, colour = INK) +
  scale_x_discrete(position = "top", labels = c(C1 = "C1\nDOX em shCT", C2 = "C2\nshBclaf1 vs shCT (CT)",
                                                C3 = "C3\nshBclaf1 vs shCT (DOX)", C4 = "C4\nDOX em shBclaf1")) +
  labs(tag = "C", title = "Concordância com os 4 contrastes do fornecedor", x = NULL, y = NULL,
       caption = "Nenhum gene significativo nos dois resultados com direção oposta. Validação técnica/reprodutiva: os dois pipelines usam as mesmas amostras.") +
  theme_pres(12) + theme(panel.grid.major = element_blank(), axis.line = element_blank(), axis.ticks = element_blank(),
                         axis.text = element_text(colour = INK, size = 12))
p03 <- (pA | pB) / pC + plot_layout(heights = c(1.5, 0.75))
save_fig(p03, "03_validacao_tecnica", w = 11.5, h = 7.6)

# =============================================================================
# 04 — PCA
# =============================================================================
pca$group <- grp_factor(pca$group)
cent <- pca %>% group_by(group) %>% summarise(PC1 = mean(PC1), PC2 = mean(PC2))
cent$nudge_y <- ifelse(cent$PC2 > 0, 9, -9)
p04 <- ggplot(pca, aes(PC1, PC2, colour = group)) +
  geom_hline(yintercept = 0, colour = GRID) + geom_vline(xintercept = 0, colour = GRID) +
  geom_point(size = 4.2, alpha = 0.95) +
  geom_text(data = cent, aes(PC1, PC2 + nudge_y, label = GRP_LAB[as.character(group)]),
            family = FONT, fontface = "bold", size = 4.6, show.legend = FALSE) +
  annotate("segment", x = -55, xend = 55, y = -72, yend = -72, colour = INK2,
           arrow = arrow(length = unit(2.5, "mm"), ends = "both", type = "closed")) +
  annotate("text", x = 0, y = -78, label = "PC1: tratamento (CT ↔ DOX)", family = FONT, size = 4, colour = INK2) +
  annotate("segment", x = 112, xend = 112, y = -35, yend = 40, colour = INK2,
           arrow = arrow(length = unit(2.5, "mm"), ends = "both", type = "closed")) +
  annotate("text", x = 117, y = 2, label = "PC2: constructo", family = FONT, size = 4, colour = INK2, angle = 90) +
  scale_colour_manual(values = GRP_COL, labels = GRP_LAB, name = NULL) +
  scale_x_continuous(limits = c(-95, 120)) + scale_y_continuous(limits = c(-82, 75)) +
  labs(x = "PC1 (64,7% da variância)", y = "PC2 (26,0%)",
       caption = paste0("PCA sobre logCPM normalizado por TMM. Correlação entre réplicas do mesmo grupo: r = ",
                        fmt_dec(min(wcor$min_cor), 3), "–", fmt_dec(max(wcor$max_cor), 3),
                        " (Pearson, logCPM).")) +
  theme(legend.position = "none")
save_fig(p04, "04_PCA", w = 9, h = 6)

# =============================================================================
# 05 — Ponto de atenção: mapeamento, Mycoplasma e PC2
# =============================================================================
map_s$group <- grp_factor(map_s$group)
map_s$sample <- factor(sub("CKQN8P_", "", map_s$sample_id), levels = as.character(1:16))
map_s$myco <- ifelse(grepl("detected", map_s$mycoplasma) & !grepl("not", map_s$mycoplasma),
                     "M. hyorhinis detectado", "Não detectado")
pA5 <- ggplot(map_s, aes(sample, mapped_pct, fill = group)) +
  geom_col(width = 0.78) +
  geom_text(aes(label = fmt_dec(mapped_pct, 0)), vjust = -0.4, size = 3.2, family = FONT, colour = INK) +
  geom_tile(aes(y = -7, fill = NULL), height = 6, width = 0.78,
            fill = ifelse(map_s$myco == "Não detectado", "white", "#52514e"),
            colour = "#52514e", linewidth = 0.3) +
  annotate("text", x = 0.3, y = -7, label = "Mycoplasma", hjust = 1, family = FONT, size = 3.4, colour = INK2) +
  annotate("text", x = 4.5, y = -15, label = "M. hyorhinis detectado (1–8)", family = FONT, size = 3.6, colour = INK) +
  annotate("text", x = 12.5, y = -15, label = "não detectado (9–16)", family = FONT, size = 3.6, colour = INK) +
  scale_fill_manual(values = GRP_COL, labels = GRP_LAB, name = NULL) +
  scale_y_continuous(breaks = seq(0, 100, 25), labels = function(x) paste0(x, "%")) +
  coord_cartesian(ylim = c(-17, 105), clip = "off") +
  labs(tag = "A", x = "Amostra (CKQN8P_)", y = "Reads mapeadas") +
  theme(legend.position = "top", panel.grid.major.x = element_blank(),
        plot.margin = margin(5, 5, 5, 40))
pc <- merge(pca[, c("sample_id", "PC2")], map_s[, c("sample_id", "mapped_pct", "group")])
r_pc2 <- cor(pc$PC2, pc$mapped_pct)
pB5 <- ggplot(pc, aes(mapped_pct, PC2, colour = group)) +
  geom_point(size = 3.6) +
  annotate("text", x = 70, y = 62, hjust = 0, family = FONT, size = 4.2, colour = INK,
           label = paste0("r = ", fmt_dec(r_pc2, 2))) +
  scale_colour_manual(values = GRP_COL, guide = "none") +
  scale_x_continuous(labels = function(x) paste0(x, "%")) +
  labs(tag = "B", x = "Reads mapeadas", y = "PC2 (constructo)")
p05 <- (pA5 | pB5) + plot_layout(widths = c(2.1, 1)) +
  plot_annotation(caption = "Mycoplasma: alerta do relatório do fornecedor. Mesmo instrumento, corrida, flowcell e lane para as 16 amostras (cabeçalhos FASTQ).\nConstructo, contaminação e taxa de mapeamento coincidem perfeitamente: C2/C3 comparam contextos experimentais completos, não o efeito isolado de Bclaf1.",
                  theme = theme_pres(12))
save_fig(p05, "05_QC_mapeamento_mycoplasma", w = 12, h = 5.8)

# =============================================================================
# 06 — Bclaf1 (knockdown)
# =============================================================================
bcl$group <- grp_factor(bcl$group)
bm <- bcl %>% group_by(group) %>% summarise(m = mean(Bclaf1_CPM))
p06 <- ggplot(bcl, aes(group, Bclaf1_CPM, colour = group)) +
  geom_col(data = bm, aes(group, m, fill = group), inherit.aes = FALSE, width = 0.62, alpha = 0.22) +
  geom_point(position = position_jitter(width = 0.08, height = 0, seed = 1), size = 3.4) +
  geom_errorbar(data = bm, aes(x = group, ymin = m, ymax = m, colour = group), inherit.aes = FALSE,
                width = 0.42, linewidth = 1) +
  geom_text(data = bm, aes(group, m, label = fmt_dec(m, 1)), inherit.aes = FALSE,
            vjust = -1.2, hjust = -0.35, family = FONT, size = 4, colour = INK) +
  annotate("segment", x = 1, xend = 3, y = 150, yend = 150, colour = INK2) +
  annotate("text", x = 2, y = 156, label = "−70%  (log2FC −1,73; FDR 4×10⁻¹⁵)", family = FONT, size = 3.9, colour = INK) +
  annotate("segment", x = 2, xend = 4, y = 170, yend = 170, colour = INK2) +
  annotate("text", x = 3, y = 176, label = "−95%  (log2FC −4,24; FDR 6×10⁻²¹)", family = FONT, size = 3.9, colour = INK) +
  scale_colour_manual(values = GRP_COL, guide = "none") + scale_fill_manual(values = GRP_COL, guide = "none") +
  scale_x_discrete(labels = GRP_LAB) +
  scale_y_continuous(limits = c(0, 182), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Bclaf1 (CPM normalizado)",
       caption = "Gene identificado por ENSRNOG00000058050 (anotado como “Mtfr2” no GTF Ensembl 114 usado). Pontos = réplicas; barra = média.\nInteração C5 para o próprio alvo: log2FC −2,51, FDR 1,3×10⁻¹¹ (8º gene mais significativo do C5).") +
  theme(panel.grid.major.x = element_blank())
save_fig(p06, "06_Bclaf1_knockdown", w = 9, h = 6)

# =============================================================================
# 07 — Número de genes diferencialmente expressos por contraste
# =============================================================================
CON_LAB <- c(C1_DOX_in_shCT = "C1 · DOX em shCT", C2_shBclaf1_vs_shCT_at_CT = "C2 · shBclaf1 vs shCT (CT)",
             C3_shBclaf1_vs_shCT_at_DOX = "C3 · shBclaf1 vs shCT (DOX)", C4_DOX_in_shBclaf1 = "C4 · DOX em shBclaf1",
             C5_interaction = "C5 · interação")
dd <- degsum %>% transmute(contrast, up_all = FDR05_positive, dn_all = FDR05_negative,
                           up_fc = FDR05_FC2_positive, dn_fc = FDR05_FC2_negative, tot = FDR05)
dd$lab <- factor(CON_LAB[dd$contrast], levels = rev(CON_LAB))
dl <- bind_rows(
  dd %>% transmute(lab, dir = "up", tier = "FDR < 0,05", v = up_all - up_fc),
  dd %>% transmute(lab, dir = "up", tier = "FDR < 0,05 e |log2FC| ≥ 1", v = up_fc),
  dd %>% transmute(lab, dir = "dn", tier = "FDR < 0,05", v = -(dn_all - dn_fc)),
  dd %>% transmute(lab, dir = "dn", tier = "FDR < 0,05 e |log2FC| ≥ 1", v = -dn_fc))
dl$fillk <- paste(dl$dir, dl$tier)
dl$tier <- factor(dl$tier, levels = c("FDR < 0,05", "FDR < 0,05 e |log2FC| ≥ 1"))
FILL7 <- c("up FDR < 0,05" = "#f2b1a8", "up FDR < 0,05 e |log2FC| ≥ 1" = DIV_HI,
           "dn FDR < 0,05" = "#a9c8f0", "dn FDR < 0,05 e |log2FC| ≥ 1" = DIV_LO)
p07 <- ggplot(dl, aes(v, lab, fill = fillk)) +
  geom_col(width = 0.66, position = position_stack(reverse = FALSE)) +
  geom_vline(xintercept = 0, colour = INK2, linewidth = 0.5) +
  geom_text(data = dd, aes(x = up_all + 150, y = lab, label = fmt_int(up_all)), inherit.aes = FALSE,
            hjust = 0, family = FONT, size = 3.9, colour = INK) +
  geom_text(data = dd, aes(x = -dn_all - 150, y = lab, label = fmt_int(dn_all)), inherit.aes = FALSE,
            hjust = 1, family = FONT, size = 3.9, colour = INK) +
  geom_text(data = dd, aes(x = 6900, y = lab, label = fmt_int(tot)), inherit.aes = FALSE,
            hjust = 1, family = FONT, size = 4.2, colour = INK, fontface = "bold") +
  annotate("text", x = 6900, y = 5.62, label = "Total", hjust = 1, family = FONT, size = 3.7, colour = INK2) +
  annotate("text", x = -3000, y = 5.62, label = "← menor no 1º grupo", family = FONT, size = 3.7, colour = INK2) +
  annotate("text", x = 3000, y = 5.62, label = "maior no 1º grupo →", family = FONT, size = 3.7, colour = INK2) +
  scale_fill_manual(values = FILL7, breaks = c("dn FDR < 0,05 e |log2FC| ≥ 1", "dn FDR < 0,05"),
                    labels = c("FDR < 0,05 e |log2FC| ≥ 1 (≥ 2×)", "FDR < 0,05"), name = NULL) +
  scale_x_continuous(limits = c(-6800, 6950), breaks = seq(-6000, 6000, 2000),
                     labels = function(x) fmt_int(abs(x))) +
  coord_cartesian(clip = "off") +
  labs(x = "Genes diferencialmente expressos (de 12.232 testados)", y = NULL,
       caption = "edgeR quasi-likelihood robusto, design ~0 + grupo; correção de Benjamini–Hochberg por contraste. Tom escuro = subconjunto com |log2FC| ≥ 1.\n“1º grupo” = primeiro termo do contraste (ex.: C3 = shBclaf1_DOX − shCT_DOX).") +
  theme(legend.position = "bottom", panel.grid.major.y = element_blank(),
        axis.text.y = element_text(colour = INK, size = 12))
save_fig(p07, "07_DEGs_por_contraste", w = 11, h = 5.8)

# =============================================================================
# 08 — Volcano C3
# =============================================================================
c3$cls <- with(c3, ifelse(FDR < 0.05 & logFC >= 1, "up", ifelse(FDR < 0.05 & logFC <= -1, "dn",
                    ifelse(FDR < 0.05, "sig", "ns"))))
c3$mlog <- -log10(c3$FDR)
lab_genes <- c("Postn", "Tnc", "Fbln5", "Mylk", "Casq2", "Cnn1", "Krt14", "Krt7", "Krt8",
               "Ptcd3", "Mrpl35", "Nqo1", "Immt", "Mtfr2")
gl <- c3 %>% filter(gene_name %in% lab_genes) %>%
  mutate(lab = ifelse(gene_name == "Mtfr2", "Bclaf1*", gene_name))
VCOL <- c(up = DIV_HI, dn = DIV_LO, sig = "#bdbcb6", ns = "#dddcd6")
p08 <- ggplot(c3, aes(logFC, mlog)) +
  geom_point(data = filter(c3, cls %in% c("ns", "sig")), aes(colour = cls), size = 0.7, stroke = 0) +
  geom_point(data = filter(c3, cls %in% c("up", "dn")), aes(colour = cls), size = 0.9, alpha = 0.75, stroke = 0) +
  geom_hline(yintercept = -log10(0.05), colour = MUTED, linetype = "22", linewidth = 0.4) +
  geom_vline(xintercept = c(-1, 1), colour = MUTED, linetype = "22", linewidth = 0.4) +
  geom_point(data = gl, shape = 21, size = 2.6, fill = NA, colour = INK, stroke = 0.6) +
  geom_text_repel(data = gl, aes(label = lab), family = FONT, size = 4, colour = INK, fontface = "italic",
                  box.padding = 0.5, point.padding = 0.3, min.segment.length = 0, segment.colour = INK2,
                  segment.size = 0.3, max.overlaps = Inf, seed = 3) +
  annotate("text", x = -8.3, y = 34, hjust = 0, vjust = 1, family = FONT, size = 4.1, colour = DIV_LO_D, fontface = "bold",
           label = paste0("Menor em shBclaf1·DOX: ", fmt_int(sum(c3$cls == "dn")), " genes (≥ 2×)")) +
  annotate("text", x = 12.4, y = 34, hjust = 1, vjust = 1, family = FONT, size = 4.1, colour = DIV_HI_D, fontface = "bold",
           label = paste0("Maior em shBclaf1·DOX: ", fmt_int(sum(c3$cls == "up")), " genes (≥ 2×)")) +
  scale_colour_manual(values = VCOL, guide = "none") +
  scale_y_continuous(limits = c(0, 34), breaks = seq(0, 30, 10), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "log2FC (shBclaf1·DOX − shCT·DOX)", y = expression(-log[10]~"FDR"),
       caption = "C3: 6.957 genes com FDR < 0,05 (3.418 maiores, 3.539 menores); cinza = FDR < 0,05 com |log2FC| < 1.\n*Bclaf1 = ENSRNOG00000058050 (anotado como Mtfr2).")
save_fig(p08, "08_volcano_C3", w = 10, h = 6.2)

# =============================================================================
# 09 — Resposta à DOX: C1 vs C4
# =============================================================================
c1c4$both <- with(c1c4, FDR_shCT < 0.05 & FDR_shBclaf1 < 0.05)
c1c4$same <- sign(c1c4$logFC_shCT) == sign(c1c4$logFC_shBclaf1)
r14 <- cor(c1c4$logFC_shCT, c1c4$logFC_shBclaf1)
nb <- sum(c1c4$both); ns_ <- sum(c1c4$both & c1c4$same)
p09 <- ggplot(c1c4, aes(logFC_shCT, logFC_shBclaf1)) +
  geom_hline(yintercept = 0, colour = AXIS) + geom_vline(xintercept = 0, colour = AXIS) +
  geom_abline(slope = 1, intercept = 0, colour = MUTED, linetype = "22") +
  geom_point(data = filter(c1c4, !both), colour = "#d4d3cd", size = 0.6, stroke = 0) +
  geom_point(data = filter(c1c4, both & same), colour = DIV_LO_D, size = 0.7, alpha = 0.45, stroke = 0) +
  geom_point(data = filter(c1c4, both & !same), colour = DIV_HI, size = 1.1, stroke = 0) +
  annotate("text", x = -9.5, y = 9.5, hjust = 0, vjust = 1, family = FONT, size = 4.2, colour = INK, lineheight = 1.1,
           label = paste0("Pearson r = ", fmt_dec(r14, 3), "\n",
                          fmt_int(nb), " genes significativos nos dois\n",
                          fmt_dec(100 * ns_ / nb, 1), "% com a mesma direção")) +
  annotate("text", x = 9.5, y = -9.5, hjust = 1, vjust = 0, family = FONT, size = 3.8, colour = DIV_HI_D,
           label = paste0(fmt_int(nb - ns_), " com direção oposta")) +
  coord_equal(xlim = c(-10, 10), ylim = c(-10, 10)) +
  labs(x = "log2FC da DOX em shCT (C1)", y = "log2FC da DOX em shBclaf1 (C4)",
       caption = "Azul = FDR < 0,05 em C1 e C4, mesma direção; vermelho = direção oposta;\ncinza = não significativo em ambos. Núcleo comum de resposta à DOX; o C5 (3.493 genes)\ncaptura diferenças de magnitude sobre essa resposta compartilhada.")
save_fig(p09, "09_resposta_DOX_C1_vs_C4", w = 8.5, h = 7.5)

# =============================================================================
# 10 — Hallmark: NES nos 5 contrastes (vias significativas em C3 ou C5)
# =============================================================================
hl <- hdec %>% filter(FDR_C3 < 0.05 | FDR_C5 < 0.05) %>%
  select(pathway, starts_with("NES_"), starts_with("FDR_")) %>%
  pivot_longer(-pathway, names_to = c(".value", "contrast"), names_sep = "_")
ordH <- hdec %>% filter(FDR_C3 < 0.05 | FDR_C5 < 0.05) %>% arrange(NES_C3) %>% pull(pathway)
hl$pathway <- factor(hl$pathway, levels = ordH, labels = pretty_path(ordH))
hl$contrast <- factor(hl$contrast, levels = paste0("C", 1:5),
                      labels = c("C1\nDOX em\nshCT", "C2\nshBclaf1 vs\nshCT (CT)", "C3\nshBclaf1 vs\nshCT (DOX)",
                                 "C4\nDOX em\nshBclaf1", "C5\ninteração"))
hl$sig <- hl$FDR < 0.05
hl$mlog <- pmin(-log10(hl$FDR), 12)
p10 <- ggplot(hl, aes(contrast, pathway)) +
  annotate("rect", xmin = 2.5, xmax = 3.5, ymin = 0.4, ymax = length(ordH) + 0.6, fill = "#f6f5f2") +
  geom_point(data = filter(hl, !sig), aes(size = mlog), shape = 21, colour = NEUTRAL, fill = "white", stroke = 0.5) +
  geom_point(data = filter(hl, sig), aes(size = mlog, fill = NES), shape = 21, colour = "white", stroke = 0.4) +
  scale_fill_gradient2(low = DIV_LO_D, mid = DIV_MID, high = DIV_HI_D, midpoint = 0, limits = c(-3, 3),
                       oob = squish, name = "NES") +
  scale_size_area(max_size = 7.5, breaks = c(2, 5, 10), labels = c("2", "5", "≥10"), name = expression(-log[10]~FDR)) +
  guides(size = guide_legend(override.aes = list(fill = NEUTRAL, colour = NEUTRAL))) +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL,
       caption = "Hallmark significativas (FDR < 0,05) em C3 ou C5. Círculo vazio = FDR ≥ 0,05. Ordenadas pelo NES em C3.\nNES < 0 (azul) = menor no 1º grupo do contraste; em C5, menor resposta à DOX em shBclaf1.") +
  theme(panel.grid.major = element_line(colour = "#efeee9"), axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_text(colour = INK, size = 11, lineheight = 0.9),
        axis.text.y = element_text(colour = INK, size = 11))
save_fig(p10, "10_Hallmark_5_contrastes", w = 10, h = 7.6)

# =============================================================================
# 11 — Decomposição dos 17 Hallmarks de C5 (C1 vs C4)
# =============================================================================
h5 <- hdec %>% filter(FDR_C5 < 0.05) %>% arrange(NES_C5) %>%
  mutate(lab = pretty_path(pathway), lab = factor(lab, levels = lab))
PAT_LAB <- c(positive_in_both_weaker_in_shBclaf1 = "↑ nos dois, mais fraco em shBclaf1",
             positive_in_both_stronger_in_shBclaf1 = "↑ nos dois, mais forte em shBclaf1",
             negative_in_both_stronger_in_shBclaf1 = "↓ nos dois, mais forte em shBclaf1",
             negative_in_both_weaker_in_shBclaf1 = "↓ nos dois, mais fraco em shBclaf1",
             significant_DOX_response_only_in_shCT = "resposta só em shCT",
             significant_DOX_response_only_in_shBclaf1 = "resposta só em shBclaf1",
             interaction_only_simple_effects_not_significant = "só interação (C1, C4 n.s.)")
h5$pat <- PAT_LAB[h5$C5_pattern]
h5l <- h5 %>% select(lab, NES_C1, NES_C4, FDR_C1, FDR_C4) %>%
  pivot_longer(c(NES_C1, NES_C4), names_to = "k", values_to = "NES") %>%
  mutate(fdr = ifelse(k == "NES_C1", FDR_C1, FDR_C4), sig = fdr < 0.05,
         grp = ifelse(k == "NES_C1", "shCT_DOX", "shBclaf1_DOX"))
p11 <- ggplot(h5, aes(y = lab)) +
  geom_vline(xintercept = 0, colour = AXIS) +
  geom_segment(aes(x = NES_C1, xend = NES_C4, yend = lab), colour = NEUTRAL, linewidth = 1.6) +
  geom_point(data = h5l, aes(x = NES, colour = grp, shape = sig), size = 3.6, stroke = 1.1) +
  geom_text(aes(x = 3.55, label = pat), hjust = 0, family = FONT, size = 3.4, colour = INK2) +
  geom_text(aes(x = -3.15, label = paste0(ifelse(NES_C5 > 0, "+", "−"), fmt_dec(abs(NES_C5), 2))),
            hjust = 1, family = FONT, size = 3.4, colour = INK) +
  annotate("text", x = -3.15, y = nrow(h5) + 0.9, label = "NES C5", hjust = 1, family = FONT, size = 3.5,
           colour = INK2, fontface = "bold") +
  annotate("text", x = 3.55, y = nrow(h5) + 0.9, label = "Padrão", hjust = 0, family = FONT, size = 3.5,
           colour = INK2, fontface = "bold") +
  scale_colour_manual(values = c(shCT_DOX = GRP_COL[["shCT_DOX"]], shBclaf1_DOX = GRP_COL[["shBclaf1_DOX"]]),
                      labels = c(shCT_DOX = "Resposta à DOX em shCT (C1)", shBclaf1_DOX = "Resposta à DOX em shBclaf1 (C4)"),
                      name = NULL) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), labels = c(`TRUE` = "FDR < 0,05", `FALSE` = "FDR ≥ 0,05"),
                     name = NULL) +
  scale_x_continuous(limits = c(-3.9, 6.6), breaks = -3:3) +
  coord_cartesian(ylim = c(0.5, nrow(h5) + 1.2), clip = "off") +
  labs(x = "NES (GSEA Hallmark)", y = NULL,
       caption = "17 Hallmarks com interação significativa (C5 FDR < 0,05). O padrão só é atribuído quando C1 e C4 são ambos significativos.") +
  theme(legend.position = "top", panel.grid.major.y = element_blank(),
        axis.text.y = element_text(colour = INK, size = 11))
save_fig(p11, "11_Hallmark_C5_decomposicao", w = 11.5, h = 7)

# =============================================================================
# 12 — Convergência GSEA x ssGSEA (C3)
# =============================================================================
gvs$robust <- with(gvs, sig_GSEA & sig_ssGSEA & same_direction)
gvs$cls <- ifelse(gvs$robust, ifelse(gvs$GSEA_NES > 0, "up", "dn"), "no")
nrob <- table(gvs$cls)
p12a <- ggplot(gvs, aes(GSEA_NES, delta_score)) +
  geom_hline(yintercept = 0, colour = AXIS) + geom_vline(xintercept = 0, colour = AXIS) +
  geom_point(data = filter(gvs, !robust), colour = "#d4d3cd", size = 1.2, stroke = 0) +
  geom_point(data = filter(gvs, robust), aes(colour = cls, shape = collection), size = 2.2, alpha = 0.9) +
  scale_colour_manual(values = c(up = DIV_HI, dn = DIV_LO), guide = "none") +
  scale_shape_manual(values = COLL_SHP, labels = c(Hallmark = "Hallmark", Reactome = "Reactome", KEGG_MEDICUS = "KEGG MEDICUS"),
                     name = NULL) +
  annotate("text", x = 2.6, y = 0.13, hjust = 1, family = FONT, size = 4, colour = DIV_HI_D, fontface = "bold",
           label = paste0(nrob[["up"]], " maiores em shBclaf1·DOX")) +
  annotate("text", x = -2.6, y = -0.15, hjust = 0, family = FONT, size = 4, colour = DIV_LO_D, fontface = "bold",
           label = paste0(nrob[["dn"]], " menores em shBclaf1·DOX")) +
  labs(tag = "A", x = "GSEA NES (ranking edgeR)", y = "ssGSEA Δ score (limma, por amostra)") +
  theme(legend.position = c(0.2, 0.86), legend.background = element_rect(fill = "white", colour = NA))
funnel <- data.frame(
  stage = c("Vias testadas", "Significativas no ssGSEA", "Significativas no GSEA",
            "Concordantes nos dois métodos", "Grupos não redundantes", "Representantes com suporte C5"),
  n = c(1059, 816, 126, 125, 68, 54),
  note = c("Hallmark 49 · Reactome 898 · KEGG 112", "FDR < 0,05 (limma)", "FDR < 0,05 (fgsea)",
           "0 com direção oposta", "Jaccard dos genes leading edge ≥ 0,25", "Tiers A (28) + B (26)"))
funnel$stage <- factor(funnel$stage, levels = rev(funnel$stage))
funnel$hl <- funnel$n %in% c(125, 68)
p12b <- ggplot(funnel, aes(n, stage)) +
  geom_col(aes(fill = hl), width = 0.68) +
  geom_text(aes(label = fmt_int(n)), hjust = -0.15, family = FONT, size = 4.4, colour = INK, fontface = "bold") +
  geom_text(aes(x = -25, label = stage), hjust = 1, vjust = -0.1, family = FONT, size = 4.1, colour = INK) +
  geom_text(aes(x = -25, label = note), hjust = 1, vjust = 1.25, family = FONT, size = 3.2, colour = INK2) +
  scale_fill_manual(values = c(`TRUE` = DIV_LO_D, `FALSE` = "#bfcfe6"), guide = "none") +
  scale_x_continuous(breaks = c(0, 250, 500, 750, 1000), labels = fmt_int, expand = expansion(mult = c(0, 0))) +
  coord_cartesian(xlim = c(-820, 1230), clip = "off") +
  labs(tag = "B", x = "Número de vias (C3)", y = NULL) +
  theme(panel.grid.major.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.line.y = element_blank())
p12 <- (p12a | p12b) + plot_layout(widths = c(1, 1.25)) +
  plot_annotation(caption = "Robusto = FDR < 0,05 no GSEA e no ssGSEA, com a mesma direção. Correlação NES × Δ score: Pearson 0,81–0,84 por coleção.\nGSEA e ssGSEA usam o mesmo RNA-seq: concordância = consistência metodológica, não replicação independente.",
                  theme = theme_pres(12))
save_fig(p12, "12_GSEA_vs_ssGSEA_funil", w = 13, h = 6)

# =============================================================================
# 13 — Paisagem funcional condensada (representantes dos módulos nomeados)
# =============================================================================
rp <- clus %>% filter(primary_module != "other") %>%
  mutate(module = MODULE_LAB[primary_module], lab = pretty_path(representative_pathway),
         mlog = -log10(conservative_FDR))
mod_order <- rp %>% group_by(module) %>% summarise(m = median(representative_GSEA_NES)) %>% arrange(m) %>% pull(module)
rp$module <- factor(rp$module, levels = mod_order)
rp <- rp %>% arrange(module, representative_GSEA_NES)
rp$lab <- factor(rp$lab, levels = unique(rp$lab))
p13 <- ggplot(rp, aes(representative_GSEA_NES, lab)) +
  geom_vline(xintercept = 0, colour = AXIS) +
  geom_segment(aes(x = 0, xend = representative_GSEA_NES, yend = lab), colour = NEUTRAL, linewidth = 0.6) +
  geom_point(aes(fill = representative_GSEA_NES, size = mlog, shape = representative_collection), colour = "white", stroke = 0.4) +
  facet_grid(module ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_fill_gradient2(low = DIV_LO_D, mid = DIV_MID, high = DIV_HI_D, midpoint = 0, limits = c(-2.6, 2.6), guide = "none") +
  scale_shape_manual(values = c(Hallmark = 21, Reactome = 22, KEGG_MEDICUS = 24),
                     labels = c(Hallmark = "Hallmark", Reactome = "Reactome", KEGG_MEDICUS = "KEGG MEDICUS"), name = NULL) +
  scale_size_area(max_size = 6, breaks = c(3, 6, 10), name = expression(-log[10]~FDR)) +
  scale_x_continuous(limits = c(-2.7, 2.4), breaks = -2:2) +
  guides(shape = guide_legend(override.aes = list(fill = INK2, size = 3.5)),
         size = guide_legend(override.aes = list(fill = NEUTRAL, shape = 21))) +
  labs(x = "NES em C3  (← menor   |   maior em shBclaf1·DOX →)", y = NULL,
       caption = paste0("Um representante por grupo não redundante (", nrow(rp), " de 68; os 34 grupos sem módulo nomeado, “Outros”, foram omitidos).\nTamanho = FDR conservador (máximo entre GSEA e ssGSEA).")) +
  theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 1, face = "bold", size = 11),
        panel.spacing.y = unit(4, "pt"), panel.grid.major.y = element_blank(),
        axis.text.y = element_text(colour = INK, size = 10), legend.position = "right")
save_fig(p13, "13_paisagem_funcional_C3", w = 12.5, h = 8.5)

# =============================================================================
# 14 — Mapa de enriquecimento com módulos
# =============================================================================
g <- graph_from_data_frame(edges, vertices = nodes, directed = FALSE)
g <- induced_subgraph(g, V(g)[degree(g) > 0])
V(g)$mod_lab <- MODULE_LAB[V(g)$module]
V(g)$comp <- components(g)$membership
lay <- create_layout(g, layout = "fr", niter = 3000)
# Um rótulo por componente conectado: módulo nomeado majoritário (>= 50% dos nós)
# Rótulo logo abaixo de cada componente cujo módulo nomeado é majoritário
lab_df <- as.data.frame(lay) %>% group_by(comp) %>%
  summarise(n = n(), x = mean(x), y = min(y),
            mod = names(sort(table(module), decreasing = TRUE))[1],
            frac = max(table(module)) / n(), .groups = "drop") %>%
  filter(mod != "other", frac >= 0.5, n >= 2) %>%
  mutate(lab = MODULE_LAB[mod], y = y - 0.035 * diff(range(lay$y)))
p14 <- ggraph(lay) +
  geom_edge_link(aes(width = jaccard), colour = "#d9d8d2", alpha = 0.9) +
  geom_node_point(aes(fill = GSEA_NES, size = minus_log10_FDR, shape = collection), colour = "white", stroke = 0.4) +
  geom_text(data = lab_df, aes(x, y, label = lab), family = FONT, size = 3.7, fontface = "bold",
            colour = INK, vjust = 1, inherit.aes = FALSE) +
  scale_edge_width(range = c(0.3, 2), guide = "none") +
  scale_fill_gradient2(low = DIV_LO_D, mid = DIV_MID, high = DIV_HI_D, midpoint = 0, limits = c(-2.6, 2.6),
                       oob = squish, name = "NES C3") +
  scale_shape_manual(values = c(Hallmark = 21, Reactome = 22, KEGG_MEDICUS = 24),
                     labels = c(Hallmark = "Hallmark", Reactome = "Reactome", KEGG_MEDICUS = "KEGG MEDICUS"), name = NULL) +
  scale_size_area(max_size = 8, name = expression(-log[10]~FDR)) +
  guides(shape = guide_legend(override.aes = list(fill = INK2, size = 4)),
         size = guide_legend(override.aes = list(fill = NEUTRAL, shape = 21))) +
  labs(caption = "125 vias robustas de C3; arestas = Jaccard dos genes leading edge ≥ 0,25. Vias isoladas omitidas. Azul = menor e vermelho = maior em shBclaf1·DOX.") +
  theme_void(base_family = FONT) +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        plot.caption = element_text(colour = MUTED, size = 10, hjust = 0),
        legend.text = element_text(size = 11, colour = INK), legend.title = element_text(size = 11, colour = INK2),
        legend.position = "bottom", plot.margin = margin(10, 20, 10, 20))
save_fig(p14, "14_mapa_enriquecimento_C3", w = 12, h = 8)

# =============================================================================
# 15 — Scores ssGSEA por amostra (vias representativas)
# =============================================================================
sel_paths <- c(HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION = "EMT (Hallmark)",
               REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION = "ECM organization (Reactome)",
               REACTOME_MUSCLE_CONTRACTION = "Muscle contraction (Reactome)",
               HALLMARK_MYC_TARGETS_V1 = "MYC targets V1 (Hallmark)",
               REACTOME_TRANSLATION = "Translation (Reactome)",
               REACTOME_AEROBIC_RESPIRATION_AND_RESPIRATORY_ELECTRON_TRANSPORT = "Respiration / ETC (Reactome)")
sc <- scores %>% filter(pathway %in% names(sel_paths)) %>%
  mutate(lab = factor(sel_paths[pathway], levels = sel_paths), group = grp_factor(group))
scm <- sc %>% group_by(lab, group) %>% summarise(m = mean(score), .groups = "drop")
p15 <- ggplot(sc, aes(group, score, colour = group)) +
  geom_errorbar(data = scm, aes(x = group, ymin = m, ymax = m), inherit.aes = FALSE, width = 0.5,
                colour = INK2, linewidth = 0.6) +
  geom_point(position = position_jitter(width = 0.1, height = 0, seed = 2), size = 2.8) +
  facet_wrap(~lab, scales = "free_y", nrow = 2) +
  scale_colour_manual(values = GRP_COL, labels = GRP_LAB, name = NULL) +
  scale_x_discrete(labels = c("CT", "DOX", "CT", "DOX")) +
  labs(x = "shCT                 shBclaf1", y = "Score ssGSEA",
       caption = "Cada ponto é uma amostra; traço = média do grupo. Linha superior: menor em shBclaf1·DOX; linha inferior: maior em shBclaf1·DOX (todas robustas em C3).") +
  theme(legend.position = "top", panel.grid.major.x = element_blank(),
        axis.title.x = element_text(colour = INK2, size = 11))
save_fig(p15, "15_ssGSEA_por_amostra", w = 11, h = 6.6)

# =============================================================================
# 16 — Heatmap de genes leading edge dos módulos principais
# =============================================================================
mods_hm <- c("ECM_adhesion_cytoskeleton", "muscle_contractile", "translation_RNA_ribosome",
             "mitochondrial_respiration", "growth_metabolism_MYC", "cell_cycle_DNA_damage")
# Direção dominante de cada módulo (C3_final_biological_modules): só pathways nessa direção
MOD_DIR <- c(ECM_adhesion_cytoskeleton = "dn", muscle_contractile = "dn", translation_RNA_ribosome = "up",
             mitochondrial_respiration = "up", growth_metabolism_MYC = "up", cell_cycle_DNA_damage = "up")
gm <- read.delim("step10_final_synthesis/final_pathway_gene_analysis/tables/C3_robust125_pathway_gene_master.tsv")
full <- read.csv("step10_final_synthesis/tables/C3_robust_pathways_full_context.csv")
gm <- gm %>% filter(module %in% mods_hm) %>% select(pathway, module, GSEA_NES) %>%
  mutate(dir = ifelse(GSEA_NES > 0, "up", "dn")) %>% filter(dir == MOD_DIR[module]) %>%
  inner_join(full %>% select(pathway, leadingEdge_gene_id), by = "pathway")
le <- gm %>% select(module, dir, leadingEdge_gene_id) %>%
  separate_rows(leadingEdge_gene_id, sep = ";\\s*") %>% rename(gene_id = leadingEdge_gene_id) %>%
  filter(gene_id != "") %>% distinct(module, gene_id, dir) %>%
  inner_join(c3 %>% select(gene_id, gene_name, logFC, FDR), by = "gene_id") %>%
  filter(FDR < 0.05, sign(logFC) == ifelse(dir == "up", 1, -1)) %>%
  mutate(module = factor(module, levels = mods_hm)) %>% arrange(module) %>%
  group_by(gene_id) %>% slice(1) %>% ungroup() %>%      # cada gene em um único módulo (primeiro na ordem)
  group_by(module) %>% arrange(desc(abs(logFC))) %>% slice_head(n = 7) %>% ungroup() %>%
  mutate(module = as.character(module))
lcpm <- cpm(dge, log = TRUE, prior.count = 2)
rownames(lcpm) <- dge$genes$gene_id
z <- t(scale(t(lcpm[le$gene_id, , drop = FALSE])))
gene_order <- le %>% mutate(m = factor(module, levels = mods_hm)) %>% arrange(m, logFC) %>% pull(gene_name)
zl <- as.data.frame(z) %>% mutate(gene_id = rownames(z)) %>%
  pivot_longer(-gene_id, names_to = "sample_id", values_to = "z") %>%
  left_join(le, by = "gene_id") %>%
  left_join(map_s %>% select(sample_id, group, sample), by = "sample_id")
zl$module <- factor(MODULE_LAB[zl$module], levels = MODULE_LAB[mods_hm])
zl$gene_name <- factor(zl$gene_name, levels = rev(unique(gene_order)))
zl$sample <- factor(zl$sample, levels = as.character(1:16))
grp_strip <- map_s %>% select(sample, group)
p16 <- ggplot(zl, aes(sample, gene_name, fill = pmax(pmin(z, 2), -2))) +
  geom_tile(colour = "white", linewidth = 0.4) +
  facet_grid(module ~ group, scales = "free", space = "free", switch = "y",
             labeller = labeller(group = GRP_LAB)) +
  scale_fill_gradient2(low = DIV_LO_D, mid = DIV_MID, high = DIV_HI_D, midpoint = 0, limits = c(-2, 2),
                       name = "z-score\n(logCPM)") +
  labs(x = "Amostra (CKQN8P_)", y = NULL,
       caption = "Até 7 genes leading edge por módulo, os de maior |log2FC| em C3 com FDR < 0,05 e direção do módulo. z-score por gene nas 16 amostras.") +
  theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 1, size = 10.5),
        strip.text.x = element_text(hjust = 0.5, size = 11),
        axis.text.y = element_text(face = "italic", colour = INK, size = 10),
        axis.text.x = element_text(size = 9), panel.grid = element_blank(), axis.line = element_blank(),
        panel.spacing = unit(3, "pt"))
save_fig(p16, "16_heatmap_genes_modulos", w = 11.5, h = 9)

# =============================================================================
# 17 — Modelo de trabalho: dois programas
# =============================================================================
lo <- data.frame(y = 6:1, lab = c("EMT", "Organização da ECM", "Integrinas", "FAK",
                                  "RHO / RAC / CDC42", "Citoesqueleto · adesão · contração"))
hi <- data.frame(y = 6:1, lab = c("Alvos de MYC / E2F", "Processamento de RNA", "Tradução / ribossomo",
                                  "Tradução mitocondrial", "Cadeia respiratória / Complexo I", "OXPHOS"))
p17 <- ggplot() +
  geom_tile(data = lo, aes(x = 1, y = y), width = 1.55, height = 0.72, fill = "#e3ecf9", colour = DIV_LO_D, linewidth = 0.6) +
  geom_text(data = lo, aes(x = 1, y = y, label = lab), family = FONT, size = 4.4, colour = INK) +
  geom_tile(data = hi, aes(x = 3, y = y), width = 1.55, height = 0.72, fill = "#f8e2e1", colour = DIV_HI_D, linewidth = 0.6) +
  geom_text(data = hi, aes(x = 3, y = y, label = lab), family = FONT, size = 4.4, colour = INK) +
  geom_segment(data = data.frame(y = 6:2), aes(x = 1, xend = 1, y = y - 0.37, yend = y - 0.63),
               colour = DIV_LO_D, arrow = arrow(length = unit(1.8, "mm"), type = "closed")) +
  geom_segment(data = data.frame(y = 6:2), aes(x = 3, xend = 3, y = y - 0.37, yend = y - 0.63),
               colour = DIV_HI_D, arrow = arrow(length = unit(1.8, "mm"), type = "closed")) +
  annotate("text", x = 1, y = 7.15, label = "Menor em shBclaf1·DOX", family = FONT, size = 5.2,
           fontface = "bold", colour = DIV_LO_D) +
  annotate("text", x = 1, y = 6.72, label = "estrutural · adesivo · mesenquimal · contrátil", family = FONT, size = 3.9, colour = INK2) +
  annotate("text", x = 3, y = 7.15, label = "Maior em shBclaf1·DOX", family = FONT, size = 5.2,
           fontface = "bold", colour = DIV_HI_D) +
  annotate("text", x = 3, y = 6.72, label = "biossintético · RNA/tradução · respiratório", family = FONT, size = 3.9, colour = INK2) +
  annotate("text", x = 2, y = 3.5, label = "C3\nshBclaf1·DOX\nvs\nshCT·DOX", family = FONT, size = 4.4,
           colour = INK, fontface = "bold", lineheight = 1) +
  annotate("segment", x = 1.82, xend = 2.18, y = 2.6, yend = 2.6, colour = INK2,
           arrow = arrow(length = unit(2.5, "mm"), ends = "both", type = "closed")) +
  annotate("text", x = 1, y = 0.25, family = FONT, size = 3.6, colour = INK2, lineheight = 1,
           label = "9 grupos ECM/adesão · 5 contráteis\nHallmark + Reactome + KEGG MEDICUS") +
  annotate("text", x = 3, y = 0.25, family = FONT, size = 3.6, colour = INK2, lineheight = 1,
           label = "4 grupos tradução · 4 mitocondriais · MYC/E2F\nHallmark + Reactome + KEGG MEDICUS") +
  coord_cartesian(xlim = c(0.15, 3.85), ylim = c(-0.1, 7.4)) +
  labs(caption = "Síntese transcriptômica de trabalho (hipótese), não mecanismo demonstrado. As setas indicam a organização das vias, não causalidade medida.\nConfundimento: constructo = status de Mycoplasma; a assinatura não pode ser atribuída somente a Bclaf1.") +
  theme_void(base_family = FONT) +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        plot.caption = element_text(colour = MUTED, size = 10, hjust = 0.5), plot.margin = margin(10, 10, 10, 10))
save_fig(p17, "17_modelo_dois_programas", w = 11, h = 6.8)

writeLines(capture.output(sessionInfo()), "figuras_apresentacao/sessionInfo.txt")
message("Concluído.")
