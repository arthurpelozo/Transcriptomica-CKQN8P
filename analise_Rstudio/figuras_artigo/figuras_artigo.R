# =============================================================================
# CKQN8P — Figuras do artigo (REVTeX 4.2, coluna dupla)
# Largura de página inteira = 7,0 in; texto base 7 pt.
# Reaproveita os resultados das etapas 2–10; nenhuma estatística inferencial
# é recalculada (apenas a correlação descritiva PC2 × mapeamento).
#
# Execução (a partir de analise_Rstudio/):
#   Rscript figuras_artigo/figuras_artigo.R
# Saída: figuras_artigo/pdf (vetorial, para o Overleaf) e figuras_artigo/png
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(dplyr); library(tidyr)
})

OUT_PDF <- "figuras_artigo/pdf"; OUT_PNG <- "figuras_artigo/png"
dir.create(OUT_PDF, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_PNG, recursive = TRUE, showWarnings = FALSE)

GRP_LEVELS <- c("shCT_CT", "shCT_DOX", "shBclaf1_CT", "shBclaf1_DOX")
GRP_COL <- c(shCT_CT = "#5598e7", shCT_DOX = "#184f95",
             shBclaf1_CT = "#eb6834", shBclaf1_DOX = "#a8262b")
GRP_LAB <- c(shCT_CT = "shCT·CT", shCT_DOX = "shCT·DOX",
             shBclaf1_CT = "shBclaf1·CT", shBclaf1_DOX = "shBclaf1·DOX")
DIV_LO <- "#2a78d6"; DIV_HI <- "#e34948"; DIV_MID <- "#f0efec"
DIV_LO_D <- "#184f95"; DIV_HI_D <- "#a8262b"
INK <- "#0b0b0b"; INK2 <- "#52514e"; MUTED <- "#898781"
GRID <- "#e9e8e2"; AXIS <- "#c3c2b7"; NEUTRAL <- "#bdbcb6"
FONT <- "Arial"
BASE <- 7                 # pt
TXT  <- BASE / .pt * 0.92 # tamanho de geom_text em mm (~6,4 pt)

theme_art <- function(base = BASE) {
  theme_minimal(base_size = base, base_family = FONT) +
    theme(
      plot.background  = element_rect(fill = "white", colour = NA),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = GRID, linewidth = 0.25),
      axis.line        = element_line(colour = AXIS, linewidth = 0.3),
      axis.ticks       = element_line(colour = AXIS, linewidth = 0.3),
      axis.ticks.length = unit(1.5, "pt"),
      axis.text        = element_text(colour = INK2, size = base - 0.5),
      axis.title       = element_text(colour = INK, size = base),
      legend.text      = element_text(colour = INK, size = base - 0.5),
      legend.title     = element_text(colour = INK2, size = base - 0.5),
      legend.key.size  = unit(7, "pt"),
      legend.margin    = margin(0, 0, 0, 0),
      strip.text       = element_text(colour = INK, face = "bold", size = base - 0.5),
      plot.tag         = element_text(colour = INK, face = "bold", size = base + 2),
      plot.margin      = margin(3, 4, 3, 3)
    )
}
theme_set(theme_art())

save_fig <- function(p, name, w, h) {
  ggsave(file.path(OUT_PDF, paste0(name, ".pdf")), p, width = w, height = h,
         device = cairo_pdf, bg = "white")
  ggsave(file.path(OUT_PNG, paste0(name, ".png")), p, width = w, height = h,
         dpi = 400, device = ragg::agg_png, bg = "white")
  message("ok: ", name)
}
fmt_dec <- function(x, d = 2) formatC(x, format = "f", digits = d, decimal.mark = ",")
fmt_int <- function(x) format(x, big.mark = ".", decimal.mark = ",", trim = TRUE)
grp_factor <- function(x) factor(x, levels = GRP_LEVELS)

pretty_path <- function(x) {
  x <- sub("^(HALLMARK|REACTOME|KEGG_MEDICUS_REFERENCE|KEGG_MEDICUS)_", "", x)
  x <- gsub("_", " ", x); x <- tools::toTitleCase(tolower(x))
  rep <- c("\\bEcm\\b" = "ECM", "\\bMyc\\b" = "MYC", "\\bE2f\\b" = "E2F", "\\bRrna\\b" = "rRNA",
           "\\bTrna\\b" = "tRNA", "\\bDna\\b" = "DNA", "\\bRna\\b" = "RNA", "\\bUv\\b" = "UV",
           "\\bMtorc1\\b" = "mTORC1", "\\bItga b\\b" = "ITGA/B", "\\bFak\\b" = "FAK",
           "\\bCdc42\\b" = "CDC42", "\\bRac\\b" = "RAC", "\\bRhoa\\b" = "RHOA", "\\bRhog\\b" = "RHOG",
           "\\bRhogef\\b" = "RHOGEF", "\\bRhogap\\b" = "RHOGAP", "\\bTgf\\b" = "TGF", "\\bIl2\\b" = "IL2",
           "\\bStat5\\b" = "STAT5", "\\bKras\\b" = "KRAS", "Complex i " = "Complex I ",
           "\\bTca\\b" = "TCA", "\\bAtp\\b" = "ATP", "\\bOxphos\\b" = "OXPHOS",
           "Gtpase" = "GTPase", "Gtse1" = "GTSE1",
           "The Role of GTSE1 in G2 m Progression.*" = "GTSE1 in G2/M Progression",
           "Aerobic Respiration and Respiratory Electron Transport" = "Aerobic Respiration and ETC",
           "Formation of the Dystrophin Glycoprotein Complex Dgc" = "Dystrophin Glycoprotein Complex")
  for (k in names(rep)) x <- gsub(k, rep[[k]], x)
  x
}
shorten <- function(x, n = 44) ifelse(nchar(x) > n, paste0(substr(x, 1, n - 1), "…"), x)

MODULE_LAB <- c(
  ECM_adhesion_cytoskeleton = "ECM / adesão",
  muscle_contractile        = "Contrátil",
  TGF_hypoxia_angiogenesis  = "TGF / hipóxia",
  immune_inflammatory       = "Imune",
  growth_metabolism_MYC     = "MYC / metabolismo",
  translation_RNA_ribosome  = "RNA / tradução",
  mitochondrial_respiration = "Mitocôndria",
  cell_cycle_DNA_damage     = "Ciclo celular")

# ----------------------------------------------------------------------------- dados
map_s <- read.csv("step2_QC/mapping_QC_by_sample.csv")
pca   <- read.csv("step2_QC/PCA_coordinates.csv")
bcl   <- read.csv("step4_Bclaf1_DOX_C5/Bclaf1_expression_by_sample.csv")
c1c4  <- read.csv("step4_Bclaf1_DOX_C5/DOX_response_C1_vs_C4.csv")
hdec  <- read.csv("step7_Hallmark_decomposition/Hallmark_all_contrasts_decomposition.csv")
gvs   <- read.csv("step9_pathway_activity/C3_focus/C3_GSEA_vs_ssGSEA.csv")
clus  <- read.csv("step10_final_synthesis/tables/C3_nonredundant_clusters.csv")

# =============================================================================
# Figura 1 — estrutura dos dados: PCA, mapeamento × PC2, knockdown de Bclaf1
# =============================================================================
pca$group <- grp_factor(pca$group)
cent <- pca %>% group_by(group) %>% summarise(PC1 = mean(PC1), PC2 = mean(PC2))
cent$dy <- ifelse(cent$PC2 > 0, 14, -14)
cent$dx <- ifelse(cent$PC1 > 0, -8, 8)
p1a <- ggplot(pca, aes(PC1, PC2, colour = group)) +
  geom_hline(yintercept = 0, colour = GRID) + geom_vline(xintercept = 0, colour = GRID) +
  geom_point(size = 1.6) +
  geom_text(data = cent, aes(PC1 + dx, PC2 + dy, label = GRP_LAB[as.character(group)]),
            family = FONT, size = TXT, fontface = "bold", show.legend = FALSE) +
  scale_colour_manual(values = GRP_COL, guide = "none") +
  scale_x_continuous(limits = c(-100, 105)) + scale_y_continuous(limits = c(-72, 78)) +
  labs(tag = "(a)", x = "PC1 (64,7%)", y = "PC2 (26,0%)")

map_s$group <- grp_factor(map_s$group)
map_s$myco <- ifelse(map_s$mycoplasma == "M_hyorhinis_detected", "detectado", "não detectado")
pc <- merge(pca[, c("sample_id", "PC2")], map_s[, c("sample_id", "mapped_pct", "group", "myco")])
r_pc2 <- cor(pc$PC2, pc$mapped_pct)
p1b <- ggplot(pc, aes(mapped_pct, PC2, colour = group, shape = myco)) +
  geom_point(size = 1.7, stroke = 0.6) +
  annotate("text", x = 68, y = 52, hjust = 0, family = FONT, size = TXT, colour = INK,
           label = paste0("r = ", fmt_dec(r_pc2, 2))) +
  scale_colour_manual(values = GRP_COL, guide = "none") +
  scale_shape_manual(values = c(`detectado` = 17, `não detectado` = 16), name = "Mycoplasma") +
  scale_x_continuous(labels = function(x) paste0(x, "%"), limits = c(66, 100)) +
  labs(tag = "(b)", x = "Reads mapeadas", y = "PC2") +
  theme(legend.position = c(0.70, 0.22), legend.background = element_rect(fill = "white", colour = NA),
        legend.title = element_text(size = BASE - 1), legend.text = element_text(size = BASE - 1),
        legend.key.size = unit(5, "pt"))

bcl$group <- grp_factor(bcl$group)
bm <- bcl %>% group_by(group) %>% summarise(m = mean(Bclaf1_CPM))
p1c <- ggplot(bcl, aes(group, Bclaf1_CPM, colour = group)) +
  geom_col(data = bm, aes(group, m, fill = group), inherit.aes = FALSE, width = 0.62, alpha = 0.22) +
  geom_point(position = position_jitter(width = 0.1, height = 0, seed = 1), size = 1.1) +
  annotate("segment", x = 1, xend = 3, y = 140, yend = 140, colour = INK2, linewidth = 0.3) +
  annotate("text", x = 2, y = 149, label = "−70%", family = FONT, size = TXT, colour = INK) +
  annotate("segment", x = 2, xend = 4, y = 162, yend = 162, colour = INK2, linewidth = 0.3) +
  annotate("text", x = 3, y = 171, label = "−95%", family = FONT, size = TXT, colour = INK) +
  scale_colour_manual(values = GRP_COL, guide = "none") + scale_fill_manual(values = GRP_COL, guide = "none") +
  scale_x_discrete(labels = c("shCT\nCT", "shCT\nDOX", "shBclaf1\nCT", "shBclaf1\nDOX")) +
  scale_y_continuous(limits = c(0, 176), expand = expansion(mult = c(0, 0.01))) +
  labs(tag = "(c)", x = NULL, y = "Bclaf1 (CPM)") +
  theme(panel.grid.major.x = element_blank())

f1 <- p1a + p1b + p1c + plot_layout(widths = c(1.15, 1, 1))
save_fig(f1, "fig1_estrutura_dados", w = 7.0, h = 2.15)

# =============================================================================
# Figura 2 — resposta à DOX compartilhada (C1 × C4) e decomposição do C5
# =============================================================================
c1c4$both <- with(c1c4, FDR_shCT < 0.05 & FDR_shBclaf1 < 0.05)
c1c4$same <- sign(c1c4$logFC_shCT) == sign(c1c4$logFC_shBclaf1)
r14 <- cor(c1c4$logFC_shCT, c1c4$logFC_shBclaf1)
nb <- sum(c1c4$both); ns_ <- sum(c1c4$both & c1c4$same)
p2a <- ggplot(c1c4, aes(logFC_shCT, logFC_shBclaf1)) +
  geom_hline(yintercept = 0, colour = AXIS, linewidth = 0.3) + geom_vline(xintercept = 0, colour = AXIS, linewidth = 0.3) +
  geom_abline(slope = 1, intercept = 0, colour = MUTED, linetype = "22", linewidth = 0.3) +
  geom_point(data = filter(c1c4, !both), colour = "#d4d3cd", size = 0.25, stroke = 0) +
  geom_point(data = filter(c1c4, both & same), colour = DIV_LO_D, size = 0.3, alpha = 0.45, stroke = 0) +
  geom_point(data = filter(c1c4, both & !same), colour = DIV_HI, size = 0.5, stroke = 0) +
  annotate("text", x = -9.6, y = 9.6, hjust = 0, vjust = 1, family = FONT, size = TXT, colour = INK, lineheight = 1,
           label = paste0("r = ", fmt_dec(r14, 3), "\n", fmt_int(nb), " genes sig. nos dois\n",
                          fmt_dec(100 * ns_ / nb, 1), "% mesma direção")) +
  annotate("text", x = 9.6, y = -9.6, hjust = 1, vjust = 0, family = FONT, size = TXT, colour = DIV_HI_D,
           label = paste0(nb - ns_, " opostos")) +
  coord_equal(xlim = c(-10, 10), ylim = c(-10, 10)) +
  labs(tag = "(a)", x = expression(log[2]~FC~"DOX em shCT (C1)"), y = expression(log[2]~FC~"DOX em shBclaf1 (C4)"))

PAT_LAB <- c(positive_in_both_weaker_in_shBclaf1 = "↑ nos dois, menor em shBclaf1",
             positive_in_both_stronger_in_shBclaf1 = "↑ nos dois, maior em shBclaf1",
             negative_in_both_stronger_in_shBclaf1 = "↓ nos dois, maior em shBclaf1",
             negative_in_both_weaker_in_shBclaf1 = "↓ nos dois, menor em shBclaf1",
             significant_DOX_response_only_in_shCT = "resposta só em shCT",
             significant_DOX_response_only_in_shBclaf1 = "resposta só em shBclaf1",
             interaction_only_simple_effects_not_significant = "só interação")
h5 <- hdec %>% filter(FDR_C5 < 0.05) %>% arrange(NES_C5) %>%
  mutate(lab = pretty_path(pathway), lab = factor(lab, levels = lab), pat = PAT_LAB[C5_pattern])
h5l <- h5 %>% select(lab, NES_C1, NES_C4, FDR_C1, FDR_C4) %>%
  pivot_longer(c(NES_C1, NES_C4), names_to = "k", values_to = "NES") %>%
  mutate(fdr = ifelse(k == "NES_C1", FDR_C1, FDR_C4), sig = fdr < 0.05,
         grp = ifelse(k == "NES_C1", "shCT_DOX", "shBclaf1_DOX"))
p2b <- ggplot(h5, aes(y = lab)) +
  geom_vline(xintercept = 0, colour = AXIS, linewidth = 0.3) +
  geom_segment(aes(x = NES_C1, xend = NES_C4, yend = lab), colour = NEUTRAL, linewidth = 0.7) +
  geom_point(data = h5l, aes(x = NES, colour = grp, shape = sig), size = 1.5, stroke = 0.6) +
  geom_text(aes(x = 3.35, label = pat), hjust = 0, family = FONT, size = TXT, colour = INK2) +
  geom_text(aes(x = -3.05, label = paste0(ifelse(NES_C5 > 0, "+", "−"), fmt_dec(abs(NES_C5), 2))),
            hjust = 1, family = FONT, size = TXT, colour = INK) +
  annotate("text", x = -3.05, y = nrow(h5) + 1, label = "NES C5", hjust = 1, family = FONT, size = TXT,
           colour = INK2, fontface = "bold") +
  annotate("text", x = 3.35, y = nrow(h5) + 1, label = "padrão (C1 vs C4)", hjust = 0, family = FONT,
           size = TXT, colour = INK2, fontface = "bold") +
  scale_colour_manual(values = c(shCT_DOX = GRP_COL[["shCT_DOX"]], shBclaf1_DOX = GRP_COL[["shBclaf1_DOX"]]),
                      labels = c(shCT_DOX = "C1 (DOX em shCT)", shBclaf1_DOX = "C4 (DOX em shBclaf1)"), name = NULL) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1),
                     labels = c(`TRUE` = "FDR < 0,05", `FALSE` = "n.s."), name = NULL) +
  scale_x_continuous(limits = c(-3.75, 7.0), breaks = -3:3) +
  coord_cartesian(ylim = c(0.5, nrow(h5) + 1.3), clip = "off") +
  labs(tag = "(b)", x = "NES (GSEA Hallmark)", y = NULL) +
  theme(legend.position = "top", legend.justification = "left", panel.grid.major.y = element_blank(),
        axis.text.y = element_text(colour = INK, size = BASE - 0.5),
        legend.box.margin = margin(0, 0, -4, 0))

f2 <- p2a + p2b + plot_layout(widths = c(1, 2.35))
save_fig(f2, "fig2_resposta_DOX_interacao", w = 7.0, h = 2.9)

# =============================================================================
# Figura 3 — convergência GSEA × ssGSEA e paisagem funcional do C3
# =============================================================================
gvs$robust <- with(gvs, sig_GSEA & sig_ssGSEA & same_direction)
gvs$cls <- ifelse(gvs$robust, ifelse(gvs$GSEA_NES > 0, "up", "dn"), "no")
nrob <- table(gvs$cls)
COLL_SHP <- c(Hallmark = 16, Reactome = 15, KEGG_MEDICUS = 17)
p3a <- ggplot(gvs, aes(GSEA_NES, delta_score)) +
  geom_hline(yintercept = 0, colour = AXIS, linewidth = 0.3) + geom_vline(xintercept = 0, colour = AXIS, linewidth = 0.3) +
  geom_point(data = filter(gvs, !robust), colour = "#d4d3cd", size = 0.5, stroke = 0) +
  geom_point(data = filter(gvs, robust), aes(colour = cls, shape = collection), size = 0.9, alpha = 0.9) +
  scale_colour_manual(values = c(up = DIV_HI, dn = DIV_LO), guide = "none") +
  scale_shape_manual(values = COLL_SHP, labels = c(Hallmark = "Hallmark", Reactome = "Reactome",
                                                   KEGG_MEDICUS = "KEGG MEDICUS"), name = NULL) +
  annotate("text", x = 2.7, y = -0.16, hjust = 1, family = FONT, size = TXT, colour = DIV_HI_D, fontface = "bold",
           label = paste0(nrob[["up"]], " maiores")) +
  annotate("text", x = -2.7, y = 0.14, hjust = 0, family = FONT, size = TXT, colour = DIV_LO_D, fontface = "bold",
           label = paste0(nrob[["dn"]], " menores")) +
  labs(tag = "(a)", x = "NES (GSEA)", y = expression(Delta~"score (ssGSEA + limma)")) +
  theme(legend.position = "bottom", legend.box.margin = margin(-6, 0, 0, 0))

rp <- clus %>% filter(primary_module != "other") %>%
  mutate(module = MODULE_LAB[primary_module], lab = shorten(pretty_path(representative_pathway), 46),
         mlog = -log10(conservative_FDR))
mod_order <- rp %>% group_by(module) %>% summarise(m = median(representative_GSEA_NES)) %>% arrange(m) %>% pull(module)
rp$module <- factor(rp$module, levels = mod_order)
rp <- rp %>% arrange(module, representative_GSEA_NES)
rp$lab <- factor(rp$lab, levels = unique(rp$lab))
p3b <- ggplot(rp, aes(representative_GSEA_NES, lab)) +
  geom_vline(xintercept = 0, colour = AXIS, linewidth = 0.3) +
  geom_segment(aes(x = 0, xend = representative_GSEA_NES, yend = lab), colour = NEUTRAL, linewidth = 0.35) +
  geom_point(aes(fill = representative_GSEA_NES, size = mlog, shape = representative_collection),
             colour = "white", stroke = 0.25) +
  facet_grid(module ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_fill_gradient2(low = DIV_LO_D, mid = DIV_MID, high = DIV_HI_D, midpoint = 0, limits = c(-2.6, 2.6), guide = "none") +
  scale_shape_manual(values = c(Hallmark = 21, Reactome = 22, KEGG_MEDICUS = 24), guide = "none") +
  scale_size_area(max_size = 2.6, breaks = c(3, 6, 10), name = expression(-log[10]~FDR)) +
  scale_x_continuous(limits = c(-2.7, 2.4), breaks = -2:2) +
  guides(size = guide_legend(override.aes = list(fill = NEUTRAL, shape = 21))) +
  labs(tag = "(b)", x = "NES no C3  (← menor | maior em shBclaf1·DOX →)", y = NULL) +
  theme(strip.placement = "outside",
        strip.text.y.left = element_text(angle = 0, hjust = 1, face = "bold", size = BASE - 0.5),
        panel.spacing.y = unit(2, "pt"), panel.grid.major.y = element_blank(),
        axis.text.y = element_text(colour = INK, size = BASE - 1.2),
        legend.position = "bottom", legend.box.margin = margin(-6, 0, 0, 0))

f3 <- p3a + p3b + plot_layout(widths = c(1, 1.75))
save_fig(f3, "fig3_vias_C3", w = 7.0, h = 3.75)

writeLines(capture.output(sessionInfo()), "figuras_artigo/sessionInfo.txt")
