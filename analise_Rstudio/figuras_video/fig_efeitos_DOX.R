# Figura para o vídeo de divulgação: o que a doxorrubicina muda nas células
# NES Hallmark (GSEA) da resposta à DOX em shCT (C1) e em shBclaf1 (C4),
# com rótulos em linguagem leiga. Fonte: step7_Hallmark_decomposition.
# Execução (a partir de analise_Rstudio/): Rscript figuras_video/fig_efeitos_DOX.R

suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(tidyr) })

h <- read.csv("step7_Hallmark_decomposition/Hallmark_all_contrasts_decomposition.csv")
sel <- data.frame(
  pathway = c("HALLMARK_G2M_CHECKPOINT", "HALLMARK_E2F_TARGETS",
              "HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY", "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
              "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION", "HALLMARK_MYOGENESIS",
              "HALLMARK_TNFA_SIGNALING_VIA_NFKB"),
  lab = c("Divisão celular (checkpoint G2/M)", "Cópia do DNA para divisão (E2F)",
          "Defesa contra radicais livres", "Respiração das mitocôndrias",
          "Remodelamento da matriz (EMT)", "Programa muscular",
          "Sinais inflamatórios (TNF-α)"))
d <- inner_join(sel, h, by = "pathway") %>%
  select(lab, NES_C1, NES_C4, FDR_C1, FDR_C4) %>%
  mutate(lab = factor(lab, levels = rev(sel$lab)))
dl <- d %>% pivot_longer(c(NES_C1, NES_C4), names_to = "k", values_to = "NES") %>%
  mutate(grp = ifelse(k == "NES_C1", "BCLAF1 normal", "BCLAF1 reduzida"))
stopifnot(all(d$FDR_C1 < 0.05), all(d$FDR_C4 < 0.05))

FONT <- "Arial"
p <- ggplot(d, aes(y = lab)) +
  annotate("rect", xmin = -Inf, xmax = 0, ymin = -Inf, ymax = Inf, fill = "#F1F3F7") +
  geom_vline(xintercept = 0, colour = "#9AA0AA", linewidth = 0.5) +
  geom_segment(aes(x = NES_C1, xend = NES_C4, yend = lab), colour = "#BDBCB6", linewidth = 1.6) +
  geom_point(data = dl, aes(x = NES, colour = grp), size = 5) +
  annotate("text", x = -2.9, y = 7.75, label = "diminui com a doxorrubicina", hjust = 0,
           family = FONT, size = 5, colour = "#3F4756") +
  annotate("text", x = 3.2, y = 7.75, label = "aumenta com a doxorrubicina", hjust = 1,
           family = FONT, size = 5, colour = "#3F4756") +
  scale_colour_manual(values = c(`BCLAF1 normal` = "#184F95", `BCLAF1 reduzida` = "#A8262B"), name = NULL) +
  scale_x_continuous(limits = c(-3, 3.25), breaks = -3:3) +
  coord_cartesian(ylim = c(0.6, 8), clip = "off") +
  labs(x = "Intensidade da mudança (NES, enriquecimento de vias)", y = NULL) +
  theme_minimal(base_size = 17, base_family = FONT) +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        panel.grid.major.x = element_line(colour = "#E6E4DD", linewidth = 0.4),
        axis.text.y = element_text(colour = "#1A2233", size = 17),
        axis.text.x = element_text(colour = "#3F4756"),
        axis.title.x = element_text(colour = "#3F4756", size = 15, margin = margin(t = 8)),
        legend.position = "top", legend.text = element_text(size = 16),
        plot.margin = margin(10, 20, 10, 10))

dir.create("figuras_video", showWarnings = FALSE)
ggsave("figuras_video/efeitos_DOX.png", p, width = 10, height = 6.4, dpi = 220,
       device = ragg::agg_png, bg = "white")
