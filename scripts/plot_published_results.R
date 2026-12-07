#!/usr/bin/env Rscript
# Regenerate the repository figure using only published Table S7.
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(trailingOnly = TRUE)
output <- if (length(args)) args[1] else "docs/assets/published_results.png"
x <- read.csv("data/published/Table_S7_individual_abundances.csv")
x$Previously_excluded <- as.logical(x$Previously_excluded)
selected <- grepl("^5-Methyltetrahydrofolic|^Taurocholic|^PI\\(|^Adenosine triphosphate|^L-Lactic", x$Metabolite)
x <- x[selected, ]
x$Feature <- sub("_(pos|neg)$", "", x$Metabolite)
x$Feature[x$Feature == "5-Methyltetrahydrofolic acid"] <- "5-Methyltetrahydrofolate"
x$Feature[x$Feature == "Adenosine triphosphate"] <- "ATP"
x$Feature[x$Feature == "L-Lactic acid"] <- "Lactate"
x$Feature <- factor(x$Feature, levels = unique(x$Feature))
x$Group <- factor(x$Group, levels = c("Control_10min", "Control_45min", "THz_10min", "THz_45min", "IR_10min", "IR_45min"))
x$Treatment <- factor(sub("_.*", "", x$Group), levels = c("Control", "THz", "IR"))
x$Sample_status <- ifelse(x$Previously_excluded, "Previously excluded", "Included originally")
x$Relative_log2 <- log2(x$Relative_to_control10_geometric_mean)
p <- ggplot(x, aes(Group, Relative_log2)) +
  geom_hline(yintercept = 0, linewidth = 0.35, colour = "#cbd5e1") +
  stat_summary(fun = mean, geom = "point", shape = 95, size = 8, colour = "#253247") +
  geom_point(aes(colour = Treatment, shape = Sample_status),
             position = position_jitter(width = 0.13, height = 0, seed = 42),
             size = 2.4, stroke = 1, alpha = 0.9) +
  facet_wrap(~Feature, ncol = 3, scales = "free_y") +
  scale_colour_manual(values = c(Control = "#65758b", THz = "#c35c32", IR = "#13878a")) +
  scale_shape_manual(values = c("Included originally" = 16, "Previously excluded" = 5)) +
  scale_x_discrete(labels = c("Ctrl\n10", "Ctrl\n45", "THz\n10", "THz\n45", "IR\n10", "IR\n45")) +
  labs(title = "Metabolomic profiles after THz and IR exposure",
       subtitle = "Human corneal stromal fibroblasts | measured 72 h after irradiation",
       x = "Exposure condition and duration (minutes)",
       y = "Log2 abundance relative to Control 10-min mean",
       colour = NULL, shape = NULL,
       caption = "Source: published Supplementary Table S7 | Butikova et al., Experimental Eye Research\nDOI: 10.1016/j.exer.2026.111343 | Points: biological samples; bars: group means") +
  theme_minimal(base_size = 12, base_family = "Liberation Sans") +
  theme(plot.background = element_rect(fill = "#ffffff", colour = NA),
        plot.title = element_text(size = 22, face = "bold", colour = "#183447", margin = margin(b = 8)),
        plot.subtitle = element_text(size = 12, colour = "#526579", margin = margin(b = 18)),
        plot.caption = element_text(size = 9, colour = "#526579", hjust = 0, margin = margin(t = 16)),
        strip.text = element_text(face = "bold", colour = "#183447", size = 11),
        strip.background = element_rect(fill = "#f0f5f7", colour = NA),
        panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = "#edf1f4"),
        panel.spacing = grid::unit(1.2, "lines"), legend.position = "bottom",
        axis.text.x = element_text(size = 9, colour = "#35475a"),
        plot.margin = margin(24, 24, 18, 20)) +
  guides(colour = guide_legend(order = 1), shape = guide_legend(order = 2))
dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
ggsave(output, p, width = 12, height = 10, dpi = 180, bg = "white")
cat("Saved published-data figure to", output, "\n")
