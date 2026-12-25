#!/usr/bin/env Rscript
# Usage: Rscript plot_boys_mediation.R mediation_results.tsv output.png
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
all <- read.delim(args[1L])
wanted <- c(indirect = "Indirect", direct = "Direct", total = "Total")
selected <- all[all$model == "maternal" & all$metric %in% names(wanted), ]
stopifnot(nrow(selected) == 6L)
panel_names <- c(
  bmi = paste0("B   BMI (kg/m\u00b2), n = ", unique(selected$n[selected$outcome == "bmi"])),
  hdl = paste0("C   HDL-C (mmol/L), n = ", unique(selected$n[selected$outcome == "hdl"]))
)
selected$panel <- factor(selected$outcome, levels = names(panel_names), labels = panel_names)
selected$statistic <- factor(selected$metric, levels = rev(names(wanted)), labels = rev(wanted))
figure <- ggplot(selected, aes(x = estimate, y = statistic)) +
  geom_vline(xintercept = 0, colour = "#7D8C96", linetype = "22", linewidth = .45) +
  geom_errorbar(aes(xmin = lcl, xmax = ucl, colour = statistic),
                orientation = "y", width = .14, linewidth = .76) +
  geom_point(aes(colour = statistic, shape = statistic), size = 3.25) +
  scale_colour_manual(values = c(Indirect = "#00786C", Direct = "#465D73", Total = "#465D73"),
                       guide = "none") +
  scale_shape_manual(values = c(Indirect = 18, Direct = 16, Total = 16), guide = "none") +
  scale_x_continuous(n.breaks = 5, expand = expansion(mult = .12)) +
  scale_y_discrete(expand = expansion(add = .55)) +
  facet_wrap(vars(panel), ncol = 2, scales = "free_x") +
  labs(
    x = "Difference per 1 mmol/L higher maternal fasting glucose (95% CI)",
    y = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "#E7EDF1", linewidth = .32),
    panel.border = element_rect(colour = "#AAB9C3", linewidth = .42),
    strip.background = element_rect(colour = "#AAB9C3", fill = "#EDF3F6", linewidth = .42),
    strip.text = element_text(face = "bold", colour = "#233B50",
                             margin = margin(7, 8, 7, 8)),
    panel.spacing = grid::unit(17, "pt"),
    axis.ticks.y = element_blank(),
    axis.title.x = element_text(colour = "#273C4E", margin = margin(9, 0, 0, 0)),
    axis.text = element_text(colour = "#344958"),
    plot.margin = margin(10, 13, 10, 10)
  )
ggsave(args[2L], figure, width = 9.2, height = 3.15, dpi = 300, bg = "white")