#!/usr/bin/env Rscript
# Usage: Rscript plot_mss_phenotypes.R mss_models.tsv figure.png
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)

data <- read.delim(args[1])
traits <- c(bmi = "BMI", wc = "Waist circumference", bf = "Body fat percentage",
            tc = "Total cholesterol", hdl = "HDL-C", non_hdl = "Non-HDL-C",
            ldl = "LDL-C", tg = "Triglycerides", glucose = "Fasting glucose",
            insulin = "Fasting insulin", hba1c = "HbA1c")
groups <- c(overall = "All children", boys = "Boys", girls = "Girls")
models <- c("Baseline", "Plus GDM status")
results <- data[data$specification == "archived" & data$trait %in% names(traits), ]
stopifnot(nrow(results) == 66L, all(results$lcl <= results$beta & results$beta <= results$ucl))
results$outcome <- factor(results$trait, levels = rev(names(traits)), labels = rev(traits))
results$panel <- factor(results$stratum, levels = names(groups), labels = groups)
results$model <- factor(results$added_gdm, levels = 0:1, labels = models)
dodge <- position_dodge(width = .57, orientation = "y")
figure <- ggplot(results, aes(x = beta, y = outcome, colour = model, group = model)) +
  geom_vline(xintercept = 0, colour = "#88949F", linetype = "22", linewidth = .46) +
  geom_errorbar(aes(xmin = lcl, xmax = ucl), orientation = "y",
                width = .12, linewidth = .58, position = dodge) +
  geom_point(aes(shape = model, fill = model), size = 2.43,
             stroke = .57, position = dodge) +
  facet_wrap(vars(panel), nrow = 1) +
  scale_colour_manual(values = c("Baseline" = "#485B70", "Plus GDM status" = "#00786C")) +
  scale_fill_manual(values = c("Baseline" = "white", "Plus GDM status" = "#00786C")) +
  scale_shape_manual(values = c("Baseline" = 21, "Plus GDM status" = 23)) +
  scale_x_continuous(breaks = seq(-2, 2, 1), expand = expansion(mult = .065)) +
  scale_y_discrete(expand = expansion(add = .58)) +
  labs(x = "Standardised outcome difference per 1 SD higher MSS (95% CI)",
       y = NULL, shape = NULL, fill = NULL, colour = NULL) +
  theme_bw(base_size = 11.5) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "#E6ECEF", linewidth = .30),
    panel.border = element_rect(colour = "#AEBBC4", linewidth = .45),
    panel.spacing = grid::unit(12, "pt"),
    strip.background = element_rect(fill = "#EEF3F7", colour = "#AEBBC4", linewidth = .45),
    strip.text = element_text(face = "bold", colour = "#233B50", margin = margin(5, 0, 5, 0)),
    axis.title = element_text(colour = "#20303F", margin = margin(9, 0, 2, 0)),
    axis.text = element_text(colour = "#34495A"),
    axis.ticks.y = element_blank(),
    legend.position = "bottom",
    legend.margin = margin(2, 0, 0, 0),
    plot.margin = margin(12, 15, 8, 11)
  )
ggsave(args[2], figure, width = 11.6, height = 6.75, dpi = 300, bg = "white")