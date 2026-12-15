# make_figures.R -- regenerate the data figures (Figs 3-5) of
# "Ranking allele-specific DNA probes using the stability of uninterrupted matched segments"
# from the supplementary tables in results/supplementary/.
#
# Fig 1 and Fig 2 are schematics and are not regenerated here.
#
# Usage:   Rscript code/make_figures.R
# Expects the repository root as working directory (or run via run_analysis.sh).
# Output:  figures/fig3_variance.png (manuscript Fig. 3), figures/fig4_stringency_sweep.png
#          (manuscript Fig. 4), figures/fig5_top_recovery.png (300 dpi PNG + editable SVG)
#
# Requires: ggplot2, dplyr, tidyr.

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr)
})

root <- "."
FIGD <- file.path(root, "figures")
# Works from the repository root (results/supplementary/) or standalone next to
# a supplementary/ folder, e.g. the submission package.
SUPD <- if (dir.exists(file.path(root, "results", "supplementary")))
  file.path(root, "results", "supplementary") else file.path(root, "supplementary")
dir.create(FIGD, showWarnings = FALSE, recursive = TRUE)

CB <- c(KRAS = "#0279EE", BRAF = "#FF9400")   # colorblind-safe panel colours
base_theme <- theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(size = 11, face = "bold"),
        plot.margin = margin(10, 12, 10, 10))

save_fig <- function(p, name, w = 5.6, h = 3.5) {
  ggsave(file.path(FIGD, paste0(name, ".png")), p,
         width = w, height = h, dpi = 300, bg = "white")
  # editable vector version (text stays text)
  ggsave(file.path(FIGD, paste0(name, ".svg")), p,
         width = w, height = h, device = svglite::svglite)
  message("saved figures/", name, ".png/.svg")
}

## ---- Figure 4: topology contributes more as stringency rises --------------
# Partial correlation of Z_box,NN with measured selectivity beyond the scalar
# free-energy column, across the 16-condition sweep.
s12 <- read.csv(file.path(SUPD, "S16_stringency_sweep.csv"))
s12$condition <- paste0(s12$gene, " (", s12$salt_mM, " mM Na+)")
p3 <- ggplot(s12, aes(temp_C, partial_r_Zbox_beyond_dGNN, colour = condition)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey50", linewidth = 0.4) +
  geom_line(linewidth = 0.6, alpha = 0.8) +
  geom_point(size = 1.8) +
  scale_colour_manual(values = c("#0279EE", "#75A025", "#FF9400"), name = NULL) +
  labs(x = "Hybridization temperature (°C)",
       y = expression(atop("Added correlation of Z"["box,NN"],
                           "beyond the panel's published NN model")),
       title = "Added predictive information rises with stringency") +
  base_theme
save_fig(p3, "fig4_stringency_sweep")

## ---- Figure 4: variance explained by each scoring approach ----------------
# R^2 (bootstrap 95% CI) for the scoring approaches at the primary conditions:
# S_ECI and Z_box,NN from S11 part A; the published dG_NN column and the
# folding programs from S3 part A (CIs bootstrap over probes, 2,000 resamples).
# The melting temperature is computed in S3 part A but not plotted.
s3a <- read.csv(file.path(SUPD, "S6_implementations_partA.csv"))
s11 <- read.csv(file.path(SUPD, "S15_model_classes_partA.csv"))
s3map <- c("published scalar NN (the dG_NN column distributed with the panel)" = "Panel's published NN model",
           "ViennaRNA 2.8 (DNA params, free alignment)" = "ViennaRNA",
           "primer3 thermodynamic alignment" = "primer3",
           "RNAstructure DuplexFold" = "RNAstructure")
f4 <- rbind(
  s11 %>% filter(model %in% c("S_ECI", "Z_box,NN")) %>%
    transmute(gene, model = ifelse(model == "S_ECI", "S_ECI (topology only)", "Z_box,NN"),
              R2, ci_lower, ci_upper),
  s3a %>% filter(!is.na(R2), program %in% names(s3map)) %>%
    transmute(gene, model = unname(s3map[program]), R2, ci_lower, ci_upper))
# Bar order groups the comparison into the three tiers a designer chooses
# between: topology only (no energies), public folding tools (free to realign),
# and the panel's published NN energies evaluated on the designed alignment.
lvl <- c("S_ECI (topology only)", "ViennaRNA", "primer3", "RNAstructure",
         "Panel's published NN model", "Z_box,NN")
group_bands <- function()
  list(annotate("rect", xmin = 0.5, xmax = 1.5, ymin = -Inf, ymax = Inf,
                alpha = 0.03, fill = "grey20"),
       annotate("rect", xmin = 1.5, xmax = 4.5, ymin = -Inf, ymax = Inf,
                alpha = 0.05, fill = "grey20"),
       annotate("rect", xmin = 4.5, xmax = 6.5, ymin = -Inf, ymax = Inf,
                alpha = 0.10, fill = "grey20"),
       annotate("text", x = 1, y = Inf, vjust = 1.4, hjust = 0.5, size = 2.0,
                fontface = 4, label = "Topology only\n(no energies)"),
       annotate("text", x = 3, y = Inf, vjust = 1.4, hjust = 0.5, size = 2.0,
                fontface = 4, label = "Public folding tools\n(pick their own\nalignment)"),
       annotate("text", x = 5.5, y = Inf, vjust = 1.4, hjust = 0.5, size = 2.0,
                fontface = 4, label = "Published NN energies\n(alignment fixed\nby the design)"))
f4$model <- factor(f4$model, lvl)
p4 <- ggplot(f4, aes(as.numeric(model), R2, fill = model == "Z_box,NN")) +
  facet_wrap(~gene, nrow = 1) +
  group_bands() +
  geom_col(width = 0.7, colour = "black", linewidth = 0.3) +
  geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper), width = 0.15, linewidth = 0.4) +
  geom_text(aes(y = ci_upper + 0.02, label = sprintf("%.2f", R2)), size = 2.5) +
  scale_fill_manual(values = c(`FALSE` = "grey72", `TRUE` = "#0279EE"), guide = "none") +
  scale_x_continuous(breaks = seq_along(lvl), labels = lvl,
                     expand = expansion(add = 0.6)) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.42))) +
  labs(x = NULL,
       y = expression(R^2 * " against measured selectivity"),
       title = "Variance explained at the primary conditions") +
  base_theme + theme(axis.text.x = element_text(angle = 30, hjust = 1),
                    plot.margin = margin(20, 20, 30, 45))
save_fig(p4, "fig3_variance", 7.6, 3.8)

## ---- Figure 5: best probes recovered by each score ------------------------
# Of the 31 probes with the highest measured selectivity, how many each score
# also places in its own top 5%. Bars are medians over 1,000 random tie-breaks;
# whiskers show the 25th-75th percentile of the same tie-break distribution
# (S13 part B), which is the variation a designer actually faces.
s13  <- read.csv(file.path(SUPD, "S17_top_quantile.csv"))
s13map <- c("S_ECI" = "S_ECI (topology only)",
            "folding free energy" = "ViennaRNA",
            "Z_box,NN" = "Z_box,NN",
            "published NN model (dG_NN column)" = "Panel's published NN model",
            "primer3 alignment" = "primer3",
            "RNAstructure DuplexFold" = "RNAstructure")
f5 <- s13 %>% filter(quantile == "top 5%", model %in% names(s13map)) %>%
  transmute(gene, model = unname(s13map[model]),
            recovered = recovered_median, lo = recovered_q25, hi = recovered_q75)
f5$model <- factor(f5$model, lvl)
p5 <- ggplot(f5, aes(as.numeric(model), recovered, fill = model == "Z_box,NN")) +
  facet_wrap(~gene, nrow = 1) +
  group_bands() +
  geom_col(width = 0.7, colour = "black", linewidth = 0.3) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.15, linewidth = 0.4) +
  geom_text(aes(y = pmax(hi, recovered) + 1.2, label = round(recovered)), size = 2.5) +
  scale_fill_manual(values = c(`FALSE` = "grey72", `TRUE` = "#0279EE"), guide = "none") +
  scale_x_continuous(breaks = seq_along(lvl), labels = lvl,
                     expand = expansion(add = 0.6)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.44))) +
  labs(x = NULL,
       y = "Probes recovered (of 31)",
       title = "Recovery of the best-measured probes") +
  base_theme + theme(axis.text.x = element_text(angle = 30, hjust = 1),
                    plot.margin = margin(20, 20, 30, 45))
save_fig(p5, "fig5_top_recovery", 7.6, 3.8)
