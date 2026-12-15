# make_fig2.R — regenerate Figure 2 (all six panels) from the supplementary tables.
#
# Data sources (repository paths, run from the repository root):
#   Panel A: results/supplementary/S7_seringhaus_reconstruction.csv  (ACT1 rows)
#   Panel B: results/supplementary/S4_deng_even_random_aggregate.csv
#   Panel C: N_box(L, k) = (L-k+1)(L-k+2)/2 (closed form used throughout the paper)
#   Panel D: the 136-vs-11 example (Methods, "Clustered mismatches" paragraph)
#   Panel E: results/supplementary/S12_affymetrix_correlation_summary.csv
#   Panel F: results/supplementary/S13_HPV_edge_cases.csv
#
# Output: results/figures/Fig_2.png (300 dpi)
# Note: panel B corrects the series labels of the previous figure version
# (evenly distributed mismatches give the LOWER signal curve; see S17).

suppressPackageStartupMessages({library(ggplot2); library(patchwork)})

ROOT <- "." # run from the repository root
SUP  <- file.path(ROOT, "results", "supplementary")
dir.create(file.path(ROOT, "results", "figures"), recursive = TRUE, showWarnings = FALSE)

navy   <- "#1F4096"; coral <- "#E8703F"; midblue <- "#8496C8"; green <- "#2E9E77"
greyln <- "#A6ADBA"; red   <- "#E0294A"

# ---- Panel A: Seringhaus 36-mer, centered vs distributed (staggered) --------
s4 <- read.csv(file.path(SUP, "S7_seringhaus_reconstruction.csv"))
a  <- subset(s4, gene == "ACT1")
a$series <- ifelse(a$scheme == "centered", "Centered MMs", "Distributed MMs")
pA <- ggplot(a, aes(n_mismatches, relative_intensity_loss,
                    colour = series, linetype = series, shape = series)) +
  geom_line(linewidth = 0.7) + geom_point(size = 2.6) +
  scale_colour_manual(values = c("Centered MMs" = navy, "Distributed MMs" = coral)) +
  scale_linetype_manual(values = c("Centered MMs" = "solid", "Distributed MMs" = "dashed")) +
  scale_shape_manual(values = c("Centered MMs" = 16, "Distributed MMs" = 15)) +
  scale_x_continuous(breaks = c(0, 2, 4, 6, 8, 10, 12), limits = c(0, 12.5)) +
  labs(x = "# MMs in 36-mer probe", y = "Relative signal loss from PM",
       colour = NULL, linetype = NULL, shape = NULL) +
  theme_classic(base_size = 10) +
  theme(legend.position = "top", legend.justification = "left",
        legend.text = element_text(size = 8.5), legend.key.size = unit(0.28, "cm"))

# ---- Panel B: Deng 50-mer, evenly vs randomly distributed --------------------
s17 <- read.csv(file.path(SUP, "S4_deng_even_random_aggregate.csv"))
bl  <- rbind(
  data.frame(mismatches = s17$mismatches, signal = s17$evenly_distributed_relative_signal,
             series = "Evenly distributed MMs"),
  data.frame(mismatches = s17$mismatches, signal = s17$randomly_distributed_relative_signal,
             series = "Randomly distributed MMs"))
pB <- ggplot(bl, aes(mismatches, signal, colour = series, linetype = series, shape = series)) +
  geom_hline(yintercept = 0.1, linetype = "dotted", colour = "grey40") +
  geom_line(linewidth = 0.7) + geom_point(size = 2.6) +
  scale_colour_manual(values = c("Evenly distributed MMs" = navy, "Randomly distributed MMs" = coral)) +
  scale_linetype_manual(values = c("Evenly distributed MMs" = "solid", "Randomly distributed MMs" = "dashed")) +
  scale_shape_manual(values = c("Evenly distributed MMs" = 16, "Randomly distributed MMs" = 15)) +
  scale_x_continuous(breaks = 0:7) +
  labs(x = "# MMs in 50-mer probe", y = "Relative signal (MM / PM)",
       colour = NULL, linetype = NULL, shape = NULL) +
  theme_classic(base_size = 10) +
  theme(legend.position = "top", legend.justification = "left",
        legend.text = element_text(size = 8), legend.key.size = unit(0.28, "cm"))

# ---- Panel C: N_box(L, k) closed form ----------------------------------------
nbox <- function(L, k) (L - k + 1) * (L - k + 2) / 2
pc <- expand.grid(L = 1:25, k = 2:5)
pc$N <- nbox(pc$L, pc$k)
pc$k <- factor(paste0("k = ", pc$k, " nt"), levels = paste0("k = ", 2:5, " nt"))
pC <- ggplot(pc, aes(L, N, colour = k, linetype = k)) +
  geom_line(linewidth = 0.8) +
  scale_colour_manual(values = c(navy, coral, green, greyln)) +
  scale_linetype_manual(values = c("solid", "dashed", "dotdash", "dashed")) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Continuous paired island length (L, nt)",
       y = "# retained paired boxes, N_box(L, k)", colour = NULL, linetype = NULL) +
  theme_classic(base_size = 10) +
  theme(legend.position = "top", legend.justification = "left",
        legend.text = element_text(size = 8.5), legend.key.size = unit(0.28, "cm"))

# ---- Panel D: 136-vs-11 sub-box schematic ------------------------------------
# clustered: 18 paired (1-18), 5 MMs (19-23), 2 paired (24-25); N_box = 136
mm_cl <- 19:23
# fragmented: single MMs at 5, 9, 14, 18, 23 -> runs 4,3,4,3,4,2; N_box = 11
mm_fr <- c(5, 9, 14, 18, 23)
runs_fr <- c(4, 3, 4, 3, 4, 2)
run_centers <- c(2.5, 7, 11.5, 16, 20.5, 24.5)

draw_row <- function(mm_pos, title, sub_labels, sub_x) {
  col <- ifelse(seq_len(25) %in% mm_pos, "orange", "grey82")
  df <- data.frame(pos = 1:25, col = col)
  ggplot(df, aes(pos, 1)) +
    geom_tile(aes(fill = col), colour = "white", linewidth = 0.6) +
    scale_fill_identity() +
    annotate("text", x = 13, y = 1.75, label = title, size = 3.1) +
    annotate("text", x = sub_x, y = 0.25, label = sub_labels, size = 2.7) +
    coord_cartesian(xlim = c(0.5, 25.5), ylim = c(0.15, 1.85)) +
    theme_void(base_size = 10)
}
pD_top <- draw_row(mm_cl, "Clustered mismatches: N_box(k=3) = 136", "L = 18", 13)
pD_bot <- draw_row(mm_fr, "Fragmented mismatches: N_box(k=3) = 11",
                   paste0("L = ", runs_fr), run_centers)
pD_axis <- ggplot(data.frame(x = 1:25), aes(x)) +
  scale_x_continuous(breaks = c(0, 10, 20), limits = c(0.5, 25.5),
                     expand = expansion(mult = c(0, 0))) +
  labs(x = "Nucleotide position along probe (25-mer)") +
  theme_classic(base_size = 10) +
  theme(axis.line.y = element_blank(), axis.text.y = element_blank(),
        axis.ticks.y = element_blank(), axis.title.y = element_blank())
pD <- wrap_elements(full = (pD_top / pD_bot / pD_axis + plot_layout(heights = c(1, 1, 0.35))))

# ---- Panel E: Affymetrix correlation summary ---------------------------------
s9 <- read.csv(file.path(SUP, "S12_affymetrix_correlation_summary.csv"))
e <- subset(s9, Predictor %in% c("S_ECI", "N_box_k3", "DeltaG37_kcal_mol"))
e$Predictor <- factor(e$Predictor, levels = c("S_ECI", "N_box_k3", "DeltaG37_kcal_mol"),
                      labels = c("ECI score", "N_box, k=3", "Scalar \u0394G37"))
e$Subset <- factor(e$Subset, levels = c("2-4 mismatch subset", "strict 3-mismatch subset"),
                   labels = c("2-4 MM probes", "strict 3-MM probes"))
e$lab <- ifelse(e$Pearson_r >= 0, paste0("+", sprintf("%.2f", e$Pearson_r)),
                sprintf("%.2f", e$Pearson_r))
pE <- ggplot(e, aes(Subset, Pearson_r, fill = Predictor)) +
  geom_hline(yintercept = 0, colour = "black", linewidth = 0.4) +
  geom_col(position = position_dodge(0.9), width = 0.85, colour = "black", linewidth = 0.25) +
  geom_text(aes(label = lab, group = Predictor),
            position = position_dodge(0.9), vjust = -0.4, size = 2.7) +
  scale_fill_manual(values = c(navy, coral, midblue)) +
  scale_y_continuous(limits = c(-0.62, 1.12),
                     breaks = c(-0.6, -0.4, -0.2, 0, 0.2, 0.4, 0.6, 0.8, 1.0),
                     labels = c("-0.6", "-0.4", "-0.2", "0", "0.2", "0.4", "0.6", "0.8", "1.0")) +
  labs(x = NULL, y = "Correlation with probe signal intensity (r)", fill = NULL) +
  theme_classic(base_size = 10) +
  theme(legend.position = "top", legend.text = element_text(size = 8.5),
        legend.key.size = unit(0.28, "cm"))

# ---- Panel F: HPV benchmark margins ------------------------------------------
s10 <- read.csv(file.path(SUP, "S13_HPV_edge_cases.csv"))
s10$flag <- ifelse(s10$probe_pair == "CP21/HPV54", "boundary", "case")
# manual label placement to avoid overlap
lab_off <- data.frame(
  probe_pair = c("CP1/HPV6", "CP33/HPV70", "CP29/HPV66", "CP34/HPV72",
                 "CP9/HPV33", "CP5/HPV18", "CP21/HPV54"),
  dx = c(-0.35, 0, 0.45, -0.45, 0.35, -0.35, 0.35),
  dy = c(0, 4, 4, -6, 0, 4, 0),
  hj = c(1, 0.5, 0, 1, 0, 1, 0))
s10 <- merge(s10, lab_off, by = "probe_pair")
pF <- ggplot(s10, aes(exploratory_ddG37_margin, S_ECI_margin, colour = flag)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey55") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey55") +
  geom_point(size = 3) +
  geom_text(aes(x = exploratory_ddG37_margin + dx, y = S_ECI_margin + dy,
                label = probe_pair, hjust = hj), size = 2.5, colour = "black",
            show.legend = FALSE) +
  scale_colour_manual(values = c(case = navy, boundary = red), guide = "none") +
  scale_x_continuous(breaks = seq(-6, 10, 4), limits = c(-6.6, 10.5)) +
  scale_y_continuous(limits = c(-78, 100), breaks = c(-50, 0, 50, 100)) +
  labs(x = "Thermodynamic selectivity margin, \u0394\u0394G (kcal/mol)",
       y = "Topology margin, \u0394S_ECI") +
  annotate("text", x = -4.5, y = -72, label = "\u2190 Off-target favored", size = 2.6) +
  annotate("text", x =  7.2, y = -72, label = "Intended target favored \u2192", size = 2.6) +
  theme_classic(base_size = 10)

fig <- (pA | pB) / (pC | pD) / (pE | pF) +
  plot_layout(heights = c(1, 1, 1)) +
  plot_annotation(tag_levels = list(c("A", "B", "C", "D", "E", "F"))) &
  theme(plot.tag = element_text(face = "bold", size = 15),
        plot.tag.position = "topleft")

ggsave(file.path(ROOT, "results", "figures", "Fig_2.png"), fig,
       width = 9.2, height = 12.2, dpi = 300, bg = "white")
ggsave(file.path(ROOT, "results", "figures", "Fig_2.svg"), fig,
       width = 9.2, height = 12.2, device = svglite::svglite)
cat("Fig_2.png/.svg written:", file.path(ROOT, "results", "figures"), "\n")
