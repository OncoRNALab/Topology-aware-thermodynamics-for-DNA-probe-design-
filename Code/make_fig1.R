# make_fig1.R — regenerate Figure 1 (two schematic panels) in R.
#
# Replaces the previous hand-made Fig 1 with the same layout and alignment,
# relabelled with the descriptor vocabulary used throughout the revised text:
#   Panel A: whole-duplex descriptor  (scalar NN free energy of the full alignment)
#   Panel B: retained-segment descriptor (Z_box,NN: one NN weight per retained
#            segment, with edge corrections deciding which segments are retained)
#
# The example alignment (17-mer probe, mismatches at probe positions 5 and 13,
# 1-based) is the same as in the previous figure version; only titles, labels
# and captions change. No data are plotted.
#
# Output: results/figures/Fig_1.png (300 dpi)

suppressPackageStartupMessages({library(ggplot2); library(patchwork)})

ROOT <- "." # run from the repository root
dir.create(file.path(ROOT, "results", "figures"), recursive = TRUE, showWarnings = FALSE)

navy <- "#1F4096"; green <- "#2E9E77"; red <- "#E0294A"
boxfill <- "green"; boxcol <- "#2E9E77"

probe  <- strsplit("ACGTAGCTGACGTCAGT", "")[[1]]
target <- strsplit("TGCAGCGACTGCCGTCA", "")[[1]]
L <- length(probe)                       # 17
mm_pos <- c(5, 13)                       # 1-based probe positions of the mismatches
boxes <- list(c(1, 4), c(6, 12), c(14, 17))   # retained segments (1-based, inclusive)
box_len <- sapply(boxes, function(b) b[2] - b[1] + 1)  # 4, 7, 4

draw_panel <- function(show_boxes, title) {
  df <- rbind(
    data.frame(pos = 1:L, base = probe,  row = 1),
    data.frame(pos = 1:L, base = target, row = 0))
  tile_fill <- if (show_boxes) "#E8F5EE" else "grey92"
  p <- ggplot(df, aes(pos, row)) +
    geom_tile(aes(fill = tile_fill),
              colour = "white", linewidth = 0.8, height = 0.92) +
    scale_fill_identity() +
    geom_text(aes(label = base, colour = "grey25"), size = 3.4, fontface = "bold") +
    scale_colour_identity() +
    # mismatch crosses between the two rows
    annotate("tile", x = mm_pos, y = 0.5, width = 0.92, height = 0.08,
             fill = "white") +
    annotate("text", x = mm_pos, y = 0.5, label = "X", colour = red,
             size = 3.4, fontface = "bold") +
    annotate("text", x = -5.3, y = 1, label = "Probe (5'\u21923')", hjust = 0,
             size = 2.7, colour = navy) +
    annotate("text", x = -5.3, y = 0, label = "Target (3'\u21925')", hjust = 0,
             size = 2.7, colour = "grey25") +
    labs(title = title) +
    theme_void(base_size = 10) +
    theme(plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
          plot.margin = margin(2, 4, 2, 4))
  if (show_boxes) {
    for (i in seq_along(boxes)) {
      b <- boxes[[i]]
      p <- p + annotate("rect",
                        xmin = b[1] - 0.46, xmax = b[2] + 0.46,
                        ymin = -0.46, ymax = 1.46,
                        fill = NA, colour = boxcol, linewidth = 0.7,
                        linetype = "solid")
      p <- p + annotate("text", x = (b[1] + b[2]) / 2, y = -0.78,
                        label = paste0("Segment ", i, "\nlength = ", box_len[i]),
                        colour = boxcol, size = 2.8, lineheight = 0.95)
    }
    p <- p + annotate("text", x = mm_pos, y = 1.78, label = "edge",
                      colour = "grey30", size = 2.6, fontface = "italic")
  } else {
    p <- p + annotate("segment", x = 0.55, xend = L + 0.45, y = -0.62, yend = -0.62,
                      colour = "grey25", linewidth = 0.5) +
      annotate("segment", x = 0.55, xend = 0.55, y = -0.62, yend = -0.78,
               colour = "grey25", linewidth = 0.5) +
      annotate("segment", x = L + 0.45, xend = L + 0.45, y = -0.62, yend = -0.78,
               colour = "grey25", linewidth = 0.5) +
      annotate("segment", x = (L + 1) / 2, xend = (L + 1) / 2, y = -0.62, yend = -0.92,
               colour = "grey25", linewidth = 0.5)
  }
  p
}

pA <- draw_panel(FALSE, "Whole-duplex descriptor") +
  annotate("text", x = L / 2 + 0.5, y = -1.35,
           label = "\u0394G = \u03a3 \u0394G_NN (full alignment)",
           size = 3.6) +
  annotate("text", x = L / 2 + 0.5, y = -2.0,
           label = "One value for the full alignment;\nposition along the duplex is not retained",
           size = 3.2, lineheight = 0.95) +
  lims(x = c(-5.6, L + 0.6), y = c(-2.4, 1.75))

pB <- draw_panel(TRUE, "Retained-segment descriptor") +
  annotate("text", x = L / 2 + 0.5, y = -1.7,
           label = "Z_box,NN = \u03a3 exp[\u2212\u0394G_NN(box, T)/RT]",
           size = 3.6) +
  annotate("text", x = L / 2 + 0.5, y = -2.35,
           label = "One NN weight per retained segment;\nedges decide which segments are retained",
           size = 3.2, lineheight = 0.95) +
  lims(x = c(-5.6, L + 0.6), y = c(-2.75, 2.05))

fig <- pA | pB

ggsave(file.path(ROOT, "results", "figures", "Fig_1.png"), fig,
       width = 9.2, height = 4.6, dpi = 300, bg = "white")
ggsave(file.path(ROOT, "results", "figures", "Fig_1.svg"), fig,
       width = 9.2, height = 4.6, device = svglite::svglite)
cat("Fig_1.png/.svg written:", file.path(ROOT, "results", "figures"), "\n")
