# =============================================================================
# 03_performance_plots.R
#
# Plots the four discrimination metrics (AUROC, PPV, NPV, Recall) produced by
# 02_performance.R for a single train/test analysis, as a 2x2 figure.
#
# Each panel shows MCCP and LR-SP as a function of sample coverage, with:
#   - lines for each method
#   - shaded 95% confidence bands
#   - MCCP points sized by the expected error level (alpha)
#   - a dashed vertical line at the MCCP operating point closest to alpha = 0.05
#
# -----------------------------------------------------------------------------
# Usage:
#   Rscript 03_performance_plots.R <in_prefix> <out_file> [title]
#
#   in_prefix : prefix of the CSVs written by 02_performance.R
#               (reads <in_prefix>_AUCs.csv, _PPVs.csv, _NPVs.csv, _Recalls.csv)
#   out_file  : output figure path (.tif or .pdf)
#   title     : optional figure title (e.g. "Stroke - AFR")
# =============================================================================

library(ggplot2)
library(dplyr)
library(patchwork)
library(readr)

# -----------------------------------------------------------------------------
# Arguments
# -----------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2 || length(args) > 3) {
  stop("Usage: Rscript 03_performance_plots.R <in_prefix> <out_file> [title]")
}
in_prefix <- args[1]
out_file  <- args[2]
fig_title <- if (length(args) == 3) args[3] else ""

col_mccp  <- "#800020"
col_lrsp  <- "darkblue"

# -----------------------------------------------------------------------------
# Read one metric CSV (written by 02_performance.R)
# -----------------------------------------------------------------------------
read_metric <- function(suffix) {
  f <- paste0(in_prefix, suffix, ".csv")
  if (!file.exists(f)) stop("Missing file: ", f)
  read_csv(f, show_col_types = FALSE)
}

# -----------------------------------------------------------------------------
# One panel: metric vs coverage, MCCP vs LR-SP.
#   alpha = empirical coverage (x-axis, shown as %)
#   col   = nominal error level (used to size MCCP points)
# -----------------------------------------------------------------------------
make_panel <- function(df, ylab) {

  df <- df %>%
    mutate(Method = recode(g, "MCCP" = "MCCP", "Classic" = "LR-SP", .default = g),
           coverage_pct = alpha * 100)

  # MCCP operating point closest to expected error 0.05 (for the reference line)
  mccp <- df %>% filter(Method == "MCCP", !is.na(value), !is.na(col))
  x_line <- if (nrow(mccp) > 0) {
    mccp$coverage_pct[which.min(abs(mccp$col - 0.05))]
  } else NA_real_

  p <- ggplot(df, aes(x = coverage_pct, y = value)) +
    geom_ribbon(data = subset(df, Method == "MCCP"),
                aes(ymin = value_lower, ymax = value_upper),
                fill = col_mccp, alpha = 0.08) +
    geom_ribbon(data = subset(df, Method == "LR-SP"),
                aes(ymin = value_lower, ymax = value_upper),
                fill = col_lrsp, alpha = 0.08) +
    geom_line(aes(color = Method), linewidth = 0.7) +
    geom_point(data = subset(df, Method == "MCCP"),
               aes(size = col), color = col_mccp, shape = 16, alpha = 0.85) +
    scale_color_manual(values = c("MCCP" = col_mccp, "LR-SP" = col_lrsp), name = "Method") +
    scale_size_continuous(name = "Expected error (\u03b1)",
                          range = c(0.5, 2), limits = c(0.001, 0.40),
                          breaks = c(0.05, 0.10, 0.20, 0.30, 0.40)) +
    labs(x = "Sample coverage (%)", y = ylab) +
    theme_classic(base_size = 9) +
    theme(
      plot.title   = element_text(face = "bold", hjust = 0.5),
      axis.title   = element_text(face = "bold"),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.45),
      legend.position = "bottom"
    )

  if (is.finite(x_line)) {
    p <- p + geom_vline(xintercept = x_line, linetype = "dashed",
                        color = "black", linewidth = 0.4)
  }
  p
}

# -----------------------------------------------------------------------------
# Build the four panels and assemble a 2x2 figure with a shared legend
# -----------------------------------------------------------------------------
p_auc <- make_panel(read_metric("_AUCs"),    "AUROC")
p_ppv <- make_panel(read_metric("_PPVs"),    "PPV")
p_npv <- make_panel(read_metric("_NPVs"),    "NPV")
p_rec <- make_panel(read_metric("_Recalls"), "Recall")

fig <- (p_auc | p_ppv) / (p_npv | p_rec) +
  plot_layout(guides = "collect") +
  plot_annotation(title = fig_title,
                  theme = theme(plot.title = element_text(face = "bold", hjust = 0.5))) &
  theme(legend.position = "bottom")

# -----------------------------------------------------------------------------
# Save (device inferred from extension)
# -----------------------------------------------------------------------------
ext <- tolower(tools::file_ext(out_file))
if (ext == "tif" || ext == "tiff") {
  ggsave(out_file, fig, width = 8, height = 7, units = "in",
         dpi = 300, compression = "lzw", bg = "white")
} else {
  ggsave(out_file, fig, width = 8, height = 7, units = "in", bg = "white")
}
cat("Figure written to:", out_file, "\n")
