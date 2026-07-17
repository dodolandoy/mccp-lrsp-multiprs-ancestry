# =============================================================================
# 03_calibration.R
#
# Expected vs observed error for MCCP and LR-SP.
#
# Reads the per-individual output of 01_mccp_lr_sp.R (Y_test_label, p0, p1,
# y_test_prob) and, for each expected error level alpha in [0, 1], computes the
# observed error for each method (following Sun et al.). A calibration plot is
# produced: observed error vs alpha, with the diagonal indicating perfect
# calibration (observed error = expected error).
#
#   MCCP  : an error occurs when the conformal p-value of the true class <= alpha
#   LR-SP : uses the out-of-sample predicted probability (y_test_prob); an error
#           occurs when a case has probability <= alpha or a control has
#           probability >= 1 - alpha. LR-SP is never re-fitted on the test set.
#
# -----------------------------------------------------------------------------
# Usage:
#   Rscript 03_calibration.R <input_file> <out_prefix> [label]
#
#   input_file : per-individual output from 01_mccp_lr_sp.R
#   out_prefix : path prefix for outputs (writes <out_prefix>.csv and
#                <out_prefix>.tif)
#   label      : optional title shown on the plot (e.g. "Stroke - AFR")
# =============================================================================

library(readr)
library(dplyr)
library(ggplot2)

# -----------------------------------------------------------------------------
# Arguments
# -----------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2 || length(args) > 3) {
  stop("Usage: Rscript 03_calibration.R <input_file> <out_prefix> [label]")
}
input_file <- args[1]
out_prefix <- args[2]
plot_label <- if (length(args) == 3) args[3] else ""

alpha_grid <- seq(0, 1, by = 0.01)

# -----------------------------------------------------------------------------
# Observed error (Sun et al.)
# -----------------------------------------------------------------------------
observed_error_mccp <- function(y, p0, p1, alpha) {
  mean((y == 1 & p1 <= alpha) | (y == 0 & p0 <= alpha), na.rm = TRUE)
}
observed_error_lrsp <- function(y, q, alpha) {
  mean((y == 1 & q <= alpha) | (y == 0 & q >= 1 - alpha), na.rm = TRUE)
}

# -----------------------------------------------------------------------------
# Load and check
# -----------------------------------------------------------------------------
df <- read_delim(input_file, delim = "\t", show_col_types = FALSE)

required <- c("Y_test_label", "p0", "p1", "y_test_prob")
missing  <- setdiff(required, names(df))
if (length(missing) > 0) {
  stop("Missing columns in ", input_file, ": ", paste(missing, collapse = ", "))
}

df <- df %>%
  mutate(y  = as.integer(Y_test_label),
         p0 = as.numeric(p0),
         p1 = as.numeric(p1),
         q  = as.numeric(y_test_prob)) %>%
  filter(!is.na(y), !is.na(p0), !is.na(p1), !is.na(q))

n_total <- nrow(df)
n_cases <- sum(df$y == 1)

# -----------------------------------------------------------------------------
# Compute curves
# -----------------------------------------------------------------------------
curves <- bind_rows(
  tibble(Method = "MCCP",  alpha = alpha_grid,
         observed_error = sapply(alpha_grid, function(a) observed_error_mccp(df$y, df$p0, df$p1, a))),
  tibble(Method = "LR-SP", alpha = alpha_grid,
         observed_error = sapply(alpha_grid, function(a) observed_error_lrsp(df$y, df$q, a)))
)

write_csv(curves, paste0(out_prefix, ".csv"))

# -----------------------------------------------------------------------------
# Plot
# -----------------------------------------------------------------------------
p <- ggplot(curves, aes(x = alpha, y = observed_error, color = Method)) +
  geom_abline(aes(color = "Optimal"), slope = 1, intercept = 0, linewidth = 0.75) +
  geom_line(linewidth = 0.85, lineend = "round") +
  scale_x_continuous("Expected error (\u03b1)", limits = c(0, 1),
                     breaks = seq(0, 1, 0.25)) +
  scale_y_continuous("Observed error", limits = c(0, 1),
                     breaks = seq(0, 1, 0.25)) +
  scale_color_manual(
    values = c("LR-SP" = "#1F77B4", "MCCP" = "#8B0000", "Optimal" = "#D39B00"),
    breaks = c("LR-SP", "MCCP", "Optimal"), name = NULL
  ) +
  labs(title = plot_label,
       subtitle = paste0("N = ", format(n_total, big.mark = ","),
                         " | Cases = ", format(n_cases, big.mark = ","))) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    plot.title = element_text(face = "bold")
  )

ggsave(paste0(out_prefix, ".tif"), plot = p, width = 5, height = 5,
       units = "in", dpi = 300, bg = "white", compression = "lzw")

cat("Calibration curves written to:", paste0(out_prefix, ".csv"), "\n")
cat("Calibration plot written to:  ", paste0(out_prefix, ".tif"), "\n")
