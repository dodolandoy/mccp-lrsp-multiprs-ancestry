# =============================================================================
# 05_brier_miscoverage.R
#
# Calibration at a fixed error level (default alpha = 0.05), each method
# assessed with the metric appropriate to its framework:
#   - MCCP  : empirical miscoverage (has a conformal coverage guarantee)
#   - LR-SP : Brier score on the coverage-matched selected subset
#
# The two measures quantify different properties and are reported separately,
# not as a direct comparison. 95% CIs are obtained by bootstrap.
#
# Reads the per-individual output of 01_mccp_lr_sp.R (Y_test_label, p0, p1,
# y_test_prob).
#
# -----------------------------------------------------------------------------
# Usage:
#   Rscript 05_brier_miscoverage.R <input_file> <out_prefix> [alpha] [n_boot] [label]
#
#   input_file : per-individual output from 01_mccp_lr_sp.R
#   out_prefix : path prefix (writes <out_prefix>.csv and <out_prefix>.tif)
#   alpha      : nominal error level (default 0.05)
#   n_boot     : bootstrap replicates (default 500)
#   label      : optional plot title
# =============================================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(scales)
})

# -----------------------------------------------------------------------------
# Arguments
# -----------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript 05_brier_miscoverage.R <input_file> <out_prefix> [alpha] [n_boot] [label]")
}
input_file <- args[1]
out_prefix <- args[2]
alpha_use  <- if (length(args) >= 3) as.numeric(args[3]) else 0.05
n_boot     <- if (length(args) >= 4) as.integer(args[4]) else 500
plot_label <- if (length(args) >= 5) args[5] else ""

col_mccp <- "#E64B35"
col_lrsp <- "#0D6EFD"

# -----------------------------------------------------------------------------
# LR-SP symmetric thresholds matched to MCCP coverage
# -----------------------------------------------------------------------------
lrsp_thresholds <- function(q, coverage) {
  q_frac <- max(min(coverage / 2, 0.49), 0)
  list(thr_low  = quantile(q, probs = q_frac,     type = 8, na.rm = TRUE),
       thr_high = quantile(q, probs = 1 - q_frac, type = 8, na.rm = TRUE))
}

# -----------------------------------------------------------------------------
# Core computation for one sample (used for the point estimate and bootstrap)
#   MCCP miscoverage : fraction of individuals whose true-class p-value <= alpha
#   LR-SP Brier      : mean squared error on the coverage-matched tail subset
# -----------------------------------------------------------------------------
compute_metrics <- function(y, p0, p1, q, alpha) {
  singleton <- (p1 > alpha & p0 <= alpha) | (p0 > alpha & p1 <= alpha)
  coverage  <- mean(singleton)

  thr <- lrsp_thresholds(q, coverage)
  lrsp_sel <- (q >= thr$thr_high) | (q <= thr$thr_low)

  miscoverage <- mean((y == 1 & p1 <= alpha) | (y == 0 & p0 <= alpha))
  brier_lrsp  <- if (sum(lrsp_sel) > 0) mean((y[lrsp_sel] - q[lrsp_sel])^2) else NA_real_

  list(
    coverage = coverage, miscoverage = miscoverage, brier_lrsp = brier_lrsp,
    n_mccp = sum(singleton), n_lrsp = sum(lrsp_sel),
    cases_mccp = sum(y[singleton] == 1), controls_mccp = sum(y[singleton] == 0),
    cases_lrsp = sum(y[lrsp_sel] == 1),  controls_lrsp = sum(y[lrsp_sel] == 0)
  )
}

# -----------------------------------------------------------------------------
# Load and check
# -----------------------------------------------------------------------------
df <- read_tsv(input_file, show_col_types = FALSE)
required <- c("Y_test_label", "p0", "p1", "y_test_prob")
missing  <- setdiff(required, names(df))
if (length(missing) > 0) stop("Missing columns: ", paste(missing, collapse = ", "))

y  <- as.integer(df$Y_test_label)
p0 <- as.numeric(df$p0)
p1 <- as.numeric(df$p1)
q  <- as.numeric(df$y_test_prob)

# -----------------------------------------------------------------------------
# Point estimate + bootstrap CIs
# -----------------------------------------------------------------------------
core <- compute_metrics(y, p0, p1, q, alpha_use)

set.seed(2008)
boot <- replicate(n_boot, {
  idx <- sample(seq_along(y), replace = TRUE)
  b <- compute_metrics(y[idx], p0[idx], p1[idx], q[idx], alpha_use)
  c(miscoverage = b$miscoverage, brier_lrsp = b$brier_lrsp)
})
boot <- as.data.frame(t(boot))

ci_miscov <- quantile(boot$miscoverage, c(0.025, 0.975), na.rm = TRUE)
ci_brier  <- quantile(boot$brier_lrsp,  c(0.025, 0.975), na.rm = TRUE)

# -----------------------------------------------------------------------------
# Results table
# -----------------------------------------------------------------------------
results <- tibble(
  alpha              = alpha_use,
  coverage_pct       = round(core$coverage * 100, 1),
  cases_mccp         = core$cases_mccp,
  controls_mccp      = core$controls_mccp,
  cases_lrsp         = core$cases_lrsp,
  controls_lrsp      = core$controls_lrsp,
  miscoverage_mccp   = round(core$miscoverage, 3),
  miscoverage_lcl95  = round(ci_miscov[1], 3),
  miscoverage_ucl95  = round(ci_miscov[2], 3),
  brier_lrsp         = round(core$brier_lrsp, 3),
  brier_lrsp_lcl95   = round(ci_brier[1], 3),
  brier_lrsp_ucl95   = round(ci_brier[2], 3)
)
write_csv(results, paste0(out_prefix, ".csv"))

# -----------------------------------------------------------------------------
# Figure: MCCP miscoverage and LR-SP Brier side by side, with the target
# error level (alpha) as a reference line for miscoverage.
# -----------------------------------------------------------------------------
plot_df <- tibble(
  Method = factor(c("MCCP", "LR-SP"), levels = c("MCCP", "LR-SP")),
  metric = c("MCCP - Miscoverage rate", "LR-SP - Brier score"),
  value  = c(core$miscoverage, core$brier_lrsp),
  lo     = c(ci_miscov[1], ci_brier[1]),
  hi     = c(ci_miscov[2], ci_brier[2])
)

ref_lab <- sprintf("Target miscoverage (\u03b1 = %.2f)", alpha_use)

p <- ggplot(plot_df, aes(x = Method, y = value, fill = metric)) +
  geom_col(width = 0.58) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.15, linewidth = 0.35) +
  geom_text(aes(label = number(value, accuracy = 0.001)),
            vjust = -0.6, size = 3, show.legend = FALSE) +
  geom_hline(aes(yintercept = alpha_use, linetype = ref_lab),
             colour = "grey35", linewidth = 0.35) +
  scale_y_continuous("Score", limits = c(0, 1),
                     expand = expansion(mult = c(0.02, 0.10))) +
  scale_fill_manual(values = c("LR-SP - Brier score" = col_lrsp,
                               "MCCP - Miscoverage rate" = col_mccp), name = NULL) +
  scale_linetype_manual(name = NULL, values = setNames("dashed", ref_lab)) +
  labs(title = plot_label) +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        legend.position = "bottom",
        plot.title = element_text(face = "bold", hjust = 0.5))

ggsave(paste0(out_prefix, ".tif"), p, width = 5, height = 5,
       units = "in", dpi = 300, compression = "lzw", bg = "white")

cat("Results written to:", paste0(out_prefix, ".csv"), "\n")
cat("Figure written to:  ", paste0(out_prefix, ".tif"), "\n")
