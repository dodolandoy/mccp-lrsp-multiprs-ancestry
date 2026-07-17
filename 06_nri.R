# =============================================================================
# 06_nri.R
#
# Net Reclassification Improvement (NRI) between MCCP and LR-SP, computed
# symmetrically. Both arms select a subset (MCCP: singleton prediction sets;
# LR-SP: coverage-matched symmetric probability tails), a logistic model is
# refitted within each selected subset, and individuals are classified using
# the Youden-optimal ROC threshold. The NRI compares these two binary
# classifications.
#
# Event, non-event, and total NRI are reported with 95% bootstrap CIs across a
# grid of nominal error levels. A guard (>= 10 cases and 10 controls, plus an
# AUROC >= 0.999 check for perfect separation) marks unreliable subsets as NA.
#
# Reads the per-individual output of 01_mccp_lr_sp.R (Y_test_label, p0, p1,
# y_test_prob, predictors).
#
# -----------------------------------------------------------------------------
# Usage:
#   Rscript 06_nri.R <input_file> <prs_scores> <covar> <out_prefix> [n_boot] [label]
#
#   prs_scores, covar : comma-separated predictor column names
#   out_prefix        : writes <out_prefix>.csv and <out_prefix>.tif
#   n_boot            : bootstrap replicates (default 500)
#   label             : optional plot title
# =============================================================================

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr)
  library(rms); library(pROC); library(ggplot2)
})

# -----------------------------------------------------------------------------
# Arguments
# -----------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
  stop("Usage: Rscript 06_nri.R <input_file> <prs_scores> <covar> <out_prefix> [n_boot] [label]")
}
input_file <- args[1]
prs_col    <- strsplit(args[2], ",")[[1]]
covar_col  <- strsplit(args[3], ",")[[1]]
out_prefix <- args[4]
n_boot     <- if (length(args) >= 5) as.integer(args[5]) else 500
plot_label <- if (length(args) >= 6) args[6] else ""

alphas   <- seq(0.05, 0.40, by = 0.025)
MIN_EVENTS <- 10
model_formula <- as.formula(
  paste("Y_test_label ~", paste(c(prs_col, covar_col), collapse = " + "))
)

col_total <- "#E64B35"; col_cases <- "#0D6EFD"; col_controls <- "#2CA02C"

# -----------------------------------------------------------------------------
# LR-SP symmetric thresholds matched to MCCP coverage
# -----------------------------------------------------------------------------
lrsp_thresholds <- function(q, coverage) {
  q_frac <- max(min(coverage / 2, 0.49), 0)
  list(thr_low  = quantile(q, q_frac,     type = 8, na.rm = TRUE),
       thr_high = quantile(q, 1 - q_frac, type = 8, na.rm = TRUE))
}

# -----------------------------------------------------------------------------
# Refit a logistic model on a selected subset and classify at the optimal
# ROC threshold. Same routine for both arms -> symmetric decisions.
# Returns a vector of 0/1 decisions (NA outside the subset or if unreliable).
# -----------------------------------------------------------------------------
decision_refit <- function(y, X_df, selected) {
  dec <- rep(NA_integer_, length(y))
  if (sum(y[selected] == 1) < MIN_EVENTS || sum(y[selected] == 0) < MIN_EVENTS) return(dec)

  df_fit <- X_df[selected, , drop = FALSE]
  df_fit$Y_test_label <- y[selected]

  mod <- tryCatch(rms::lrm(model_formula, x = TRUE, y = TRUE, data = df_fit),
                  error = function(e) NULL)
  if (is.null(mod)) return(dec)

  y_fitted <- predict(mod, type = "fitted")
  roc_obj  <- tryCatch(pROC::roc(df_fit$Y_test_label, y_fitted, quiet = TRUE),
                       error = function(e) NULL)
  if (is.null(roc_obj)) return(dec)
  if (as.numeric(pROC::auc(roc_obj)) >= 0.999) return(dec)  # perfect separation

  best_thr <- tryCatch(
    pROC::coords(roc_obj, "best", best.method = "youden",
                 ret = "threshold")[1, 1],
    error = function(e) median(y_fitted)
  )
  dec[selected] <- ifelse(y_fitted >= best_thr, 1L, 0L)
  dec
}

# -----------------------------------------------------------------------------
# NRI from two sets of binary decisions (relative to the true labels)
# -----------------------------------------------------------------------------
nri_from_decisions <- function(y, dec_mccp, dec_lrsp) {
  keep <- !is.na(dec_mccp) & !is.na(dec_lrsp)
  yk <- y[keep]; a <- dec_mccp[keep]; b <- dec_lrsp[keep]
  ev <- yk == 1; nev <- yk == 0
  n_ev <- sum(ev); n_nev <- sum(nev)
  if (n_ev == 0 || n_nev == 0) return(c(events = NA, nonevents = NA, total = NA))

  up_ev   <- sum(ev  & b == 0 & a == 1) / n_ev
  down_ev <- sum(ev  & b == 1 & a == 0) / n_ev
  up_nev   <- sum(nev & b == 0 & a == 1) / n_nev
  down_nev <- sum(nev & b == 1 & a == 0) / n_nev

  nri_ev  <- up_ev - down_ev
  nri_nev <- down_nev - up_nev
  c(events = nri_ev, nonevents = nri_nev, total = nri_ev + nri_nev)
}

# -----------------------------------------------------------------------------
# Load
# -----------------------------------------------------------------------------
df <- read_tsv(input_file, show_col_types = FALSE)
required <- c("Y_test_label", "p0", "p1", "y_test_prob", prs_col, covar_col)
missing  <- setdiff(required, names(df))
if (length(missing) > 0) stop("Missing columns: ", paste(missing, collapse = ", "))

y    <- as.integer(df$Y_test_label)
p0   <- df$p0; p1 <- df$p1; q <- df$y_test_prob
X_df <- df[, c(prs_col, covar_col)]

# -----------------------------------------------------------------------------
# Compute NRI at each alpha (point estimate + bootstrap CI)
# -----------------------------------------------------------------------------
rows <- list()
for (a in alphas) {
  singleton <- (p1 > a & p0 <= a) | (p0 > a & p1 <= a)
  coverage  <- mean(singleton)
  thr <- lrsp_thresholds(q, coverage)
  lrsp_sel <- (q >= thr$thr_high) | (q <= thr$thr_low)

  dec_mccp <- decision_refit(y, X_df, singleton)
  dec_lrsp <- decision_refit(y, X_df, lrsp_sel)

  point <- nri_from_decisions(y, dec_mccp, dec_lrsp)

  boot <- replicate(n_boot, {
    idx <- sample(seq_along(y), replace = TRUE)
    nri_from_decisions(y[idx], dec_mccp[idx], dec_lrsp[idx])
  })
  ci <- apply(boot, 1, function(x) quantile(x, c(0.025, 0.975), na.rm = TRUE))
  pv <- apply(boot, 1, function(x) min(1, 2 * min(mean(x <= 0, na.rm = TRUE),
                                                  mean(x >= 0, na.rm = TRUE))))

  rows[[as.character(a)]] <- tibble(
    alpha = a, coverage_pct = round(coverage * 100, 1),
    NRI_events    = point["events"],    p_events    = pv[1],
    NRI_events_lo = ci[1, 1],           NRI_events_hi = ci[2, 1],
    NRI_nonevents = point["nonevents"], p_nonevents = pv[2],
    NRI_nonevents_lo = ci[1, 2],        NRI_nonevents_hi = ci[2, 2],
    NRI_total     = point["total"],     p_total     = pv[3],
    NRI_total_lo  = ci[1, 3],           NRI_total_hi  = ci[2, 3]
  )
}

results <- bind_rows(rows) %>% filter(!is.na(NRI_total))
write_csv(results, paste0(out_prefix, ".csv"))

# -----------------------------------------------------------------------------
# Figure: NRI (total / cases / controls) vs coverage.
# Filled points = p < 0.05, open points = p >= 0.05.
# -----------------------------------------------------------------------------
plot_df <- results %>%
  pivot_longer(
    c(NRI_total, NRI_events, NRI_nonevents),
    names_to = "Metric", values_to = "Value"
  ) %>%
  mutate(
    pval = case_when(
      Metric == "NRI_total"     ~ p_total,
      Metric == "NRI_events"    ~ p_events,
      Metric == "NRI_nonevents" ~ p_nonevents
    ),
    signif = pval < 0.05,
    Metric = recode(Metric, NRI_total = "Total",
                    NRI_events = "Cases", NRI_nonevents = "Controls"),
    Metric = factor(Metric, levels = c("Total", "Cases", "Controls"))
  )

p <- ggplot(plot_df, aes(x = coverage_pct, y = Value, color = Metric, group = Metric)) +
  geom_hline(yintercept = 0, color = "grey50", linewidth = 0.3) +
  geom_line(linewidth = 0.5) +
  geom_point(aes(shape = signif), size = 1.8, stroke = 0.6) +
  scale_color_manual(values = c(Total = col_total, Cases = col_cases,
                                Controls = col_controls), name = NULL) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21), name = "Significance",
                     labels = c(`TRUE` = "p < 0.05", `FALSE` = "p \u2265 0.05")) +
  labs(x = "Sample coverage (%)", y = "NRI", title = plot_label) +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(),
        legend.position = "bottom",
        plot.title = element_text(face = "bold", hjust = 0.5))

ggsave(paste0(out_prefix, ".tif"), p, width = 6, height = 5,
       units = "in", dpi = 300, compression = "lzw", bg = "white")

cat("Results written to:", paste0(out_prefix, ".csv"), "\n")
cat("Figure written to:  ", paste0(out_prefix, ".tif"), "\n")
