# =============================================================================
# 07_downsampling.R
#
# Stratified downsampling of a source cohort to the size of a reference cohort,
# preserving the joint distribution of outcome and sex. For each outcome x sex
# stratum, the number of individuals kept from the source equals the count in
# the reference cohort (capped at the source stratum size).
#
# Outputs the downsampled cohort, a covariate-balance table (KS tests for
# continuous covariates, Fisher tests for binary ones, comparing source vs
# downsampled), and a density figure of the continuous covariates.
#
# -----------------------------------------------------------------------------
# Usage:
#   Rscript 07_downsampling.R <source_file> <reference_file> <outcome_col> <out_prefix> [seed]
#
#   source_file    : cohort to downsample (CSV, contains outcome_col, sex, covariates)
#   reference_file : cohort whose stratum sizes are the target (e.g. the AFR cohort)
#   outcome_col    : name of the binary outcome column
#   out_prefix     : writes <out_prefix>_downsampled.csv, _balance.csv, _density.tif
#   seed           : optional RNG seed (default 20260613)
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(ggplot2)
})

# -----------------------------------------------------------------------------
# Arguments
# -----------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
  stop("Usage: Rscript 07_downsampling.R <source_file> <reference_file> <outcome_col> <out_prefix> [seed]")
}
source_file <- args[1]
ref_file    <- args[2]
outcome_col <- args[3]
out_prefix  <- args[4]
seed        <- if (length(args) >= 5) as.integer(args[5]) else 20260613
set.seed(seed)

continuous_vars <- c("age_diag", "diab_year", "PC1", "PC2", "PC3", "PC4")
var_labels <- c(age_diag = "Diagnosis age", diab_year = "Diabetes duration",
                PC1 = "PC1", PC2 = "PC2", PC3 = "PC3", PC4 = "PC4")

# -----------------------------------------------------------------------------
# Stratified downsampling (outcome x sex)
# -----------------------------------------------------------------------------
source_df <- read_tsv(source_file, show_col_types = FALSE)
ref_df    <- read_tsv(ref_file,    show_col_types = FALSE)

target_counts <- ref_df %>%
  filter(!is.na(.data[[outcome_col]]), !is.na(sex)) %>%
  count(.data[[outcome_col]], sex, name = "n_target") %>%
  rename(outcome_value = .data[[outcome_col]])

sampled <- source_df %>%
  filter(!is.na(.data[[outcome_col]]), !is.na(sex)) %>%
  mutate(outcome_value = .data[[outcome_col]]) %>%
  group_by(outcome_value, sex) %>%
  group_modify(function(.x, .y) {
    n_target <- target_counts %>%
      filter(outcome_value == .y$outcome_value, sex == .y$sex) %>%
      pull(n_target)
    if (length(n_target) == 0) return(.x[0, ])
    slice_sample(.x, n = min(nrow(.x), n_target))
  }) %>%
  ungroup() %>%
  select(-outcome_value)

write_csv(sampled, paste0(out_prefix, "_downsampled.csv"))

cat("Source:", nrow(source_df), "| Reference:", nrow(ref_df),
    "| Downsampled:", nrow(sampled), "\n")

# -----------------------------------------------------------------------------
# Covariate balance: source vs downsampled
#   continuous -> Kolmogorov-Smirnov, binary -> Fisher
# -----------------------------------------------------------------------------
ks_safe <- function(x, y) {
  x <- x[!is.na(x)]; y <- y[!is.na(y)]
  if (length(x) < 2 || length(y) < 2) return(list(stat = NA_real_, p = NA_real_))
  out <- suppressWarnings(ks.test(x, y))
  list(stat = as.numeric(out$statistic), p = as.numeric(out$p.value))
}
fisher_safe <- function(x, y) {
  d <- tibble(group = c(rep("Source", length(x)), rep("Downsampled", length(y))),
              value = c(x, y)) %>% filter(!is.na(value))
  if (n_distinct(d$group) < 2 || n_distinct(d$value) < 2)
    return(list(p = NA_real_))
  list(p = as.numeric(fisher.test(table(d$group, d$value))$p.value))
}

rows <- list()
rows[[length(rows) + 1]] <- tibble(
  Variable = paste0(outcome_col, " (label)"), Type = "Binary", Test = "Fisher",
  Statistic = NA_real_, P = fisher_safe(source_df[[outcome_col]], sampled[[outcome_col]])$p
)
rows[[length(rows) + 1]] <- tibble(
  Variable = "Sex", Type = "Binary", Test = "Fisher",
  Statistic = NA_real_, P = fisher_safe(source_df$sex, sampled$sex)$p
)
for (v in continuous_vars) {
  if (!v %in% names(source_df)) next
  ks <- ks_safe(source_df[[v]], sampled[[v]])
  rows[[length(rows) + 1]] <- tibble(
    Variable = var_labels[[v]], Type = "Numeric", Test = "KS",
    Statistic = ks$stat, P = ks$p
  )
}
balance <- bind_rows(rows) %>%
  mutate(Statistic = round(Statistic, 3), P = signif(P, 3))
write_csv(balance, paste0(out_prefix, "_balance.csv"))

# -----------------------------------------------------------------------------
# Density figure: continuous covariates, source vs downsampled
# -----------------------------------------------------------------------------
present_vars <- continuous_vars[continuous_vars %in% names(source_df)]

d <- bind_rows(
  source_df %>% mutate(Dataset = "Source"),
  sampled   %>% mutate(Dataset = "Downsampled")
) %>%
  select(Dataset, all_of(present_vars)) %>%
  pivot_longer(all_of(present_vars), names_to = "Variable", values_to = "Value") %>%
  filter(!is.na(Value)) %>%
  mutate(Variable = factor(Variable, levels = present_vars,
                           labels = var_labels[present_vars]),
         Dataset = factor(Dataset, levels = c("Source", "Downsampled")))

p <- ggplot(d, aes(x = Value, color = Dataset, fill = Dataset)) +
  geom_density(alpha = 0.22, linewidth = 0.45) +
  facet_wrap(~ Variable, ncol = 3, scales = "free") +
  scale_color_manual(values = c("Source" = "#2C7FB8", "Downsampled" = "#B2182B"), name = NULL) +
  scale_fill_manual(values = c("Source" = "#9ECAE1", "Downsampled" = "#F4A6A6"), name = NULL) +
  labs(x = "Value", y = "Density") +
  theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_blank(),
        strip.text = element_text(face = "bold"),
        legend.position = "bottom")

ggsave(paste0(out_prefix, "_density.tif"), p, width = 7.5, height = 5,
       units = "in", dpi = 300, compression = "lzw", bg = "white")

cat("Downsampled cohort:", paste0(out_prefix, "_downsampled.csv"), "\n")
cat("Balance table:     ", paste0(out_prefix, "_balance.csv"), "\n")
cat("Density figure:    ", paste0(out_prefix, "_density.tif"), "\n")
