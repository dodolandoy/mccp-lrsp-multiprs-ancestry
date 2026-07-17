# =============================================================================
# 02_performance.R
#
# Discrimination of two selection rules applied to the SAME risk model:
#   - MCCP   : conformal singleton prediction sets
#   - LR-SP  : symmetric tails of the predicted-probability distribution
#
# Reads the per-individual output of 01_mccp_lr_sp.R (id, Y_test_label,
# y_test_prob, p0, p1, predictors) and, at each nominal error level, computes
# AUROC, PPV, NPV, and recall with 95% confidence intervals.
#
# -----------------------------------------------------------------------------
# SYMMETRIC EVALUATION (following Sun et al.)
#
# Within each selected subset, a logistic model (lrm) is refitted and the
# metrics are computed from its fitted values. The SAME function
# evaluate_subset() is applied identically to the MCCP and LR-SP subsets, so
# the evaluation is symmetric by construction. Both arms are evaluated
# out-of-sample in the same way; neither arm is scored with the original
# probabilities while the other is refitted.
#
# EVALUABILITY
#
# A point is evaluated only if the selected subset contains at least
# MIN_EVENTS cases AND MIN_EVENTS controls (identical for both arms). This
# guards against subsets too small relative to the number of model parameters,
# where lrm can perfectly separate the data and return AUROC = 1; such points
# are treated as non-evaluable (NA).
#
# -----------------------------------------------------------------------------
# Usage:
#   Rscript 02_performance.R <wdir> <test_file> <prs_scores> <covar> <disease> [outdir]
#
#   prs_scores, covar : comma-separated column names
#   outdir            : optional; defaults to wdir.
# =============================================================================

library(pROC)
library(rms)

# -----------------------------------------------------------------------------
# Arguments
# -----------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5 || length(args) > 6) {
  stop("Usage: Rscript 02_performance.R <wdir> <test_file> <prs_scores> <covar> <disease> [outdir]")
}

wdir       <- args[1]
test_ifile <- args[2]
prs_scores <- strsplit(args[3], ",")[[1]]
covar      <- strsplit(args[4], ",")[[1]]
disease    <- args[5]
outdir     <- if (length(args) == 6) args[6] else wdir
outdir     <- normalizePath(outdir, mustWork = FALSE)

# -----------------------------------------------------------------------------
# Global parameters
# -----------------------------------------------------------------------------
gname      <- "MCCP"
SEED       <- 2008
MIN_EVENTS <- 10    # minimum cases AND controls, identical for both arms
X_END      <- 0.4   # upper bound of the nominal error grid
N_GRID     <- 100

# -----------------------------------------------------------------------------
# Load and check
# -----------------------------------------------------------------------------
setwd(wdir)
df <- read.table(test_ifile, header = TRUE, sep = "\t")

required <- c("p0", "p1", "y_test_prob", "Y_test_label", prs_scores, covar)
missing  <- required[!required %in% colnames(df)]
if (length(missing) > 0) stop("Missing columns: ", paste(missing, collapse = ", "))

# -----------------------------------------------------------------------------
# Coverage of the MCCP singleton region at a given nominal error level.
# Returns the proportion of individuals receiving a confident prediction.
# -----------------------------------------------------------------------------
coverage_at <- function(p0, p1, alpha) {
  singleton <- (p0 > alpha & p1 <= alpha) | (p1 > alpha & p0 <= alpha)
  sum(singleton) / length(p0)
}

# -----------------------------------------------------------------------------
# Refitted-model formula: Y_test_label ~ PRS1 + ... + covariates
# -----------------------------------------------------------------------------
model_formula <- as.formula(
  paste("Y_test_label ~", paste(c(prs_scores, covar), collapse = " + "))
)

# -----------------------------------------------------------------------------
# Evaluate one subset (refit lrm, following Sun et al.).
# Same function for both arms -> symmetric evaluation by construction.
# Returns NULL if the refit fails or if lrm perfectly separates the data
# (AUROC >= 0.999), which flags a subset too small for the model.
# -----------------------------------------------------------------------------
evaluate_subset <- function(df, idx) {
  set.seed(SEED)
  sub <- df[idx, , drop = FALSE]

  fit <- tryCatch(
    lrm(model_formula, data = sub, x = TRUE, y = TRUE),
    error   = function(e) NULL,
    warning = function(w) NULL
  )
  if (is.null(fit)) return(NULL)

  y_fitted <- tryCatch(as.numeric(predict(fit, type = "fitted")),
                       error = function(e) NULL)
  if (is.null(y_fitted)) return(NULL)

  r <- roc(sub$Y_test_label, y_fitted, quiet = TRUE, ci = TRUE)
  if (as.numeric(r$auc) >= 0.999) return(NULL)  # perfect separation -> unreliable

  ci_s <- ci.coords(r, x = "best",
                    ret = c("ppv", "npv", "sensitivity", "specificity"),
                    best.policy = "random", conf.level = 0.95)
  list(
    auc = as.numeric(r$auc), auc_lo = r$ci[1], auc_hi = r$ci[3],
    ppv = ci_s$ppv[2], ppv_lo = ci_s$ppv[1], ppv_hi = ci_s$ppv[3],
    npv = ci_s$npv[2], npv_lo = ci_s$npv[1], npv_hi = ci_s$npv[3],
    rec = ci_s$sensitivity[2], rec_lo = ci_s$sensitivity[1], rec_hi = ci_s$sensitivity[3]
  )
}

# -----------------------------------------------------------------------------
# Nominal error grid
# -----------------------------------------------------------------------------
set.seed(SEED)
x_start <- max(min(df$p0), min(df$p1)) * 1.05
ranges  <- seq(x_start, X_END, (X_END - x_start) / (N_GRID - 1))
len     <- length(ranges)

# Coverage at each nominal error level (shared by both arms for matching)
eff <- sapply(ranges, function(a) coverage_at(df$p0, df$p1, a))

cat("N =", nrow(df), "| cases =", sum(df$Y_test_label == 1),
    "| MIN_EVENTS =", MIN_EVENTS, "\n")

# -----------------------------------------------------------------------------
# Storage
# -----------------------------------------------------------------------------
init <- function() rep(NA, len)
mccp_auc <- init(); mccp_auc_lo <- init(); mccp_auc_hi <- init()
mccp_ppv <- init(); mccp_ppv_lo <- init(); mccp_ppv_hi <- init()
mccp_npv <- init(); mccp_npv_lo <- init(); mccp_npv_hi <- init()
mccp_rec <- init(); mccp_rec_lo <- init(); mccp_rec_hi <- init()
mccp_size <- init(); mccp_pct <- init(); mccp_cases <- init(); mccp_controls <- init()

cl_auc <- init(); cl_auc_lo <- init(); cl_auc_hi <- init()
cl_ppv <- init(); cl_ppv_lo <- init(); cl_ppv_hi <- init()
cl_npv <- init(); cl_npv_lo <- init(); cl_npv_hi <- init()
cl_rec <- init(); cl_rec_lo <- init(); cl_rec_hi <- init()
cl_size <- init(); cl_pct <- init(); cl_cases <- init(); cl_controls <- init()
cl_top_thr <- init(); cl_bot_thr <- init(); top_pct <- init(); bot_pct <- init()

# -----------------------------------------------------------------------------
# Arm 1: MCCP (singleton prediction sets)
# -----------------------------------------------------------------------------
for (i in 1:len) {
  err <- ranges[i]
  singleton <- (df$p0 > err & df$p1 <= err) | (df$p1 > err & df$p0 <= err)
  n_cas  <- sum(df$Y_test_label[singleton] == 1)
  n_ctrl <- sum(df$Y_test_label[singleton] == 0)

  if (eff[i] > 0 && n_cas >= MIN_EVENTS && n_ctrl >= MIN_EVENTS) {
    mccp_size[i]     <- sum(singleton)
    mccp_pct[i]      <- mccp_size[i] / nrow(df) * 100
    mccp_cases[i]    <- n_cas
    mccp_controls[i] <- n_ctrl

    m <- evaluate_subset(df, singleton)
    if (!is.null(m)) {
      mccp_auc[i] <- m$auc; mccp_auc_lo[i] <- m$auc_lo; mccp_auc_hi[i] <- m$auc_hi
      mccp_ppv[i] <- m$ppv; mccp_ppv_lo[i] <- m$ppv_lo; mccp_ppv_hi[i] <- m$ppv_hi
      mccp_npv[i] <- m$npv; mccp_npv_lo[i] <- m$npv_lo; mccp_npv_hi[i] <- m$npv_hi
      mccp_rec[i] <- m$rec; mccp_rec_lo[i] <- m$rec_lo; mccp_rec_hi[i] <- m$rec_hi
    }
  }
}

# -----------------------------------------------------------------------------
# Arm 2: LR-SP (symmetric tails of y_test_prob).
# At index i, quantiles eff[i]/2 on each side -> LR-SP coverage matches MCCP
# coverage by construction.
# -----------------------------------------------------------------------------
for (i in 1:len) {
  if (is.na(eff[i]) || eff[i] <= 0) next

  thr_top <- quantile(df$y_test_prob, 1 - eff[i] / 2)
  thr_bot <- quantile(df$y_test_prob,     eff[i] / 2)
  sel <- (df$y_test_prob >= thr_top) | (df$y_test_prob < thr_bot)

  n_cas  <- sum(df$Y_test_label[sel] == 1)
  n_ctrl <- sum(df$Y_test_label[sel] == 0)

  if (n_cas >= MIN_EVENTS && n_ctrl >= MIN_EVENTS) {
    cl_size[i]     <- sum(sel)
    cl_pct[i]      <- cl_size[i] / nrow(df) * 100
    cl_cases[i]    <- n_cas
    cl_controls[i] <- n_ctrl
    cl_top_thr[i]  <- thr_top
    cl_bot_thr[i]  <- thr_bot
    top_pct[i]     <- sum(df$y_test_prob >= thr_top) / nrow(df) * 100
    bot_pct[i]     <- sum(df$y_test_prob <  thr_bot) / nrow(df) * 100

    m <- evaluate_subset(df, sel)
    if (!is.null(m)) {
      cl_auc[i] <- m$auc; cl_auc_lo[i] <- m$auc_lo; cl_auc_hi[i] <- m$auc_hi
      cl_ppv[i] <- m$ppv; cl_ppv_lo[i] <- m$ppv_lo; cl_ppv_hi[i] <- m$ppv_hi
      cl_npv[i] <- m$npv; cl_npv_lo[i] <- m$npv_lo; cl_npv_hi[i] <- m$npv_hi
      cl_rec[i] <- m$rec; cl_rec_lo[i] <- m$rec_lo; cl_rec_hi[i] <- m$rec_hi
    }
  }
}

# -----------------------------------------------------------------------------
# Assemble output blocks.
# Column naming kept for compatibility with downstream table scripts:
#   alpha = empirical coverage (eff); col = nominal error level (ranges)
# -----------------------------------------------------------------------------
make_block <- function(value, lo, hi, method) {
  if (method == gname) {
    data.frame(
      alpha = eff, value = value, value_lower = lo, value_upper = hi,
      g = gname, col = ranges, disease = disease,
      subset_size = mccp_size, subset_percentage = mccp_pct,
      cases = mccp_cases, controls = mccp_controls,
      top_threshold = NA, bottom_threshold = NA,
      top_percentage = NA, bottom_percentage = NA
    )
  } else {
    data.frame(
      alpha = eff, value = value, value_lower = lo, value_upper = hi,
      g = "Classic", col = NA, disease = disease,
      subset_size = cl_size, subset_percentage = cl_pct,
      cases = cl_cases, controls = cl_controls,
      top_threshold = cl_top_thr, bottom_threshold = cl_bot_thr,
      top_percentage = top_pct, bottom_percentage = bot_pct
    )
  }
}

AUCs <- rbind(make_block(mccp_auc, mccp_auc_lo, mccp_auc_hi, gname),
              make_block(cl_auc, cl_auc_lo, cl_auc_hi, "Classic"))
PPVs <- rbind(make_block(mccp_ppv, mccp_ppv_lo, mccp_ppv_hi, gname),
              make_block(cl_ppv, cl_ppv_lo, cl_ppv_hi, "Classic"))
NPVs <- rbind(make_block(mccp_npv, mccp_npv_lo, mccp_npv_hi, gname),
              make_block(cl_npv, cl_npv_lo, cl_npv_hi, "Classic"))
Recalls <- rbind(make_block(mccp_rec, mccp_rec_lo, mccp_rec_hi, gname),
                 make_block(cl_rec, cl_rec_lo, cl_rec_hi, "Classic"))

# -----------------------------------------------------------------------------
# Write
# -----------------------------------------------------------------------------
te_base  <- tools::file_path_sans_ext(basename(test_ifile))
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
out_base <- file.path(outdir, te_base)

write.csv(AUCs,    paste0(out_base, "_AUCs.csv"),    row.names = FALSE)
write.csv(PPVs,    paste0(out_base, "_PPVs.csv"),    row.names = FALSE)
write.csv(NPVs,    paste0(out_base, "_NPVs.csv"),    row.names = FALSE)
write.csv(Recalls, paste0(out_base, "_Recalls.csv"), row.names = FALSE)

cat("Results written with prefix:", out_base, "\n")
