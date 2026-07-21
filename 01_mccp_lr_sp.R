# =============================================================================
# Mondrian Cross-Conformal Prediction (MCCP) and Logistic Regression (LR-SP)
# for multiPRS-based prediction of cardiovascular and renal complications
# in type 2 diabetes across ancestries.
#
# Usage:
#   Rscript 01_mccp_lr_sp.R <workdir> <train_file> <test_file> <y_col> <out_file>
#
#   workdir     : working directory
#   train_file  : tab/space-delimited training set (must contain an 'id' column,
#                 PRS1..PRS10, the covariates, and the outcome column)
#   test_file   : test set with the same columns as the training set
#   y_col       : name of the binary outcome column (0 = control, 1 = case)
#   out_file    : path of the per-individual output table
# =============================================================================

args_cmd <- commandArgs(trailingOnly = TRUE)
wdir    <- args_cmd[1]
tr_file <- args_cmd[2]
te_file <- args_cmd[3]
y_col   <- args_cmd[4]
ofile   <- args_cmd[5]

# Predictors: 10 weighted polygenic risk scores + covariates
prs_col   <- c("PRS1", "PRS2", "PRS3", "PRS4", "PRS5",
               "PRS6", "PRS7", "PRS8", "PRS9", "PRS10")
covar_col <- c("sex", "age_diag", "diab_year", "PC1", "PC2", "PC3", "PC4")

setwd(wdir)

library(foreach)
library(data.table)
library(glmnet)
library(caret)
library(pROC)
registerDoSEQ()

# -----------------------------------------------------------------------------
# Conformal p-values for one calibration fold.
# Fits an elastic-net logistic model on the proper-training subset, tunes the
# mixing parameter (alpha) by internal 5-fold CV, and returns the class-wise
# conformal p-values (p0 = control, p1 = case) for each test individual.
# -----------------------------------------------------------------------------
computePValues <- function(X_properTrain, y_properTrain,
                           X_calibration, y_calibration,
                           X_test, y_test) {

  a <- seq(0, 1, 0.05)  # elastic-net mixing parameter grid

  search <- foreach(i = a, .combine = rbind) %do% {
    cv <- cv.glmnet(X_properTrain, y_properTrain, family = "binomial",
                    nfold = 5, type.measure = "auc", parallel = FALSE, alpha = i)
    data.frame(cvm = cv$cvm[cv$lambda == cv$lambda.1se],
               lambda.1se = cv$lambda.1se, alpha = i)
  }

  best <- search[search$cvm == max(search$cvm), ]
  fit  <- glmnet(X_properTrain, y_properTrain, family = "binomial",
                 lambda = best$lambda.1se, alpha = best$alpha)

  cal_score  <- predict(fit, X_calibration, type = "link")
  test_score <- predict(fit, X_test,        type = "link")

  # Nonconformity scores on the calibration set, per class
  score_zero <-  cal_score[y_calibration == 0]
  score_one  <- -cal_score[y_calibration == 1]

  # Conformal p-values for each test individual
  p0 <- sapply(test_score, function(x) 1 - sum(score_zero <=  x) / (length(score_zero) + 1))
  p1 <- sapply(test_score, function(x) 1 - sum(score_one  <= -x) / (length(score_one)  + 1))

  list(p0 = p0, p1 = p1)
}

# -----------------------------------------------------------------------------
# Cross-conformal prediction: average the conformal p-values over 5 folds.
# -----------------------------------------------------------------------------
predictCCP <- function(X_train, y_train, X_test, y_test) {

  set.seed(2008)
  idx_inner <- createFolds(y_train, k = 5, list = FALSE, returnTrain = FALSE)

  for (i in 1:5) {
    X_properTrain <- data.matrix(X_train)[idx_inner != i, ]
    y_properTrain <- y_train[idx_inner != i]
    X_calibration <- data.matrix(X_train)[idx_inner == i, ]
    y_calibration <- y_train[idx_inner == i]

    pt <- computePValues(X_properTrain, y_properTrain,
                         X_calibration, y_calibration,
                         X_test, y_test)

    if (i == 1) {
      p0 <- pt$p0
      p1 <- pt$p1
    } else {
      p0 <- cbind(p0, pt$p0)
      p1 <- cbind(p1, pt$p1)
    }
  }

  list(p0 = apply(p0, 1, mean),
       p1 = apply(p1, 1, mean))
}

# -----------------------------------------------------------------------------
# LR-SP baseline, step 1 of 2: fit the elastic-net logistic model on the same
# predictors as MCCP (with class weights for imbalance) and return the
# out-of-sample predicted probabilities. The stratification step (selecting the
# top/bottom tails at coverage matched to MCCP) is applied later, in
# 02_performance.R -- hence "LR" here, "LR-SP" once stratification is applied.
# -----------------------------------------------------------------------------
predictLR <- function(X_train, y_train, X_test, y_test) {

  set.seed(2018)
  X_train <- as.matrix(X_train)
  X_test  <- as.matrix(X_test)

  # Class weights (upweight the minority class)
  weights <- rep(1, length(y_train))
  weights[y_train == 1] <- round(((2 * sum(y_train == 0)) / length(y_train)) *
                                   length(y_train) / (2 * sum(y_train == 1)))

  a <- seq(0, 1, 0.05)  # elastic-net mixing parameter grid
  search <- lapply(a, function(alpha) {
    cv <- cv.glmnet(X_train, y_train, family = "binomial",
                    alpha = alpha, nfolds = 5, weights = weights)
    list(alpha = alpha, lambda_min = cv$lambda.min, cvm_min = min(cv$cvm))
  })

  results_df <- data.frame(
    alpha      = sapply(search, function(x) x$alpha),
    lambda_min = sapply(search, function(x) x$lambda_min),
    cvm_min    = sapply(search, function(x) x$cvm_min)
  )

  best <- results_df[which.min(results_df$cvm_min), ]
  model <- glmnet(X_train, y_train, family = "binomial",
                  alpha = best$alpha, lambda = best$lambda_min, weights = weights)

  y_test_prob <- predict(model, newx = X_test, type = "response")
  colnames(y_test_prob) <- "logit_prob"
  y_test_prob
}

# =============================================================================
# Load data
# =============================================================================
set.seed(2008)

df_train <- fread(tr_file, header = TRUE, data.table = FALSE)
df_test  <- fread(te_file, header = TRUE, data.table = FALSE)

# Check required columns
required_columns <- c(prs_col, covar_col, y_col)
missing_columns  <- setdiff(required_columns, colnames(df_train))
if (length(missing_columns) > 0) {
  stop("Missing columns in training file: ", paste(missing_columns, collapse = ", "))
}

# Drop rows with missing values in the predictors or outcome
NA_tr <- !complete.cases(df_train[, required_columns])
NA_te <- !complete.cases(df_test[,  required_columns])

y_train <- df_train[!NA_tr, y_col]
X_train <- as.matrix(df_train[!NA_tr, c(prs_col, covar_col)])
y_test  <- df_test[!NA_te, y_col]
X_test  <- as.matrix(df_test[!NA_te, c(prs_col, covar_col)])
test_id <- df_test[!NA_te, "id"]

# Basic sanity checks
if (length(y_train) == 0) stop("Empty training outcome after removing missing values.")
if (length(y_test)  == 0) stop("Empty test outcome after removing missing values.")
if (!all(df_train[!NA_tr, "sex"] %in% c(0, 1))) stop("'sex' must be coded 0/1 in the training file.")
if (!all(df_test[!NA_te,  "sex"] %in% c(0, 1))) stop("'sex' must be coded 0/1 in the test file.")

cat("Training set:", nrow(X_train), "individuals |",
    "Test set:", nrow(X_test), "individuals\n")
cat("Outcome distribution (train):", paste(names(table(y_train)), table(y_train), sep = "="), "\n")
cat("Outcome distribution (test):",  paste(names(table(y_test)),  table(y_test),  sep = "="), "\n")

# =============================================================================
# Run MCCP and LR-SP
# =============================================================================
p           <- predictCCP(X_train, y_train, X_test, y_test)
y_test_prob <- predictLR(X_train, y_train, X_test, y_test)
if (is.matrix(y_test_prob)) y_test_prob <- y_test_prob[, 1]

# MCCP class assignment and confidence/credibility
y_pred <- ifelse(p$p1 > p$p0, 1, 0)
pred_conf <- 1 - apply(cbind(p$p0, p$p1), 1, min)  # confidence
pred_cred <-     apply(cbind(p$p0, p$p1), 1, max)  # credibility

# =============================================================================
# Write per-individual output
# =============================================================================
output <- data.frame(
  id           = test_id,
  Y_test_label = y_test,
  y_test_prob  = as.numeric(y_test_prob),  # LR-SP predicted probability
  pred_cred    = as.numeric(pred_cred),    # MCCP credibility
  pred_conf    = as.numeric(pred_conf),    # MCCP confidence
  p0           = as.numeric(p$p0),         # conformal p-value, control class
  p1           = as.numeric(p$p1)          # conformal p-value, case class
)
output <- cbind(output, X_test)

write.table(output, ofile, append = FALSE, quote = FALSE,
            sep = "\t", row.names = FALSE)
cat("Output written to:", ofile, "\n")
