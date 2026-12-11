# =============================================================================
# Genomic selection toolkit in R
# -----------------------------------------------------------------------------
# Models : 1. GBLUP                      (additive genomic relationships)
#          2. RKHS                       (Gaussian kernel, captures non-additive similarity)
#          3. GBLUP + top marker (fixed) (major gene fitted as a fixed effect)
# Tests  : A. random 5-fold cross-validation, repeated 5 times
#          B. leave-one-subpopulation-out (predicting a new genetic group)
# Metrics: predictive ability  = cor(prediction, observed phenotype)
#          prediction accuracy = cor(prediction, true breeding value)  [simulation only]
# Data   : data/*.csv (SIMULATED, made by python/simulate_gs_data.py)
#
# Run from the project folder:   Rscript R/gs_analysis.R
# Packages: ggplot2
# =============================================================================

library(ggplot2)
dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)
theme_set(theme_bw(base_size = 12))

TRAITS <- c("grain_yield_t_ha", "anthracnose_score")
MODELS <- c("GBLUP", "RKHS", "GBLUP + top marker")

# -----------------------------------------------------------------------------
# 1. Data
# -----------------------------------------------------------------------------
geno  <- read.csv("data/genotypes.csv", check.names = FALSE)
pheno <- read.csv("data/phenotypes.csv")
tbv   <- read.csv("data/true_breeding_values.csv")
folds <- read.csv("data/cv_folds.csv")
X <- t(as.matrix(geno[, -(1:3)]))                     # lines in rows, SNPs in columns
stopifnot(identical(rownames(X), pheno$line), identical(pheno$line, folds$line))
n <- nrow(X)
cat("Panel:", n, "lines x", ncol(X), "SNPs\n")

# -----------------------------------------------------------------------------
# 2. Relationship kernels (built from markers only, so no phenotype leakage)
# -----------------------------------------------------------------------------
# GBLUP: VanRaden (2008) genomic relationship matrix
p <- colMeans(X) / 2
Z <- sweep(X, 2, 2 * p)
K_gblup <- tcrossprod(Z) / (2 * sum(p * (1 - p)))

# RKHS: Gaussian kernel K = exp(-d^2 / median(d^2)) on marker distances
D2 <- as.matrix(dist(Z))^2
K_rkhs <- exp(-D2 / median(D2[upper.tri(D2)]))

# -----------------------------------------------------------------------------
# 3. Model fitting: y = C*beta + g + e,  g ~ N(0, sigma2_g K)
# -----------------------------------------------------------------------------
# delta = sigma2_e / sigma2_g by REML, using the eigen-decomposition of K
reml_delta <- function(y, C, U, lambda) {
  yt <- crossprod(U, y); Ct <- crossprod(U, C)
  nk <- length(y) - ncol(C)
  loglik <- function(log_delta) {
    w   <- 1 / (lambda + exp(log_delta))
    CtW <- Ct * w
    A   <- crossprod(CtW, Ct)
    r   <- yt - Ct %*% solve(A, crossprod(CtW, yt))
    -0.5 * (nk * log(sum(w * r^2) / nk) - sum(log(w)) + as.numeric(determinant(A)$modulus))
  }
  grid <- seq(-5, 5, by = 0.05) * log(10)
  best <- grid[which.max(sapply(grid, loglik))]
  exp(optimize(loglik, best + c(-0.1, 0.1), maximum = TRUE)$maximum)
}

# Fit on the training lines, predict the test lines:
#   prediction = C_test * beta + K[test, train] (K[train, train] + delta I)^-1 (y_train - C_train * beta)
fit_predict <- function(y, C, K, train, test) {
  eig <- eigen(K[train, train], symmetric = TRUE)
  U <- eig$vectors; lambda <- pmax(eig$values, 0)
  Ctr <- C[train, , drop = FALSE]
  delta <- reml_delta(y[train], Ctr, U, lambda)
  w   <- 1 / (lambda + delta)
  UC  <- crossprod(U, Ctr); Uy <- crossprod(U, y[train])
  beta  <- solve(crossprod(UC * w, UC), crossprod(UC * w, Uy))
  alpha <- U %*% (w * crossprod(U, y[train] - Ctr %*% beta))
  list(pred = as.vector(C[test, , drop = FALSE] %*% beta + K[test, train, drop = FALSE] %*% alpha),
       h2 = 1 / (1 + delta))
}

# The SNP with the strongest single-marker association in the TRAINING lines
# (chosen inside each fold, so the test lines never influence the choice)
top_marker <- function(y, M) {
  Mc <- sweep(M, 2, colMeans(M)); yc <- y - mean(y)
  ss <- colSums(Mc^2)
  b  <- as.vector(crossprod(Mc, yc)) / ss
  which.max(b^2 * ss / ((sum(yc^2) - b^2 * ss) / (length(y) - 2)))
}

predict_model <- function(model, y, train, test) {
  one <- matrix(1, n, 1)
  switch(model,
    "GBLUP" = fit_predict(y, one, K_gblup, train, test),
    "RKHS"  = fit_predict(y, one, K_rkhs, train, test),
    "GBLUP + top marker" = {
      j <- top_marker(y[train], X[train, ])
      fit_predict(y, cbind(1, X[, j]), K_gblup, train, test)
    })
}

# -----------------------------------------------------------------------------
# 4A. Random cross-validation: 5 folds x 5 repetitions
# -----------------------------------------------------------------------------
cv <- list()
oof <- data.frame(line = pheno$line)                # out-of-fold predictions, repetition 1
for (rep in 1:5) for (k in 1:5) {
  test  <- which(folds[[paste0("rep", rep)]] == k)
  train <- setdiff(seq_len(n), test)
  for (trait in TRAITS) for (model in MODELS) {
    fit <- predict_model(model, pheno[[trait]], train, test)
    cv[[length(cv) + 1]] <- data.frame(
      trait = trait, model = model, rep = rep, fold = k,
      predictive_ability = cor(fit$pred, pheno[[trait]][test]),
      prediction_accuracy = cor(fit$pred, tbv[[paste0("tbv_", trait)]][test]))
    if (rep == 1 && model == "GBLUP") oof[test, trait] <- fit$pred
  }
}
cv <- do.call(rbind, cv)
write.csv(cv, "results/R_cv_by_fold.csv", row.names = FALSE)

# Average over the 5 folds within each repetition, then summarise over repetitions
rep_means <- aggregate(cbind(predictive_ability, prediction_accuracy) ~ trait + model + rep, cv, mean)
cv_summary <- do.call(data.frame, aggregate(cbind(predictive_ability, prediction_accuracy) ~ trait + model,
                                            rep_means, function(v) c(mean = mean(v), sd = sd(v))))
cv_summary[, -(1:2)] <- round(cv_summary[, -(1:2)], 3)
cat("\nRandom 5-fold CV (mean and SD over 5 repetitions):\n"); print(cv_summary, row.names = FALSE)
write.csv(cv_summary, "results/R_cv_summary.csv", row.names = FALSE)

# -----------------------------------------------------------------------------
# 4B. Leave-one-subpopulation-out
# -----------------------------------------------------------------------------
lopo <- list()
for (sp in sort(unique(pheno$subpopulation))) {
  test <- which(pheno$subpopulation == sp); train <- setdiff(seq_len(n), test)
  for (trait in TRAITS) for (model in MODELS) {
    fit <- predict_model(model, pheno[[trait]], train, test)
    lopo[[length(lopo) + 1]] <- data.frame(
      trait = trait, model = model, predicted_subpopulation = sp,
      predictive_ability = round(cor(fit$pred, pheno[[trait]][test]), 3),
      prediction_accuracy = round(cor(fit$pred, tbv[[paste0("tbv_", trait)]][test]), 3))
  }
}
lopo <- do.call(rbind, lopo)
cat("\nLeave-one-subpopulation-out:\n"); print(lopo, row.names = FALSE)
write.csv(lopo, "results/R_leave_one_subpop_out.csv", row.names = FALSE)

# Genomic heritability from GBLUP fitted to all lines
h2 <- sapply(TRAITS, function(t) predict_model("GBLUP", pheno[[t]], seq_len(n), 1)$h2)
cat("\nGenomic heritability (GBLUP, all lines):\n"); print(round(h2, 3))
write.csv(data.frame(trait = TRAITS, genomic_h2 = round(h2, 3)), "results/R_genomic_heritability.csv",
          row.names = FALSE)

# -----------------------------------------------------------------------------
# 5. Figures
# -----------------------------------------------------------------------------
cv$model <- factor(cv$model, MODELS)
g <- ggplot(rep_means, aes(factor(model, MODELS), predictive_ability, fill = model)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA) + geom_jitter(width = 0.1, size = 1.5) +
  facet_wrap(~trait) + guides(fill = "none") +
  labs(x = NULL, y = "Predictive ability, r(prediction, phenotype)",
       title = "Random 5-fold cross-validation (5 repetitions)") +
  theme(axis.text.x = element_text(angle = 20, hjust = 1))
ggsave("figures/R_cv_accuracy.png", g, width = 9, height = 4.8, dpi = 150)

both <- rbind(data.frame(scenario = "Random 5-fold CV",
                         aggregate(predictive_ability ~ trait + model, rep_means, mean)),
              data.frame(scenario = "Leave one subpopulation out",
                         aggregate(predictive_ability ~ trait + model, lopo, mean)))
g <- ggplot(both, aes(factor(model, MODELS), predictive_ability, fill = scenario)) +
  geom_col(position = position_dodge(0.8), width = 0.7) + facet_wrap(~trait) +
  scale_fill_manual(values = c("#D6604D", "#4393C3")) +
  labs(x = NULL, y = "Mean predictive ability", fill = NULL,
       title = "Predicting new lines vs a new subpopulation") +
  theme(axis.text.x = element_text(angle = 20, hjust = 1), legend.position = "bottom")
ggsave("figures/R_cv_vs_new_subpopulation.png", g, width = 9, height = 5, dpi = 150)

oof_long <- do.call(rbind, lapply(TRAITS, function(t) data.frame(
  trait = t, predicted = oof[[t]], observed = pheno[[t]], subpopulation = pheno$subpopulation)))
g <- ggplot(oof_long, aes(predicted, observed, colour = subpopulation)) +
  geom_point(alpha = 0.7) + facet_wrap(~trait, scales = "free") +
  labs(x = "GBLUP prediction (line not in the training set)", y = "Observed phenotype",
       colour = NULL, title = "Out-of-fold GBLUP predictions (repetition 1)")
ggsave("figures/R_predicted_vs_observed.png", g, width = 9, height = 4.5, dpi = 150)

cat("\nDone. Tables are in results/ and figures are in figures/.\n")
