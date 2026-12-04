# =============================================================================
# MA685 Project 2 - p1_baseline.R
# Project 1 models, brought over so Project 2 can be compared with them on the
# SAME splits (seeds 1-500 to tune, 1001-1500 to evaluate).
#
# Use:  source('p1_baseline.R')   (needs nnet; data from data_prep.R)
# Report: Section 4.3 (LDA ranking vs. RF importance), 4.5 (comparison with the
#         Project 1 ridge and LDA models, bootstrap gap M9), 5.2 (Stage 4 sensitivity)
#
# Source: robbiegothub/MA685-Project1 (log_reg.R, hyper_param.R, multi_nom_main.R,
#         ma685_functions.R). Changes from Project 1:
#   - mysplit       -> mypartition (685_MASTER_Doc.R): checked to give the same
#                      training rows on all seeds 1-500 and 1001-1500
#   - noisy_boot    -> removed. Project 1's fit_pred called it when aug = TRUE, but it
#                      is not defined anywhere in the Project 1 repo, so the aug /
#                      h / bin arguments are dropped from fit_pred, eval_multi, tune_decay
#   - mylda         -> renamed mylda_p1. Project 2's mylda has the same name but a
#                      different signature and return value (no L, SSE, nj, propvar),
#                      which lda_fit needs
#   - lda_eval      -> its own set.seed + sample replaced by mypartition (same rows)
#   - log_reg.R     -> its top-level read.csv removed (data comes from data_prep.R)
#
# Checked (2026-12-04): eval_multi and lda_eval give identical results to the original
# Project 1 code. Baselines on seeds 1001-1500, ridge multinom on XSet3:
#   PUBLISHED Project 1 model (report Table 23) = decay = 10, tuned on accuracy:
#     acc 0.505 (sd 0.045), bacc 0.373, Stage 1 recall 0, Stage 4 recall 0.682
#     Project 1 tuned with tune_decay's default grid c(0, 10^seq(-3, 1, 0.5)), which
#     stops at 10 (the report text says 10^2.5). Searching up to 10^2.5 picks 31.62
#     instead (acc 0.505, bacc 0.372, Stage 4 recall 0.705). Project 2 compares with the
#     PUBLISHED decay = 10 row.
#   decay = 0.001 (tuned on balanced accuracy): acc 0.477, bacc 0.388
#   LDA on XSet3: acc 0.487-0.494, bacc 0.342-0.369 for 1-3 discriminants
#
# fp_ridge / fp_lda (end of file) wrap these models in the fitpred form, so
# myeval_seeds can score them on the same splits as the Project 2 classifiers and
# keep their per-seed predictions for the paired bootstrap (M9)
# =============================================================================

library(nnet)


# -----------------------------------------------------------------------------
# Project 1 predictor sets (built from data_prep.R's `clean`)
# -----------------------------------------------------------------------------

# p1_xsets
# What:    Project 1's three predictor sets. XSet3 is the same as X in data_prep.R
# Returns: list(XSet1, XSet2, XSet3)
p1_xsets = function(clean){
  list(
    XSet1 = model.matrix(~ Age + Sex + Spiders + Edema, data = clean)[, -1],
    XSet2 = model.matrix(~ Age + Sex + Spiders + Edema + Bilirubin + Albumin + Alk_Phos +
                           SGOT + Platelets + Cholesterol + Tryglicerides, data = clean)[, -1],
    XSet3 = model.matrix(~ Age + Sex + Spiders + Edema + Bilirubin + Albumin + Alk_Phos +
                           SGOT + Platelets + Cholesterol + Tryglicerides + Hepatomegaly + Copper,
                         data = clean)[, -1])
}


# -----------------------------------------------------------------------------
# Ridge (weight-decay) multinomial logistic regression - Project 1 log_reg.R
# -----------------------------------------------------------------------------

# log_reg_general
# What:    multinomial (or binomial) logistic fit with nnet::multinom; decay = ridge lambda
# Returns: list(bhats, model)
log_reg_general = function(Y, Xmatrix, decay = 0){
  M = multinom(Y ~ Xmatrix, decay = decay, trace = FALSE, maxit = 1000)
  bhat = coef(M)
  return(list(bhats = bhat, model = M))
}

# multinom_probs
# What:    softmax probabilities on new data from multinom coefficients (Lecture 12 slide 4),
#          first level as reference
# Returns: n x g probability matrix
multinom_probs = function(bhat, X){
  b = if (is.matrix(bhat)) bhat else matrix(bhat, nrow = 1)
  X = cbind(1, as.matrix(X))
  e = exp(cbind(0, X %*% t(b)))
  e/rowSums(e)
}


# -----------------------------------------------------------------------------
# Seed-aggregated tuning and evaluation - Project 1 hyper_param.R
# -----------------------------------------------------------------------------

# std_split
# What:    standardize train and test with the TRAINING mean / sd; a column that is
#          constant in the training split (rare dummy, e.g. EdemaY) gets sd 1
# Returns: list(tr, te)
std_split = function(X, sp){
  mu = colMeans(X[sp$itrain, ]); sdv = apply(X[sp$itrain, ], 2, sd)
  sdv[sdv == 0] = 1
  list(tr = scale(X[sp$itrain, ], mu, sdv), te = scale(X[sp$itest, ], mu, sdv))
}

# fit_pred
# What:    fit ridge multinom on one training split, return test-set probabilities
# Returns: ntest x g probability matrix
fit_pred = function(Y, X, sp, decay){
  Z = std_split(X, sp)
  multinom_probs(log_reg_general(Y[sp$itrain], Z$tr, decay = decay)$bhats, Z$te)
}

# eval_multi
# What:    evaluate ridge multinom at a fixed decay on seeds 1001-1500
# Returns: 2-row matrix (mean, sd) of acc, bacc, recall per class
eval_multi = function(Y, X, decay = 0, seeds = 1001:1500, ptrain = 0.65){
  Y = factor(Y); lv = levels(Y)
  res = sapply(seeds, function(s){
    sp = mypartition(length(Y), ptrain, seed = s)
    P = fit_pred(Y, X, sp, decay)
    yhat = lv[apply(P, 1, which.max)]; y = as.character(Y[sp$itest])
    rec = sapply(lv, function(k) mean(yhat[y == k] == k))
    c(acc = mean(yhat == y), bacc = mean(rec, na.rm = TRUE), rec)
  })
  rownames(res) = c('acc', 'bacc', paste0('recall_', lv))
  rbind(mean = rowMeans(res, na.rm = TRUE), sd = apply(res, 1, sd, na.rm = TRUE))
}

# tune_decay
# What:    mean accuracy and balanced accuracy over seeds 1-500 for each decay lambda,
#          with a two-panel base-R plot
# Returns: list(lam (best by bacc), lam_acc (best by acc), acc, bacc, lams)
tune_decay = function(Y, X, lams = c(0, 10^seq(-3, 1, 0.5)), seeds = 1:500, ptrain = 0.65,
                      plot = TRUE){
  Y = factor(Y); lv = levels(Y)
  res = sapply(seeds, function(s){
    sp = mypartition(length(Y), ptrain, seed = s)
    y = as.character(Y[sp$itest])
    sapply(lams, function(l){
      P = fit_pred(Y, X, sp, l)
      yhat = lv[apply(P, 1, which.max)]
      c(mean(yhat == y),
        mean(sapply(lv, function(k) mean(yhat[y == k] == k)), na.rm = TRUE))
    })
  }, simplify = 'array')   # 2 x length(lams) x length(seeds)
  acc = rowMeans(res[1, , , drop = FALSE], dims = 2)[1, ]
  bacc = rowMeans(res[2, , , drop = FALSE], dims = 2)[1, ]
  if (plot){
    op = par(mfrow = c(1, 2))
    plot(log10(lams + 1e-4), acc, type = 'b', pch = 16,
         xlab = 'log10(lambda)', ylab = 'Mean accuracy')
    plot(log10(lams + 1e-4), bacc, type = 'b', pch = 16,
         xlab = 'log10(lambda)', ylab = 'Mean balanced accuracy')
    par(op)
  }
  list(lam = lams[which.max(bacc)], lam_acc = lams[which.max(acc)],
       acc = acc, bacc = bacc, lams = lams)
}


# -----------------------------------------------------------------------------
# LDA - Project 1 ma685_functions.R (mylda) and multi_nom_main.R (lda_*)
# -----------------------------------------------------------------------------

# mylda_p1
# What:    Project 1 LDA: eigenpairs of S = SSE^-1 SSM; keeps SSE, nj and propvar,
#          which lda_fit needs (Project 2's mylda does not return them)
# Returns: list(values, propvar, L, Xlda, xbarc, nj, SSE, SSM, S)
mylda_p1 = function(X, Y, dr = NULL, plot = FALSE){
  X = as.data.frame(X); Y = factor(Y)
  g = nlevels(Y); d = ncol(X)
  Xs = split(X, Y)
  nj = sapply(Xs, nrow)
  xbarc = sapply(Xs, colMeans)
  Sj = lapply(Xs, function(df){
    M = as.matrix(df)
    Xc = sweep(M, 2, colMeans(M), '-')
    t(Xc) %*% Xc
  })
  SSE = Reduce('+', Sj)
  xbar = colMeans(X)
  D = sweep(xbarc, 1, xbar, '-')
  SSM = D %*% diag(nj) %*% t(D)
  S = solve(SSE) %*% SSM
  ES = eigen(S)
  lam = Re(ES$values); vec = Re(ES$vectors)
  nz = min(d, g - 1)
  if (is.null(dr)) dr = nz
  LL = vec[, 1:dr, drop = FALSE]
  rownames(LL) = colnames(X); colnames(LL) = paste0('LD', 1:dr)
  if (plot) plot(1:d, lam, type = 'b', pch = 16, xlab = 'Eigenvalue Rank',
                 ylab = 'Eigenvalues', main = 'Eigenvalue(S) Scree Plot')
  return(list(values = lam, propvar = lam[1:nz]/sum(lam[1:nz]), L = LL,
              Xlda = as.matrix(X) %*% LL, xbarc = xbarc, nj = nj,
              SSE = SSE, SSM = SSM, S = S))
}

# lda_fit
# What:    standardize, run mylda_p1, rescale discriminants to unit within-class variance,
#          store class centroids and priors
# Returns: mylda_p1 list plus cent, prior, mu, sdv
lda_fit = function(X, y, dr){
  X = as.matrix(X); y = droplevels(y)
  mu = colMeans(X); sdv = apply(X, 2, sd)
  Z = scale(X, center = mu, scale = sdv)
  fit = mylda_p1(Z, y, dr = dr, plot = FALSE)
  n = nrow(X); g = nlevels(y)
  s = sqrt(diag(t(fit$L) %*% fit$SSE %*% fit$L)/(n - g))
  fit$L = sweep(fit$L, 2, s, '/')
  fit$Xlda = Z %*% fit$L
  fit$cent = t(fit$xbarc) %*% fit$L
  fit$prior = fit$nj/n
  fit$mu = mu; fit$sdv = sdv
  fit
}

# lda_pred
# What:    nearest centroid in discriminant space, adjusted for class priors
# Returns: predicted class labels
lda_pred = function(fit, Xnew, use_prior = TRUE){
  Z = scale(as.matrix(Xnew), center = fit$mu, scale = fit$sdv)
  S = Z %*% fit$L
  d2 = sapply(1:nrow(fit$cent), function(k) rowSums(sweep(S, 2, fit$cent[k, ], '-')^2))
  if (use_prior) d2 = sweep(d2, 2, 2*log(fit$prior), '-')
  rownames(fit$cent)[max.col(-d2)]
}

# lda_eval
# What:    LDA accuracy, balanced accuracy and recall per class, averaged over seeds 1001-1500
# Returns: named vector (means)
lda_eval = function(X, y, dr, seeds = 1001:1500, use_prior = TRUE, ptrain = 0.65){
  X = as.matrix(X)
  out = t(sapply(seeds, function(s){
    sp = mypartition(nrow(X), ptrain, seed = s)
    fit = lda_fit(X[sp$itrain, ], y[sp$itrain], dr)
    yh = lda_pred(fit, X[sp$itest, ], use_prior); yt = y[sp$itest]
    rec = sapply(levels(y), function(k) mean(yh[yt == k] == k))
    c(acc = mean(yh == yt), bacc = mean(rec, na.rm = TRUE), rec)
  }))
  colMeans(out, na.rm = TRUE)
}

# lda_imp
# What:    predictor importance = |loading| weighted by each discriminant's share of the
#          separation; dummy columns summed by group (grp)
# When:    Section 4.3, compared with randomForest importance
# Returns: named vector, one value per predictor group
lda_imp = function(fit, grp){
  w = abs(fit$L) %*% fit$propvar[1:ncol(fit$L)]
  tapply(w[, 1], grp, sum)
}

# lda_groups
# What:    predictor groups for lda_imp (EdemaS and EdemaY count as one predictor, Edema)
# Returns: character vector, one entry per column of X
lda_groups = function(X) sub('^Edema[SY]$', 'Edema', colnames(X))


# -----------------------------------------------------------------------------
# Project 1 models in the fitpred(Xtr, ytr, Xte, p) form of hyper_param.R
# -----------------------------------------------------------------------------

# fp_ridge
# What:    Project 1's ridge multinom as a fitpred wrapper: fit on the training rows,
#          predict the stage with the largest probability. Xtr / Xte arrive standardized
#          with the training statistics (myeval_seeds), which is what fit_pred did itself
# Grid:    decay (ridge lambda). Published Project 1 values: 10 (accuracy), 0.001 (bal. acc.)
fp_ridge = function(Xtr, ytr, Xte, p){
  lv = levels(ytr)
  P = multinom_probs(log_reg_general(ytr, Xtr, decay = p$decay)$bhats, Xte)
  lv[apply(P, 1, which.max)]
}

# fp_lda
# What:    Project 1's LDA (nearest centroid in discriminant space, with priors) as a
#          fitpred wrapper
# Grid:    dr (number of discriminants, 1-3; Project 1 kept 2 by its 95% rule)
fp_lda = function(Xtr, ytr, Xte, p){
  lda_pred(lda_fit(Xtr, ytr, p$dr), Xte)
}
