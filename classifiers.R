# =============================================================================
# MA685 Project 2 - classifiers.R
# One fitpred() wrapper per classifier, in the form mytune_seeds / myeval_seeds expect:
#   fitpred(Xtr, ytr, Xte, p) -> predicted class labels for the rows of Xte
# Xtr / Xte arrive already standardized with the training statistics (mytune_seeds
# does it), and p is one row of the tuning grid as a named list.
#
# Use:  source('classifiers.R')   (needs util_metrics.R; rpart, randomForest, e1071)
# Report: Section 4.2-4.4 (Q1), Section 5.2 (best Q1 method refit on the binary label)
#
# Class weights (HANDOFF M7, team decisions 2026-12-04):
#   - weights come from the TRAINING labels of each split: myclassweights(ytr, alpha)
#   - alpha is tuned: grid alpha in c(0, 0.5, 1)  (0 = unweighted)
#   - random forest compares balance = 'none' / 'classwt' / 'sampsize' as a grid option
#
# Example:
#   tk = mytune_seeds(X, y_stage, fp_knn, expand.grid(k = seq(1, 25, 2), alpha = c(0, 0.5, 1)))
# =============================================================================

library(rpart)
library(randomForest)
library(e1071)

# Tie rule for the weighted k-NN vote ('first' = knn_classify's rule, 'nearest' =
# class of the closest tied neighbor). Team decision 2026-12-04: 'nearest', because
# 'first' always resolves ties toward the lowest stage, and unweighted (alpha = 0)
# votes are tied for 8-22% of test patients when k >= 3
knn_ties = 'nearest'

# Function: mypget
# What:    a grid value if the grid has it, otherwise a default
#          (so a grid can leave out parameters that keep their default)
mypget = function(p, name, default) if (!is.null(p[[name]])) p[[name]] else default


# -----------------------------------------------------------------------------
# 4.2 k-nearest neighbors
# -----------------------------------------------------------------------------

# fp_knn
# Grid:    k (neighbors), alpha (class-weight strength, default 0 = plain majority vote)
fp_knn = function(Xtr, ytr, Xte, p){
  w = myclassweights(ytr, mypget(p, 'alpha', 0))
  knn_weighted(Xtr, ytr, Xte, p$k, w = w, ties = knn_ties)
}


# -----------------------------------------------------------------------------
# 4.3 Decision tree and random forest
# -----------------------------------------------------------------------------

# fp_tree
# What:    rpart classification tree with the Gini split rule; class weights enter as
#          case weights (each patient weighted by its class weight)
# Grid:    cp (complexity parameter), alpha (default 0), maxdepth (default 30 = rpart's)
fp_tree = function(Xtr, ytr, Xte, p){
  w = myclassweights(ytr, mypget(p, 'alpha', 0))
  d = data.frame(Xtr, .y = ytr)
  fit = rpart(.y ~ ., data = d, method = 'class', weights = w[as.character(ytr)],
              parms = list(split = 'gini'),
              control = rpart.control(cp = p$cp, maxdepth = mypget(p, 'maxdepth', 30), xval = 0))
  as.character(predict(fit, data.frame(Xte), type = 'class'))
}

# fp_rf
# What:    randomForest with one of three ways to handle the class imbalance
#          balance = 'none'     plain random forest
#          balance = 'classwt'  class weights (alpha, default 1) in the Gini splits and votes
#          balance = 'sampsize' every tree's bootstrap sample is drawn stratified by class
#                               with the SAME number from each class (the smallest training
#                               class size, about 8 Stage 1 patients), so trees see a
#                               balanced sample
# Grid:    mtry, balance (default 'none'), alpha (only used by 'classwt'), ntree (default 500)
fp_rf = function(Xtr, ytr, Xte, p){
  as.character(predict(myrf_fit(Xtr, ytr, p), Xte))
}

# myrf_fit
# What:    the randomForest fit behind fp_rf, kept separate so the main script can refit
#          the chosen setting on all patients for the out-of-bag error plot and the
#          variable importance table (importance = TRUE adds the permutation measure)
# Returns: randomForest object
myrf_fit = function(Xtr, ytr, p, importance = FALSE){
  bal = mypget(p, 'balance', 'none'); ntree = mypget(p, 'ntree', 500)
  if (bal == 'classwt'){
    randomForest(Xtr, ytr, ntree = ntree, mtry = p$mtry, importance = importance,
                 classwt = myclassweights(ytr, mypget(p, 'alpha', 1)))
  } else if (bal == 'sampsize'){
    m = min(table(ytr)[table(ytr) > 0])
    randomForest(Xtr, ytr, ntree = ntree, mtry = p$mtry, importance = importance,
                 strata = ytr, sampsize = rep(m, nlevels(ytr)))
  } else {
    randomForest(Xtr, ytr, ntree = ntree, mtry = p$mtry, importance = importance)
  }
}


# -----------------------------------------------------------------------------
# 4.4 Soft-margin SVM
# -----------------------------------------------------------------------------

# fp_svm
# What:    one-versus-one SVM (what svm() does for K > 2 classes)
# Grid:    cost, kernel (default 'linear'), gamma (radial only, default 1/p as svm()),
#          alpha (class weights, default 0)
# Note:    scale = FALSE because the data are already standardized with the training split
fp_svm = function(Xtr, ytr, Xte, p){
  kern = mypget(p, 'kernel', 'linear')
  fit = svm(Xtr, ytr, kernel = kern, cost = p$cost, scale = FALSE,
            gamma = mypget(p, 'gamma', 1/ncol(Xtr)),
            class.weights = myclassweights(ytr, mypget(p, 'alpha', 0)))
  as.character(predict(fit, Xte))
}

# fp_svm_ovr
# What:    one-versus-rest SVM fit by hand: one binary SVM per class (class k vs. 'rest'),
#          each decision value oriented so it is positive for class k, prediction =
#          the class with the largest decision value. Works on matrices directly, so it
#          avoids the formula problem in the master file's mysvm_ovr (HANDOFF C2)
#          Class weights for each binary problem come from its own k-vs-rest labels
# Grid:    same as fp_svm
fp_svm_ovr = function(Xtr, ytr, Xte, p){
  kern = mypget(p, 'kernel', 'linear'); lv = levels(ytr)
  fk = sapply(lv, function(k){
    yb = factor(ifelse(ytr == k, k, 'rest'), levels = c(k, 'rest'))
    fit = svm(Xtr, yb, kernel = kern, cost = p$cost, scale = FALSE,
              gamma = mypget(p, 'gamma', 1/ncol(Xtr)),
              class.weights = myclassweights(yb, mypget(p, 'alpha', 0)))
    dv = attr(predict(fit, Xte, decision.values = TRUE), 'decision.values')
    # this will flip the sign when svm() put 'rest' first in the column name ('rest/k')
    as.vector(dv) * ifelse(sub('/.*', '', colnames(dv)) == k, 1, -1)
  })
  fk = matrix(fk, ncol = length(lv))
  lv[apply(fk, 1, which.max)]
}
