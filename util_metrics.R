# =============================================================================
# MA685 Project 2 - util_metrics.R
# Classification metrics, class weights, and cluster-vs-label agreement.
#
# Use:  source('util_metrics.R')
# Report: Section 3 (class weights), 4.5 / 5.2 (comparison tables),
#         6.3 (clusters vs. stage)
# Requirements: 3b (accuracy + confusion matrix for every classifier),
#               4c (purity or Rand index, presented in LaTeX)
# =============================================================================


# HANDOFF M6: myconfusion
# What:    confusion table (rows = Predicted, columns = Actual, as in Project 1) with
#          every class level present, accuracy, per-class sensitivity (recall),
#          and balanced accuracy = mean of the sensitivities.
#          A class with no test patients gets sensitivity NA and is left out of the
#          balanced accuracy (same as Project 1's eval_multi / tune_decay)
# When:    every classifier on held-out data. Balanced accuracy matters because
#          only 12 patients are Stage 1 and Project 1 never predicted it
# Returns: list(table, acc, sens (named by class), bacc)
myconfusion = function(pred, truth, lv = NULL){
  pred = as.character(pred); truth = as.character(truth)
  if (is.null(lv)) lv = levels(factor(truth))
  if (!all(pred %in% lv)) stop('predictions contain labels not in lv: ',
                               paste(setdiff(unique(pred), lv), collapse = ', '))
  tab = table(Predicted = factor(pred, levels = lv), Actual = factor(truth, levels = lv))
  nk = colSums(tab)
  sens = ifelse(nk > 0, diag(tab)/nk, NA)
  names(sens) = lv
  return(list(table = tab, acc = mean(pred == truth), sens = sens,
              bacc = mean(sens, na.rm = TRUE)))
}

# Function: myscores
# What:    one-row summary of myconfusion: c(acc, bacc, sens_<class>, ...)
# When:    inside the seed loops (mytune_seeds, myeval_seeds)
# Returns: named vector
myscores = function(pred, truth, lv){
  cm = myconfusion(pred, truth, lv)
  return(c(acc = cm$acc, bacc = cm$bacc, setNames(cm$sens, paste0('sens_', lv))))
}


# HANDOFF M7: myclassweights
# What:    class weights w_k = ( n / (K * n_k) )^alpha from the labels given
#          alpha = 0  -> every weight 1 (unweighted)
#          alpha = 1  -> full inverse-frequency weights (each class carries equal total weight)
#          alpha = 0.5 -> in between (square root)
#          A class with no members gets weight 1 (it has no votes to scale anyway)
# When:    ALWAYS from the TRAINING labels of the current split (team decision), then
#          passed to knn_weighted, svm(class.weights =), randomForest(classwt =), rpart weights.
#          alpha is a tuned parameter (team decision: grid alpha in {0, 0.5, 1})
# Returns: named vector of weights, one per class level
myclassweights = function(y, alpha = 1){
  y = factor(y)
  nk = table(y); n = sum(nk); K = length(nk)
  w = ifelse(nk > 0, (n/(K*pmax(nk, 1)))^alpha, 1)
  return(setNames(as.numeric(w), names(nk)))
}


# HANDOFF M7 / C4: knn_weighted
# What:    k-NN with a class-weighted vote: score_k = w_k * (number of the k nearest
#          training points in class k), prediction = class with the largest score.
#          Euclidean distance, as knn_classify. w = NULL gives every class weight 1,
#          and then ties = 'first' reproduces knn_classify exactly.
#          ties = 'first'   -> the tied class that comes first in levels(Ytr) (knn_classify's rule)
#          ties = 'nearest' -> the tied class whose closest neighbor is nearest to the point
#          Scores within a relative 1e-9 of the maximum count as tied, so ties created by
#          floating-point rounding of the weights are treated as the ties they are
# When:    Section 4.2; called through fp_knn in classifiers.R
# Returns: predicted class for each row of Zte
knn_weighted = function(Ztr, Ytr, Zte, k, w = NULL, ties = 'nearest'){
  Ztr = as.matrix(Ztr); Zte = as.matrix(Zte)
  Ytr = factor(Ytr); lv = levels(Ytr)
  w = if (is.null(w)) setNames(rep(1, length(lv)), lv) else w[lv]
  apply(Zte, 1, function(z){
    d = sqrt(colSums((t(Ztr) - z)^2))
    nn = order(d)[1:k]
    score = w * as.vector(table(factor(Ytr[nn], levels = lv)))
    top = which(score >= max(score)*(1 - 1e-9))
    if (length(top) == 1 || ties == 'first') return(lv[top[1]])
    # this will pick, among the tied classes, the one that appears first in distance order
    lv[top][which.min(match(lv[top], as.character(Ytr[nn])))]
  })
}


# HANDOFF M3: mypurity
# What:    (1/n) * sum over clusters of the largest class count in that cluster
# When:    Section 6.3, k-means / agglomerative / DIANA labels vs. Stage
# Returns: number in [0, 1]
# TODO


# HANDOFF M3: myrand
# What:    Rand index = (pairs placed together in both + apart in both) / choose(n, 2)
# When:    Section 6.3, same comparisons as mypurity (not affected by cluster relabelling)
# Returns: number in [0, 1]
# TODO
