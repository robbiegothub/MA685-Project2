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
# What:    w_k = n / (K * n_k), so each class carries equal total weight
# When:    imbalance option for weighted kNN, randomForest(classwt =),
#          svm(class.weights =)
# Returns: named vector of weights, one per class
# TODO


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
