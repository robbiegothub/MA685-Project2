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
# What:    confusion table table(pred, truth) with fixed levels, accuracy,
#          per-class sensitivity, balanced accuracy (mean of the sensitivities)
# When:    every classifier on held-out data. Balanced accuracy matters because
#          only 12 patients are Stage 1 and Project 1 never predicted it
# Returns: list(table, acc, sens, bacc)
# TODO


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
