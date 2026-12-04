# =============================================================================
# MA685 Project 2 - hyper_param.R
# Hyper-parameter tuning aggregated over many random partitions (seeds).
# Generalizes Project 1's tune_seeds / eval_tau to any model and any grid.
#
# Use:  source('hyper_param.R')   (needs 685_MASTER_Doc.R and util_metrics.R)
# Report: Section 4.1 Tuning Methodology; used by every classifier in 4.2-4.4 and 5.1
# Requirement: 3a (hyper-parameters justified over more than one partition)
#
# Method (same as Project 1): 65/35 splits; tune on seeds 1-500, then evaluate
# the chosen value on fresh seeds 1001-1500 (avoids optimism of the best seed).
# =============================================================================


# HANDOFF M5: mytune_seeds
# What:    for each seed, split with mypartition(); for each grid value, call
#          fitpred(Xtr, ytr, Xte, param) and score its test predictions
#          (accuracy and balanced accuracy via myconfusion)
# When:    choosing k (kNN), cp (tree), mtry (RF), C / gamma (SVM), H / lambda (NN)
# Returns: list(scores (seeds x grid), mean, sd, best_per_seed, chosen, sd_chosen)
# TODO


# HANDOFF M5: myeval_seeds
# What:    refit at the chosen value on seeds 1001-1500 and report mean and SD of
#          accuracy, balanced accuracy and per-class sensitivity
# When:    the honest final number for each model in the Section 4.5 comparison table
# Returns: matrix with rows mean / sd
# TODO


# HANDOFF M5: mytuneplot
# What:    base-R plot of mean score +/- SD across the grid
# When:    one figure per tuned model (counts toward the 4 base-R graphics)
# Returns: nothing (draws a plot)
# TODO
