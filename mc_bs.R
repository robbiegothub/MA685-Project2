# =============================================================================
# MA685 Project 2 - mc_bs.R
# Monte-Carlo simulation and bootstrapping.
#
# Use:  source('mc_bs.R')   (needs myboot from 685_MASTER_Doc.R, util_metrics.R)
# Report: Section 6.3 (Monte Carlo), Section 4.5 (bootstrap)
# Requirement: at least one bootstrap AND at least one Monte-Carlo simulation
# =============================================================================


# HANDOFF M4: myindex_mc
# What:    null distribution of a cluster-agreement index (mypurity or myrand) by
#          shuffling the stage labels nmc times: indexfun(cl, sample(y))
# When:    Section 6.3 - is the observed purity / Rand larger than chance?
# Returns: list(null, crit (1 - alpha quantile), pval); plot with hist() + abline(v = observed)
# TODO


# HANDOFF M9: bootstrap of the accuracy gap
# What:    statfun for myboot on a data frame of TEST rows with columns
#          truth, pred_new, pred_old:
#            function(d) mean(d$pred_new == d$truth) - mean(d$pred_old == d$truth)
# When:    Section 4.5 - CI for best Project 2 model minus Project 1 model.
#          Both models must be scored on the SAME test rows (refit the P1 model)
# Returns: number (myboot returns the CI and bootstrap draws)
# TODO
