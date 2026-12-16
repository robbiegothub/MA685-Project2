# =============================================================================
# MA685 Project 2 - mc_bs.R
# Monte-Carlo simulation and bootstrapping.
#
# Use:  source('mc_bs.R')   (needs myboot from 685_MASTER_Doc.R, util_metrics.R)
# Report: Section 6.3 (Monte Carlo), Section 4.6 (bootstrap)
# Requirement: at least one bootstrap AND at least one Monte-Carlo simulation
# =============================================================================


# HANDOFF M4: myindex_mc
# What:    null distribution of a cluster-agreement index (mypurity or myrand) by
#          shuffling the stage labels nmc times: indexfun(cl, sample(y))
# When:    Section 8.3 - is the observed purity / Rand larger than chance?
# Returns: list(null, crit (1 - alpha quantile), pval); plot with hist() + abline(v = observed)
# AI-assisted: drafting the shuffle loop
myindex_mc = function(cl, y, indexfun = mypurity, nmc = 5000, alpha = 0.05, seed = 1234){
  set.seed(seed)
  obs = indexfun(cl, y)
  # this will break the link between cluster and stage but keep the cluster sizes
  # and the stage counts the same
  null = c()
  for (b in 1:nmc) null = c(null, indexfun(cl, sample(y)))
  # p-value counts the observed value as one of the draws (same as mygini_mc)
  return(list(obs = obs, null = null, crit = unname(quantile(null, 1 - alpha)),
              pval = (1 + sum(null >= obs))/(1 + nmc)))
}


# -----------------------------------------------------------------------------
# HANDOFF M9: paired bootstrap of the accuracy gap (Section 4.6)
# -----------------------------------------------------------------------------
# Both models are scored on the SAME evaluation splits (myeval_seeds with the same
# seeds keeps every split's test rows and predictions). A patient is in about 35% of
# the 500 test sets, so the pooled test rows are NOT independent: resampling them
# would give a far too narrow interval. The independent units are the 276 patients,
# so we summarize each patient by the share of their test appearances each model got
# right, and resample PATIENTS (rows of that table) with myboot. Pairs stay together,
# so the interval is for the gap itself.

# Function: mypatient_correct
# What:    for every patient: true stage, and the share of the evaluation splits
#          (among those where the patient was a test row) in which each model
#          predicted the right stage
# When:    input to myboot for the gap between a Project 2 model (ev_new) and the
#          Project 1 model (ev_old); both from myeval_seeds on the SAME seeds
# Returns: data frame (truth, c_new, c_old), one row per patient who was ever tested
mypatient_correct = function(ev_new, ev_old, y){
  y = factor(y); n = length(y)
  hits = matrix(0, n, 2); seen = numeric(n)
  stopifnot(identical(names(ev_new$preds), names(ev_old$preds)))
  for (s in names(ev_new$preds)){
    a = ev_new$preds[[s]]; b = ev_old$preds[[s]]
    stopifnot(identical(a$itest, b$itest))     # same test rows in both models
    truth = as.character(y[a$itest])
    hits[a$itest, 1] = hits[a$itest, 1] + (a$pred == truth)
    hits[a$itest, 2] = hits[a$itest, 2] + (b$pred == truth)
    seen[a$itest] = seen[a$itest] + 1
  }
  keep = seen > 0
  data.frame(truth = y, c_new = hits[, 1]/seen, c_old = hits[, 2]/seen)[keep, ]
}

# Functions: mygap_acc, mygap_bacc (statfuns for myboot)
# What:    accuracy gap = mean over patients of c_new - c_old;
#          balanced-accuracy gap = mean over stages of the per-stage mean, new minus old
#          (a stage missing from a resample is skipped, as in myconfusion)
# Returns: number
mygap_acc = function(d) mean(d$c_new) - mean(d$c_old)
mygap_bacc = function(d){
  mean(tapply(d$c_new, d$truth, mean), na.rm = TRUE) -
    mean(tapply(d$c_old, d$truth, mean), na.rm = TRUE)
}

# Function: mybootgap
# What:    paired percentile bootstrap of the gap (new minus old) over patients
# When:    Section 4.6: best Project 2 model vs. its matching Project 1 baseline
#          (accuracy-tuned vs. ridge decay 10, balanced-accuracy-tuned vs. ridge 0.001)
# Returns: list(obs, ci, boot, p_le0 = share of bootstrap gaps <= 0)
mybootgap = function(ev_new, ev_old, y, metric = 'acc', nboot = 10000, seed = 123){
  d = mypatient_correct(ev_new, ev_old, y)
  sf = if (metric == 'acc') mygap_acc else mygap_bacc
  b = myboot(d, sf, nboot = nboot, seed = seed)
  list(obs = sf(d), ci = b$ci, boot = b$boot, p_le0 = mean(b$boot <= 0))
}
