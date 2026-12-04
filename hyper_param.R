# =============================================================================
# MA685 Project 2 - hyper_param.R
# Hyper-parameter tuning aggregated over many random partitions (seeds).
# Generalizes Project 1's tune_decay / eval_multi / tau_spread (p1_baseline.R) from
# ridge multinom only to ANY model, via a small fitpred() wrapper per model.
#
# Use:  source('hyper_param.R')   (needs mypartition from 685_MASTER_Doc.R and
#                                  myconfusion / myscores from util_metrics.R)
# Report: Section 4.1 Tuning Methodology; used by every classifier in 4.2-4.4 and 5.1
# Requirement: 3a (hyper-parameters justified over more than one partition),
#              3b (accuracy + confusion matrix on held-out data)
#
# Method (same as Project 1): 65/35 splits; tune on seeds 1-500, then evaluate the
# chosen value on fresh seeds 1001-1500 (the best value on the tuning seeds is
# optimistic, so it is never reported as the final accuracy).
#
# The model interface - write one of these per model:
#   fitpred = function(Xtr, ytr, Xte, p) { ...fit on (Xtr, ytr)...; return(predicted labels for Xte) }
#   p is a named list holding ONE row of the grid, e.g. p$k, p$cost, p$H, p$lambda
# Example (k-NN):
#   fp_knn = function(Xtr, ytr, Xte, p) knn_classify(Xtr, ytr, Xte, p$k)
#   tu = mytune_seeds(X, y_stage, fp_knn, grid = data.frame(k = seq(1, 25, 2)))
#   ev_acc  = myeval_seeds(X, y_stage, fp_knn, tu$best$acc$param)
#   ev_bacc = myeval_seeds(X, y_stage, fp_knn, tu$best$bacc$param)
#
# Team decision (2026-12-04): every model is reported TWICE, once tuned on accuracy
# and once tuned on balanced accuracy, each evaluated separately (see HANDOFF.md §6).
# =============================================================================


# Function: mystd_split
# What:    standardize the training and testing rows with the TRAINING mean / sd.
#          A column that is constant in the training split (rare dummy, e.g. EdemaY)
#          gets sd 1 instead of 0 (Project 1's std_split guard; mystdsplit in the
#          master file would divide by zero there)
# Returns: list(tr, te, mu, s)
mystd_split = function(X, sp){
  X = as.matrix(X)
  mu = colMeans(X[sp$itrain, , drop = FALSE])
  s = apply(X[sp$itrain, , drop = FALSE], 2, sd)
  s[s == 0] = 1
  return(list(tr = scale(X[sp$itrain, , drop = FALSE], mu, s),
              te = scale(X[sp$itest, , drop = FALSE], mu, s), mu = mu, s = s))
}

# Function: mygridlabels
# What:    readable label for each grid row, e.g. 'k=5' or 'cost=0.1, gamma=0.01'
# Returns: character vector
mygridlabels = function(grid){
  sapply(1:nrow(grid), function(g) paste0(names(grid), '=',
    sapply(grid[g, , drop = FALSE], function(v) if (is.numeric(v)) signif(v, 4) else as.character(v)),
    collapse = ', '))
}


# HANDOFF M5: mytune_seeds
# What:    for every tuning seed, split with mypartition (65/35), standardize with the
#          training statistics (std = TRUE), fit + predict for every grid row, and
#          score the test rows with myscores (accuracy, balanced accuracy and the
#          sensitivity of every class are all recorded, so any of them can be the
#          tuning target later)
# When:    choosing k (kNN), cp (tree), mtry (RF), cost / gamma (SVM), H / lambda (NN).
#          grid is a data frame, one row per setting: data.frame(k = ...) for one
#          parameter, expand.grid(H = ..., lambda = ...) for two
# Returns: list(grid, labels, scores (metric x grid x seed), mean, sd (metric x grid),
#               best = list(acc = mychoose(...), bacc = mychoose(...)), seeds)
mytune_seeds = function(X, y, fitpred, grid, seeds = 1:500, ptrain = 0.65, std = TRUE){
  X = as.matrix(X); y = factor(y); lv = levels(y)
  grid = as.data.frame(grid)
  labs = mygridlabels(grid)
  mnames = c('acc', 'bacc', paste0('sens_', lv))
  scores = array(NA, c(length(mnames), nrow(grid), length(seeds)),
                 dimnames = list(mnames, labs, seeds))
  for (si in seq_along(seeds)){
    sp = mypartition(length(y), ptrain, seed = seeds[si])
    Z = if (std) mystd_split(X, sp) else
      list(tr = X[sp$itrain, , drop = FALSE], te = X[sp$itest, , drop = FALSE])
    for (g in 1:nrow(grid)){
      pred = fitpred(Z$tr, y[sp$itrain], Z$te, as.list(grid[g, , drop = FALSE]))
      scores[, g, si] = myscores(pred, y[sp$itest], lv)
    }
  }
  tu = list(grid = grid, labels = labs, scores = scores,
            mean = apply(scores, c(1, 2), mean, na.rm = TRUE),
            sd = apply(scores, c(1, 2), sd, na.rm = TRUE), seeds = seeds)
  tu$best = list(acc = mychoose(tu, 'acc'), bacc = mychoose(tu, 'bacc'))
  return(tu)
}


# HANDOFF M5: mychoose
# What:    picks the grid row with the largest MEAN score over the tuning seeds
#          (Project 1's rule for lambda), and describes how much the partition
#          moves that choice: which row was best on each seed, how often each row
#          was best, and (one numeric parameter) the mean / sd / quantiles of the
#          per-seed best value (Project 1's tau_spread)
#          Ties go to the first grid row (smallest k, smallest cost, ...)
# When:    after mytune_seeds, for the tuning target: 'acc', 'bacc', or a class
#          sensitivity such as 'sens_4'
# Returns: list(metric, index, param (one-row data frame), label, mean, sd,
#               best_per_seed (grid index per seed), freq (table), spread)
mychoose = function(tu, metric = 'acc'){
  m = tu$mean[metric, ]
  idx = which.max(m)
  bps = apply(tu$scores[metric, , , drop = FALSE], 3, function(v)
    if (all(is.na(v))) NA else which.max(v))
  freq = table(factor(tu$labels[bps], levels = tu$labels))
  spread = NULL
  if (ncol(tu$grid) == 1 && is.numeric(tu$grid[[1]])){
    v = tu$grid[[1]][bps]
    spread = c(mean = mean(v, na.rm = TRUE), sd = sd(v, na.rm = TRUE),
               quantile(v, c(0.05, 0.5, 0.95), na.rm = TRUE),
               min = min(v, na.rm = TRUE), max = max(v, na.rm = TRUE))
  }
  return(list(metric = metric, index = unname(idx), param = tu$grid[idx, , drop = FALSE],
              label = tu$labels[idx], mean = unname(m[idx]), sd = unname(tu$sd[metric, idx]),
              best_per_seed = unname(bps), freq = freq, spread = spread))
}


# HANDOFF M5: myeval_seeds
# What:    refits at ONE chosen setting on the evaluation seeds (1001-1500) and reports
#          the mean and sd of accuracy, balanced accuracy and every class sensitivity
#          (Project 1's eval_multi), the confusion table summed over all evaluation
#          test sets (divide by length(seeds) for an average test set), and the test
#          rows + predictions of every seed (needed for the paired bootstrap, M9)
# When:    the honest final numbers for each model in the Section 4.5 / 5.2 tables.
#          param is a named list or a one-row data frame, e.g. tu$best$bacc$param
# Returns: list(summary (mean / sd rows), scores (seed x metric), confusion, preds)
myeval_seeds = function(X, y, fitpred, param, seeds = 1001:1500, ptrain = 0.65, std = TRUE){
  X = as.matrix(X); y = factor(y); lv = levels(y)
  param = as.list(param)
  conf = 0; preds = vector('list', length(seeds))
  res = t(sapply(seq_along(seeds), function(si){
    sp = mypartition(length(y), ptrain, seed = seeds[si])
    Z = if (std) mystd_split(X, sp) else
      list(tr = X[sp$itrain, , drop = FALSE], te = X[sp$itest, , drop = FALSE])
    pred = as.character(fitpred(Z$tr, y[sp$itrain], Z$te, param))
    conf <<- conf + myconfusion(pred, y[sp$itest], lv)$table
    preds[[si]] <<- list(itest = sp$itest, pred = pred)
    myscores(pred, y[sp$itest], lv)
  }))
  rownames(res) = seeds; names(preds) = seeds
  summary = rbind(mean = colMeans(res, na.rm = TRUE), sd = apply(res, 2, sd, na.rm = TRUE))
  return(list(summary = summary, scores = res, confusion = conf, preds = preds))
}


# HANDOFF M5: mytuneplot
# What:    base-R plot of the mean score over the tuning seeds +/- one sd across seeds
#          (the sd shows how much the partition moves the score), with the chosen
#          value marked. One parameter: x = that parameter. Two parameters: x = the
#          first, one line per value of the second. xfun transforms x (e.g. log10);
#          legend_pos moves the legend ('topright', 'bottomleft', ...) if it covers lines
# When:    one figure per tuned model (counts toward the 4 base-R graphics)
# Returns: nothing (draws a plot)
mytuneplot = function(tu, metric = 'acc', xfun = identity, xlab = names(tu$grid)[1],
                      ylab = metric, main = paste('Tuning:', metric, 'over', length(tu$seeds), 'seeds'),
                      legend_pos = 'bottomright'){
  m = tu$mean[metric, ]; s = tu$sd[metric, ]
  x = xfun(tu$grid[[1]])
  if (ncol(tu$grid) == 1){
    plot(x, m, type = 'b', pch = 16, ylim = range(c(m - s, m + s), na.rm = TRUE),
         xlab = xlab, ylab = ylab, main = main)
    lines(x, m + s, lty = 2); lines(x, m - s, lty = 2)
    abline(v = x[which.max(m)], col = 'red', lty = 3)
    legend(legend_pos, c('mean', 'mean +/- sd', 'chosen'), lty = c(1, 2, 3),
           col = c('black', 'black', 'red'), bg = 'white')
  } else {
    g2 = tu$grid[[2]]; u2 = unique(g2)
    plot(range(x), range(m, na.rm = TRUE), type = 'n', xlab = xlab, ylab = ylab, main = main)
    for (j in seq_along(u2)){
      w = g2 == u2[j]
      lines(x[w], m[w], type = 'b', pch = 16, col = j)
    }
    points(x[which.max(m)], max(m, na.rm = TRUE), pch = 1, cex = 2.5, col = 'red')
    legend(legend_pos, paste(names(tu$grid)[2], '=', signif(u2, 3)),
           col = seq_along(u2), lty = 1, pch = 16, bg = 'white')
  }
}
