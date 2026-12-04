# =============================================================================
# MA685 Project 2 - hyper_param.R
# Hyper-parameter tuning aggregated over many random partitions (seeds).
# Generalizes Project 1's tune_decay / eval_multi / tau_spread (p1_baseline.R) from
# ridge multinom only to ANY model, via a small fitpred() wrapper per model.
#
# Use:  source('hyper_param.R')   (needs mypartition from 685_MASTER_Doc.R and
#                                  myconfusion / myscores from util_metrics.R;
#                                  mytuneplot also needs plot_style.R)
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
#          value marked. One parameter: x = that parameter. Two or more parameters:
#          x = the first, one line per combination of the others. xfun transforms x
#          (e.g. log10); legend_pos moves the legend ('topright', 'bottomleft', ...) if
#          it covers lines, or 'none' leaves it off (two or more parameters only; for a
#          legend shared by several panels, see myfig_tune in q1_stage_main.R)
#          Styling (wesanderson colors, serif font, guide lines, shaded sd band)
#          comes from plot_style.R, which must be sourced first
# When:    one figure per tuned model (counts toward the 4 base-R graphics)
# Returns: nothing (draws a plot)
mytuneplot = function(tu, metric = 'acc', xfun = identity, xlab = names(tu$grid)[1],
                      ylab = mymetriclabel(metric), main = mymetriclabel(metric),
                      legend_pos = 'bottomright'){
  op = mytheme(); on.exit(par(op))
  m = tu$mean[metric, ]; s = tu$sd[metric, ]
  x = xfun(tu$grid[[1]])
  ib = which.max(m)
  sub = paste('mean over', length(tu$seeds), 'splits')
  if (ncol(tu$grid) == 1){
    yr = range(c(m - s, m + s), na.rm = TRUE)
    plot(x, m, type = 'n', ylim = yr + c(0, 0.06)*diff(yr), xlab = xlab, ylab = ylab)
    mygrid()
    # this will shade the +/- 1 sd band across seeds, then draw the mean on top
    polygon(c(x, rev(x)), c(m + s, rev(m - s)), col = myalpha(col_band, 0.30), border = NA)
    lines(x, m, lwd = 2, col = col_ink)
    points(x, m, pch = 21, bg = 'white', col = col_ink, cex = 0.9)
    # this will highlight and label the chosen setting
    segments(x[ib], par('usr')[3], x[ib], m[ib], lty = 3, col = col_pick)
    points(x[ib], m[ib], pch = 21, bg = col_pick, col = 'white', cex = 1.6, lwd = 1.5)
    mypicklabel(x[ib], m[ib], myshortlabel(tu$labels[ib]))
    legend(legend_pos, c('mean', '± 1 sd across splits', 'chosen'),
           lwd = c(2, 10, NA), pch = c(21, NA, 21), pt.bg = c('white', NA, col_pick),
           col = c(col_ink, myalpha(col_band, 0.30), col_pick), pt.cex = c(0.9, NA, 1.4),
           bty = 'n', cex = 0.8, text.col = col_ink)
  } else {
    # one line per combination of the other grid columns (e.g. balance and alpha for RF)
    g2 = mygridlabels(tu$grid[, -1, drop = FALSE]); u2 = unique(g2); cols = pal_ramp(length(u2))
    yr = range(m, na.rm = TRUE)
    plot(range(x), yr + c(0, 0.10)*diff(yr), type = 'n', xlab = xlab, ylab = ylab)
    mygrid()
    for (j in seq_along(u2)){
      w = g2 == u2[j]
      lines(x[w], m[w], lwd = 2, col = cols[j])
      points(x[w], m[w], pch = 21, bg = 'white', col = cols[j], cex = 0.9)
    }
    points(x[ib], m[ib], pch = 21, bg = col_pick, col = 'white', cex = 1.6, lwd = 1.5)
    mypicklabel(x[ib], m[ib], myshortlabel(tu$labels[ib]))
    if (legend_pos != 'none')
      legend(legend_pos, gsub('=', ' = ', u2),
             col = cols, lwd = 2, pch = 21, pt.bg = 'white', bty = 'n', cex = 0.8,
             text.col = col_ink)
  }
  mytitle(main, sub)
}


# Function: mypicklabel
# What:    writes the chosen setting just above its point, starting at the point when it
#          fits to the right, ending at it when it fits to the left, centered otherwise,
#          so the label stays inside the plot
mypicklabel = function(x, y, lab, cex = 0.8){
  u = par('usr'); w = strwidth(lab, cex = cex)
  h = if (x + w <= u[2]) 0 else if (x - w >= u[1]) 1 else 0.5
  text(x, y, lab, adj = c(h, -0.9), cex = cex, col = col_pick, xpd = NA)
}


# Function: mytexrow
# What:    one LaTeX table row from a myeval_seeds result, in Project 1's Table 23 style:
#          label & tuned on & setting & accuracy & bal. accuracy & sensitivity per class,
#          scores printed as mean (sd) over the evaluation seeds. n_sd = how many of the
#          leading scores get their sd (e.g. 2: accuracy and bal. accuracy only, the
#          sensitivities as means, to keep a wide table inside the page).
#          tuned_on = NULL leaves that column out
# When:    building the Section 4.6 comparison table, e.g.
#          writeLines(c(mytexrow(ev, 'kNN', 'Accuracy', 'k = 7'), ...), 'q1_tables.tex')
# Returns: character string ending in ' \\'
mytexrow = function(ev, label, tuned_on, setting, digits = 3, n_sd = Inf){
  s = ev$summary
  f = paste0('%.', digits, 'f')
  cells = ifelse(seq_len(ncol(s)) <= n_sd,
                 sprintf(paste0(f, ' (', f, ')'), s['mean', ], s['sd', ]),
                 sprintf(f, s['mean', ]))
  paste0(paste(c(label, tuned_on, setting, cells), collapse = ' & '), ' \\\\')
}
