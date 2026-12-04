# =============================================================================
# MA685 Project 2 - q1_stage_main.R
# Q1: Predicting histologic stage (4 classes). Report Section 4.
#
# Every classifier goes through the same pipeline (report Section 4.2):
#   tune on seeds 1-500 (mytune_seeds) -> pick the setting with the best mean accuracy
#   AND the one with the best mean balanced accuracy (mychoose) -> evaluate each pick on
#   fresh seeds 1001-1500 (myeval_seeds). The Project 1 ridge and LDA models are refit on
#   the same evaluation splits, so every row of the comparison table is paired.
#
# Run time: the first full run takes about 40 minutes (random forest is most of it).
# Every tuning and evaluation result is cached in cache/q1_*.rds, so later runs only
# redraw the figures and tables. Cache names include the grid size and number of seeds;
# if you change a grid's VALUES but not its size, delete that model's cache file.
#
# Outputs (repo root, as in Project 1): q1_*.pdf figures, q1_tables.tex
# Quick test run (3 + 3 seeds, separate cache and output folder):
#   options(q1.tune = 1:3, q1.eval = 1001:1003, q1.cache = 'cache_test', q1.out = 'test_out')
#   source('q1_stage_main.R')
# =============================================================================

#IMPORTS
source('685_MASTER_Doc.R')
source('plot_style.R')
source('util_metrics.R')
source('hyper_param.R')
source('mc_bs.R')
source('data_prep.R')
source('classifiers.R')     # fp_knn, fp_tree, fp_rf, fp_svm, fp_svm_ovr; loads rpart, randomForest, e1071
source('p1_baseline.R')     # fp_ridge, fp_lda (Project 1 baselines); loads nnet

#SETTINGS
tune_seeds = getOption('q1.tune', 1:500)
eval_seeds = getOption('q1.eval', 1001:1500)
cache_dir  = getOption('q1.cache', 'cache')
out_dir    = getOption('q1.out', '.')
dir.create(cache_dir, showWarnings = FALSE)
dir.create(out_dir, showWarnings = FALSE)
out = function(f) file.path(out_dir, f)
lv = levels(y_stage)

# Function: mycache
# What:    runs expr once and saves its result as cache_dir/name.rds; later runs read the
#          file instead (expr is only evaluated when the file does not exist)
# Returns: the result
mycache = function(name, expr){
  f = file.path(cache_dir, paste0(gsub('[^A-Za-z0-9_.-]', '_', name), '.rds'))
  if (file.exists(f)) return(readRDS(f))
  t0 = Sys.time(); res = expr
  saveRDS(res, f)
  cat(sprintf('  %s: %.1f min\n', name, as.numeric(difftime(Sys.time(), t0, units = 'mins'))))
  res
}

# Function: mysettinglabel
# What:    a grid label for LaTeX, e.g. 'k=7, alpha=0.5' -> '$k = 7$, $\alpha = 0.5$'.
#          Short forms for the narrow comparison table: costs on the 10^(x/2) grid are
#          written as powers of 10 ('cost=0.03162' -> '$C = 10^{-1.5}$'), and alpha is
#          left out of random-forest settings that do not use class weights (it is 0)
mysettinglabel = function(lab){
  parts = strsplit(lab, ', ')[[1]]
  if (any(grepl('^balance=(none|sampsize)$', parts))) parts = parts[!grepl('^alpha=', parts)]
  i = grep('^cost=', parts)
  if (length(i)){
    e = log10(as.numeric(sub('^cost=', '', parts[i])))
    if (abs(2*e - round(2*e)) < 1e-3 && round(e, 1) != 0)
      parts[i] = paste0('cost=10^{', format(round(e, 1)), '}')
  }
  parts = sub('^alpha=', '\\\\alpha=', sub('^gamma=', '\\\\gamma=', parts))
  parts = sub('^(balance)=(.*)$', '\\2', parts)              # balance is a word, not math
  parts = ifelse(grepl('=', parts), paste0('$', sub('=', ' = ', parts), '$'), parts)
  parts = gsub('mtry', '\\\\mathrm{mtry}', gsub('cost', 'C', parts))
  paste(parts, collapse = ', ')
}


#4.1 CLASS BALANCE AND CLASS WEIGHTS
# Stage counts and the class weights w_k = (n / (K n_k))^alpha at the two nonzero alphas
# of the grid. In the models the weights come from each TRAINING split; the full-data
# values below are what the report table shows.
cnt = table(y_stage)
tab_bal = rbind(n = cnt, percent = round(100*cnt/sum(cnt), 1),
                w_alpha_0.5 = round(myclassweights(y_stage, 0.5), 3),
                w_alpha_1 = round(myclassweights(y_stage, 1), 3))
print(tab_bal)
majority = max(cnt)/sum(cnt)     # always predicting Stage 3: 0.402
cat(sprintf('Majority-class accuracy %.3f, its balanced accuracy %.2f\n', majority, 1/length(lv)))


#4.2 TUNING METHODOLOGY: GRIDS
alphas = c(0, 0.5, 1)
# kNN goes to k = 41: with k up to 25 the balanced-accuracy pick sat at the grid edge
grid_knn  = expand.grid(k = seq(1, 41, 2), alpha = alphas)
grid_tree = expand.grid(cp = c(0, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1), alpha = alphas)
mtrys = c(1, 2, 3, 4, 6, 8, 10, 14)          # 14 = every column = bagging
grid_rf = rbind(data.frame(mtry = mtrys, balance = 'none', alpha = 0),
                expand.grid(mtry = mtrys, balance = 'classwt', alpha = c(0.5, 1),
                            stringsAsFactors = FALSE),
                data.frame(mtry = mtrys, balance = 'sampsize', alpha = 0))
# Linear kernel. One-vs-one goes down to C = 0.001: from C = 0.01 its accuracy pick sat at
# the grid edge. One-vs-rest keeps C >= 0.01 (both of its picks are inside that grid)
grid_svm     = expand.grid(cost = 10^seq(-3, 2, 0.5), alpha = alphas)
grid_svm_ovr = expand.grid(cost = 10^seq(-2, 2, 0.5), alpha = alphas)
grid_svm_rad = expand.grid(cost = 10^seq(-1, 2, 0.5), gamma = c(0.01, 0.03, 0.1),
                           alpha = alphas)

# fp_svm_rad
# What:    fp_svm with the radial kernel (gamma comes from the grid)
fp_svm_rad = function(Xtr, ytr, Xte, p) fp_svm(Xtr, ytr, Xte, c(p, kernel = 'radial'))

q1_models = list(
  knn     = list(name = 'kNN',               fp = fp_knn,     grid = grid_knn),
  tree    = list(name = 'Decision tree',     fp = fp_tree,    grid = grid_tree),
  rf      = list(name = 'Random forest',     fp = fp_rf,      grid = grid_rf),
  svm     = list(name = 'SVM OvO (linear)',  fp = fp_svm,     grid = grid_svm),
  svm_rad = list(name = 'SVM OvO (radial)',  fp = fp_svm_rad, grid = grid_svm_rad),
  svm_ovr = list(name = 'SVM OvR (linear)',  fp = fp_svm_ovr, grid = grid_svm_ovr))
targets = c(acc = 'Accuracy', bacc = 'Bal. accuracy')


#TUNE ON SEEDS 1-500, EVALUATE BOTH PICKS ON SEEDS 1001-1500
tu = list(); ev = list()
for (m in names(q1_models)){
  M = q1_models[[m]]
  cat('Running', M$name, '\n')
  tu[[m]] = mycache(sprintf('q1_tune_%s_%dx%d', m, nrow(M$grid), length(tune_seeds)),
                    mytune_seeds(X, y_stage, M$fp, M$grid, seeds = tune_seeds))
  ev[[m]] = list()
  for (target in names(targets)){
    b = tu[[m]]$best[[target]]
    ev[[m]][[target]] = mycache(sprintf('q1_eval_%s_%s_%d', m, b$label, length(eval_seeds)),
                                myeval_seeds(X, y_stage, M$fp, b$param, seeds = eval_seeds))
  }
}

# Project 1 baselines on the same evaluation splits (Section 4.6). Published values
# (Project 1 Table 23 / 25): ridge decay 10 -> acc 0.505, Stage 4 0.682;
# ridge decay 0.001 -> bacc 0.388; LDA with 2 discriminants -> acc 0.487
base = list(
  ridge_acc  = mycache(sprintf('q1_eval_p1_ridge_10_%d', length(eval_seeds)),
                       myeval_seeds(X, y_stage, fp_ridge, list(decay = 10), seeds = eval_seeds)),
  ridge_bacc = mycache(sprintf('q1_eval_p1_ridge_0.001_%d', length(eval_seeds)),
                       myeval_seeds(X, y_stage, fp_ridge, list(decay = 0.001), seeds = eval_seeds)),
  lda        = mycache(sprintf('q1_eval_p1_lda_2_%d', length(eval_seeds)),
                       myeval_seeds(X, y_stage, fp_lda, list(dr = 2), seeds = eval_seeds)))
# name, tuned on, setting, short name for the comparison table
base_info = list(ridge_acc  = c('Ridge multinom (P1)', 'Accuracy', '$\\lambda = 10$', 'Ridge (P1)'),
                 ridge_bacc = c('Ridge multinom (P1)', 'Bal. accuracy', '$\\lambda = 0.001$', 'Ridge (P1)'),
                 lda        = c('LDA (P1)', '---', '2 discriminants', 'LDA (P1)'))

# Summary of every pick: the tuning mean, the honest evaluation score, and how much the
# partition moves the choice (share of tuning splits on which the chosen setting was
# the best one; requirement 3a)
cat('\nChosen settings (tuning mean on', length(tune_seeds), 'splits; evaluation on',
    length(eval_seeds), 'new splits)\n')
for (m in names(q1_models)) for (target in names(targets)){
  b = tu[[m]]$best[[target]]; s = ev[[m]][[target]]$summary['mean', ]
  cat(sprintf('%-17s %-4s %-34s tune %.3f | eval acc %.3f bacc %.3f sens1 %.3f sens4 %.3f | best on %3.0f%% of splits\n',
              q1_models[[m]]$name, target, b$label, b$mean, s['acc'], s['bacc'],
              s['sens_1'], s['sens_4'], 100*b$freq[b$label]/length(tune_seeds)))
}
for (b in names(base)){
  s = base[[b]]$summary['mean', ]
  cat(sprintf('%-17s %-4s %-34s eval acc %.3f bacc %.3f sens1 %.3f sens4 %.3f\n',
              base_info[[b]][1], '', base_info[[b]][3], s['acc'], s['bacc'], s['sens_1'], s['sens_4']))
}


# Function: myfig_tune
# What:    one figure per model: (a) mean accuracy, (b) mean balanced accuracy over the
#          tuning splits, one line per setting of the other grid columns, chosen setting
#          marked; the line legend is drawn once, under both panels
myfig_tune = function(m, xfun = identity, xlab, height = 3.4){
  t1 = tu[[m]]
  u2 = gsub('=', ' = ', myshortlabel(unique(mygridlabels(t1$grid[, -1, drop = FALSE]))))
  ncl = min(4, length(u2)); nrw = ceiling(length(u2)/ncl)
  mysavefig(out(paste0('q1_tune_', m, '.pdf')), function(){
    mypanels(1, 2, legend_lines = nrw + 0.6)
    mytuneplot(t1, 'acc', xfun, xlab, legend_pos = 'none')
    mytuneplot(t1, 'bacc', xfun, xlab, legend_pos = 'none')
    par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
    plot.new()
    legend('bottom', u2, col = pal_ramp(length(u2)), lwd = 2, pch = 21, pt.bg = 'white',
           ncol = ncl, bty = 'n', cex = 0.75, text.col = col_ink, xpd = NA, inset = 0.005)
  }, height = height + 0.2*nrw)
}


#4.3 K-NEAREST NEIGHBORS
myfig_tune('knn', xlab = 'k (neighbors)')


#4.4 DECISION TREE AND RANDOM FOREST
# Gini impurity of the root node by hand (Project 1 Table 17: 0.675), and the best first
# split over every predictor by hand vs. rpart's root split. Splits are on the raw scale:
# standardizing moves the cut value but not which patients go left
cat(sprintf('\nRoot-node Gini impurity: %.4f\n', gini(y_stage)))
root = t(sapply(colnames(X), function(v) best_split(X[, v], y_stage)))
root = root[order(-root[, 'gain']), ]
print(round(head(root, 5), 4))
dX = data.frame(X, Stage = y_stage)
stump = rpart(Stage ~ ., data = dX, method = 'class', parms = list(split = 'gini'),
              control = rpart.control(cp = 0, maxdepth = 1, xval = 0))
cat('rpart root split:', rownames(stump$splits)[1], '<', stump$splits[1, 'index'], '\n')

myfig_tune('tree', xfun = function(x) log10(x + 0.001), xlab = expression(log[10](cp + 0.001)))

# The accuracy-tuned tree fit on all patients, drawn for the report
p_tree = as.list(tu$tree$best$acc$param)
tree_full = rpart(Stage ~ ., data = dX, method = 'class', parms = list(split = 'gini'),
                  weights = myclassweights(y_stage, p_tree$alpha)[as.character(y_stage)],
                  control = rpart.control(cp = p_tree$cp, xval = 0))
# figure height follows the tree's depth (a one-split tree needs little room)
tree_depth = max(floor(log2(as.numeric(rownames(tree_full$frame)))))
mysavefig(out('q1_tree.pdf'), function(){
  # bottom margin leaves room for the leaf counts printed under the leaves
  op = mytheme(mar = c(1.5, 0.5, 2, 0.5)); on.exit(par(op))
  if (nrow(tree_full$frame) > 1){
    plot(tree_full, uniform = TRUE, margin = 0.06, col = col_axis)
    text(tree_full, use.n = TRUE, cex = 0.6, col = col_ink, xpd = NA)
  } else plot.new()
  mytitle('Decision tree, accuracy-tuned', myshortlabel(tu$tree$best$acc$label))
}, height = min(4.5, 1.8 + 0.8*tree_depth))

myfig_tune('rf', xlab = 'mtry (predictors tried per split)')

# Random forest refit on all patients at each chosen setting: out-of-bag error by number
# of trees (justifies ntree = 500) and permutation variable importance
set.seed(685)
rf_full = lapply(names(targets), function(target)
  myrf_fit(X, y_stage, as.list(tu$rf$best[[target]]$param), importance = TRUE))
names(rf_full) = names(targets)
mysavefig(out('q1_rf_oob.pdf'), function(){
  mypanels(1, 2, legend_lines = 1.6)
  for (target in names(targets)){
    op = mytheme(); er = rf_full[[target]]$err.rate
    matplot(er, type = 'l', lty = 1, lwd = c(2, rep(1.2, length(lv))),
            col = c(col_ink, pal_stage), ylim = c(0, 1), xlab = 'Number of trees',
            ylab = 'Out-of-bag error rate')
    mygrid()
    mytitle(paste('Tuned on', tolower(targets[target])), myshortlabel(tu$rf$best[[target]]$label))
    par(op)
  }
  # one legend under both panels (inside a panel it covered the Stage 1 and 2 lines at 1.0)
  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  plot.new()
  legend('bottom', c('overall', paste('Stage', lv)), col = c(col_ink, pal_stage), lwd = 2,
         horiz = TRUE, bty = 'n', cex = 0.8, text.col = col_ink, xpd = NA, inset = 0.01)
}, height = 3.5)

# Importance by PERMUTATION: how much the out-of-bag score drops when one predictor's
# values are shuffled. Each forest is scored on its own tuning target: the accuracy-tuned
# forest by the drop in accuracy, the bal.-accuracy-tuned forest by the drop in balanced
# accuracy (the mean of the per-stage drops). Mean decrease in Gini is printed too, for
# comparison only: it favors continuous predictors, which offer many more cut points than
# a 0/1 dummy. Dummy columns are summed per predictor, as lda_imp does. Project 1's LDA
# importance is Table 24 (Hepatomegaly 0.69, Albumin 0.35, ...)
grp = lda_groups(X)
perm = list(acc  = importance(rf_full$acc, type = 1, scale = FALSE)[, 1],
            bacc = rowMeans(importance(rf_full$bacc, scale = FALSE)[, lv]))
rf_imp = sapply(perm, function(v) tapply(v, grp, sum))
rf_gini = sapply(rf_full, function(f) tapply(importance(f, type = 2)[, 1], grp, sum))
# all 3 discriminants (closest to Table 24: same ranking, values within about 0.02)
lda_full = mylda_p1(scale(X), y_stage, dr = 3)
lda_imp_v = lda_imp(lda_full, grp)
imp_tab = data.frame(rf_acc = rf_imp[, 'acc'], rank_rf_acc = rank(-rf_imp[, 'acc']),
                     rf_bacc = rf_imp[, 'bacc'], rank_rf_bacc = rank(-rf_imp[, 'bacc']),
                     lda = lda_imp_v[rownames(rf_imp)], rank_lda = rank(-lda_imp_v[rownames(rf_imp)]),
                     rank_gini_acc = rank(-rf_gini[rownames(rf_imp), 'acc']))
imp_tab = imp_tab[order(imp_tab$rank_rf_acc), ]
print(round(imp_tab, 4))
cat(sprintf('Spearman rank correlation with LDA: RF permutation (acc-tuned) %.2f, (bacc-tuned) %.2f; RF Gini (acc-tuned) %.2f\n',
            cor(imp_tab$rf_acc, imp_tab$lda, method = 'spearman'),
            cor(imp_tab$rf_bacc, imp_tab$lda, method = 'spearman'),
            cor(-imp_tab$rank_gini_acc, imp_tab$lda, method = 'spearman')))

mysavefig(out('q1_importance.pdf'), function(){
  par(mfrow = c(1, 2))
  ord = rev(rownames(imp_tab))
  for (j in 1:2){
    op = mytheme(mar = c(3.8, 7.5, 2.2, 1))
    v = if (j == 1) 100*imp_tab[ord, 'rf_acc'] else imp_tab[ord, 'lda']
    barplot(v, names.arg = ord, horiz = TRUE, las = 1, border = NA, cex.names = 0.75,
            col = if (j == 1) pal_stage[4] else pal_stage[1],
            xlab = if (j == 1) 'Accuracy drop (pp)' else 'Weighted |loading|')
    mytitle(if (j == 1) 'Random forest' else 'Project 1 LDA',
            if (j == 1) 'accuracy-tuned, permutation' else '3 discriminants')
    par(op)
  }
}, height = 3.6)


#4.5 SOFT-MARGIN SVM
myfig_tune('svm', xfun = log10, xlab = expression(log[10](C)))
myfig_tune('svm_ovr', xfun = log10, xlab = expression(log[10](C)))
myfig_tune('svm_rad', xfun = log10, xlab = expression(log[10](C)))


#4.6 CLASSIFICATION AND COMPARISON
# Confusion matrices on the evaluation splits (summed over splits, shown per average test
# set) for every classifier, plus the matching Project 1 ridge model; one figure per target
for (target in names(targets)){
  b_key = if (target == 'acc') 'ridge_acc' else 'ridge_bacc'
  mysavefig(out(paste0('q1_confusion_', target, '.pdf')), function(){
    par(mfrow = c(2, 4))
    for (m in names(q1_models))
      myconfplot(ev[[m]][[target]]$confusion, main = q1_models[[m]]$name,
                 sub = myshortlabel(tu[[m]]$best[[target]]$label), per = length(eval_seeds))
    myconfplot(base[[b_key]]$confusion, main = 'Ridge (Project 1)',
               sub = myshortlabel(gsub('[$\\\\ ]', '', base_info[[b_key]][3])),
               per = length(eval_seeds))
  }, height = 4.6)
}

# Paired bootstrap of the gap (M9): the best Project 2 model for each target, chosen by
# its TUNING mean (so the evaluation splits are not used to pick it), against the
# Project 1 ridge model tuned on the same target
best = sapply(names(targets), function(target)
  names(q1_models)[which.max(sapply(tu, function(x) x$best[[target]]$mean))])
gaps = list(
  acc  = mybootgap(ev[[best['acc']]]$acc, base$ridge_acc, y_stage, 'acc'),
  bacc = mybootgap(ev[[best['bacc']]]$bacc, base$ridge_bacc, y_stage, 'bacc'))
for (target in names(targets))
  cat(sprintf('Gap in %s, %s minus Project 1 ridge: %.3f, 95%% CI [%.3f, %.3f], share of bootstrap gaps <= 0: %.4f\n',
              targets[target], q1_models[[best[target]]]$name, gaps[[target]]$obs,
              gaps[[target]]$ci[1], gaps[[target]]$ci[2], gaps[[target]]$p_le0))
mysavefig(out('q1_bootgap.pdf'), function(){
  par(mfrow = c(1, 2))
  for (target in names(targets))
    myhist_ref(gaps[[target]]$boot, obs = gaps[[target]]$obs, ci = gaps[[target]]$ci, ref = 0,
               xlab = paste(targets[target], 'gap (Project 2 - Project 1)'),
               main = q1_models[[best[target]]]$name, sub = paste('vs. ridge,', tolower(targets[target])))
})


#TABLES FOR THE REPORT (q1_tables.tex)
f_num = function(x, d = 3) formatC(x, format = 'f', digits = d)
tex_bal = c(
  '% Section 4.1: class balance and class weights (full data)',
  '\\begin{tabular}{lcccc}', '\\toprule',
  paste('&', paste('Stage', lv, collapse = ' & '), '\\\\'), '\\midrule',
  paste('Patients &', paste0(cnt, ' (', f_num(100*cnt/sum(cnt), 1), '\\%)', collapse = ' & '), '\\\\'),
  paste('$w_k$, $\\alpha = 0.5$ &', paste(f_num(myclassweights(y_stage, 0.5)), collapse = ' & '), '\\\\'),
  paste('$w_k$, $\\alpha = 1$ &', paste(f_num(myclassweights(y_stage, 1)), collapse = ' & '), '\\\\'),
  '\\bottomrule', '\\end{tabular}', '')

# Two panels, (a) tuned on accuracy and (b) tuned on balanced accuracy, instead of a
# "Tuned on" column; SDs only for accuracy and balanced accuracy (the sensitivities are
# means), so the table fits the page width. Project 1 rows close each panel
tex_panel = function(target, title, base_keys){
  c(sprintf('\\multicolumn{8}{l}{\\textit{%s}} \\\\', title),
    sapply(names(q1_models), function(m)
      mytexrow(ev[[m]][[target]], q1_models[[m]]$name, NULL,
               mysettinglabel(tu[[m]]$best[[target]]$label), n_sd = 2)),
    '\\addlinespace[2pt]',
    sapply(base_keys, function(b)
      mytexrow(base[[b]], base_info[[b]][4], NULL, base_info[[b]][3], n_sd = 2)))
}
tex_cmp = c(
  '% Section 4.6: comparison on the evaluation splits. Accuracy and balanced accuracy as',
  '% mean (SD) over the evaluation splits; sensitivities as means',
  '{\\small\\setlength{\\tabcolsep}{4pt}',
  '\\begin{tabular}{llcccccc}', '\\toprule',
  ' & & & & \\multicolumn{4}{c}{Sensitivity by stage} \\\\', '\\cmidrule(lr){5-8}',
  'Model & Setting & Accuracy & Bal.\\ accuracy & 1 & 2 & 3 & 4 \\\\', '\\midrule',
  tex_panel('acc', '(a) Tuned on accuracy', c('ridge_acc', 'lda')), '\\midrule',
  tex_panel('bacc', '(b) Tuned on balanced accuracy', 'ridge_bacc'),
  '\\bottomrule', '\\end{tabular}}', '')

tex_imp = c(
  '% Section 4.4: random forest permutation importance (drop in the out-of-bag score, in percentage points, when a predictor is shuffled) vs. Project 1 LDA importance',
  '\\begin{tabular}{lcccccc}', '\\toprule',
  ' & \\multicolumn{2}{c}{RF, accuracy-tuned} & \\multicolumn{2}{c}{RF, bal.\\ acc.-tuned} & \\multicolumn{2}{c}{LDA (P1)} \\\\',
  '\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}',
  'Predictor & Drop in acc. (pp) & Rank & Drop in bal.\\ acc. (pp) & Rank & Importance & Rank \\\\', '\\midrule',
  sprintf('%s & %s & %d & %s & %d & %s & %d \\\\', gsub('_', '\\\\_', rownames(imp_tab)),
          f_num(100*imp_tab$rf_acc, 2), as.integer(imp_tab$rank_rf_acc), f_num(100*imp_tab$rf_bacc, 2),
          as.integer(imp_tab$rank_rf_bacc), f_num(imp_tab$lda, 2), as.integer(imp_tab$rank_lda)),
  '\\bottomrule', '\\end{tabular}', '')

tex_gap = c(
  '% Section 4.6: paired bootstrap of the gap over patients (B = 10,000)',
  '\\begin{tabular}{llccc}', '\\toprule',
  'Metric & Project 2 model & Gap & 95\\% bootstrap interval & Share $\\le 0$ \\\\', '\\midrule',
  sapply(names(targets), function(target) sprintf('%s & %s & %s & [%s, %s] & %s \\\\',
    targets[target], q1_models[[best[target]]]$name, f_num(gaps[[target]]$obs),
    f_num(gaps[[target]]$ci[1]), f_num(gaps[[target]]$ci[2]), f_num(gaps[[target]]$p_le0, 4))),
  '\\bottomrule', '\\end{tabular}')

writeLines(c('% Generated by q1_stage_main.R - needs \\usepackage{booktabs}', '',
             tex_bal, tex_cmp, tex_imp, tex_gap), out('q1_tables.tex'))
cat('\nWrote', out('q1_tables.tex'), 'and the q1_*.pdf figures\n')
