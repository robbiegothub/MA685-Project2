# =============================================================================
# MA685 Project 2 - q2_cirrhosis_main.R
# Q2: Flagging cirrhosis (Stage 4 vs. Stages 1-3). Report Section 5.
# =============================================================================

#IMPORTS
source('685_MASTER_Doc.R')
source('plot_style.R')
#fix to plot_style:
# cairo_pdf needs XQuartz on a Mac; this will save with the built-in pdf() device instead
mysavefig = function(file, plotfun, width = 6.5, height = 3.2){
  pdf(file, width = width, height = height, family = 'serif')
  on.exit(dev.off())
  plotfun()
  invisible(file)
}
source('util_metrics.R')
source('hyper_param.R')
source('nn_backprop.R')
source('data_prep.R')
library(rpart)
library(randomForest)
library(e1071)


#BINARY LABEL
table(y_cirr)

# changing label to be 0/1 [(1-3) / 4]
Y = as.integer(y_cirr =='4')
dim(X)
# majority vote baseline: always predicting Stages 1-3
max(mean(Y), 1 - mean(Y))
# should be 276 x 14 (the Set 3 predictors)
stopifnot(nrow(X) == 276, ncol(X) == 14, all(Y %in% c(0, 1)))

#5.1 NEURAL NETWORK (own backpropagation)
# Standardize with mystdsplit; tune H in 1:10 and lambda on a log grid
# with mytune_seeds; option: tune on accuracy vs. Stage 4 sensitivity

# this will score a set of 0/1 predictions
# sens = Stage 4 patients caught, spec = Stage 1-3 patients cleared
q2_scores = function(yhat, y){
  sens = mean(yhat[y == 1] == 1)
  spec = mean(yhat[y == 0] == 0)
  return(c(acc = mean(yhat == y), sens = sens, spec = spec, bacc = (sens + spec)/2))
}

# this will build the 2 x 2 confusion matrix, rows = truth, columns = prediction
q2_conf = function(yhat, y){
  lv = c('Stage 1-3', 'Stage 4')
  return(table(Truth = factor(y, 0:1, lv), Predicted = factor(yhat, 0:1, lv)))
}

# this will make one 65/35 split and standardize it with the training mean and sd
q2_split = function(seed, ptrain = 0.65){
  sp = mypartition(nrow(X), ptrain, seed)
  Z = mystdsplit(X[sp$itrain, ], X[sp$itest, ])
  return(list(Ztr = Z$Ztr, Zte = Z$Zte, ytr = Y[sp$itrain], yte = Y[sp$itest]))
}


# CHECKING THE BACKPROPAGATION
sp1 = q2_split(seed = 1)

# backprop gradient vs finite differences, should be around 1e-8 or smaller
mynn_gradcheck(sp1$Ztr, sp1$ytr, H = 3, lambda = 0.01)
mynn_gradcheck(sp1$Ztr, sp1$ytr, H = 3, lambda = 0)

# loss curve, to check that 2000 epochs is enough to converge
net1 = mynn_train(sp1$Ztr, sp1$ytr, H = 3, lambda = 0.01, trace = TRUE)
nn_loss_plot = function(){
  op = mytheme(); on.exit(par(op))
  plot(net1$loss, type = 'n', xlab = 'Epoch', ylab = 'Training loss')
  mygrid()
  lines(net1$loss, col = col_ink, lwd = 2)
  mytitle('Gradient descent convergence', sub = expression(H == 3*','~~lambda == 0.01))
}
nn_loss_plot()
mysavefig('q2_nn_loss.pdf', nn_loss_plot)


# TUNING H AND LAMBDA (cutoff 0.5), SEEDS 1-500
Hs = 1:10
lams = c(0, 1e-4, 1e-3, 1e-2, 1e-1)
nseed = 500

# this will hold the test accuracy and balanced accuracy for every H x lambda x seed
acc = array(NA, c(length(Hs), length(lams), nseed), dimnames = list(H = Hs, lambda = lams, seed = 1:nseed))
bacc = acc

# 50 settings x 500 seeds, takes about an hour (try nseed = 20 first)
# if the results are already saved, this will load them instead of rerunning the loop
if (file.exists('q2_tune.rds')){
  tn = readRDS('q2_tune.rds')
  acc = tn$acc
  bacc = tn$bacc
} else {
  t0 = Sys.time()
  for (s in 1:nseed){
    sp = q2_split(seed = s)
    for (i in 1:length(Hs)){
      for (j in 1:length(lams)){
        net = mynn_train(sp$Ztr, sp$ytr, Hs[i], lams[j], seed = s)
        sc = q2_scores(mynn_predict(net, sp$Zte, tau = 0.5), sp$yte)
        acc[i, j, s] = sc['acc']
        bacc[i, j, s] = sc['bacc']
      }
    }
  }
  print(Sys.time() - t0)
  # saving so we never have to rerun the loop
  saveRDS(list(acc = acc, bacc = bacc), 'q2_tune.rds')
}
dim(acc)

# mean over the 500 seeds for every H x lambda
macc = apply(acc, c(1, 2), mean)
mbacc = apply(bacc, c(1, 2), mean)
round(macc, 3)
round(mbacc, 3)

# this will pick the H and lambda with the highest mean (one pick per metric)
kA = which(macc == max(macc), arr.ind = TRUE)[1, ]
kB = which(mbacc == max(mbacc), arr.ind = TRUE)[1, ]
H_acc = Hs[kA[1]]; lam_acc = lams[kA[2]]
H_bacc = Hs[kB[1]]; lam_bacc = lams[kB[2]]
c(H_acc = H_acc, lam_acc = lam_acc, H_bacc = H_bacc, lam_bacc = lam_bacc)

# how much the partition matters: which H won on each single seed
seedH = c()
for (s in 1:nseed){
  k = which(acc[, , s] == max(acc[, , s]), arr.ind = TRUE)[1, ]
  seedH = c(seedH, Hs[k[1]])
}
table(factor(seedH, levels = Hs))
sd(seedH)
# split-to-split SD of accuracy at the chosen setting
sd(acc[kA[1], kA[2], ])

# tuning plot: mean accuracy (left) and balanced accuracy (right), one line per lambda
# lambda is ordered, so it gets the blue -> red ramp; the filled red point is the pick
lam_cols = pal_ramp(length(lams))
nn_tune_panel = function(M, k, ylab, main){
  op = mytheme(); on.exit(par(op))
  # a little headroom at the top so the pick does not touch the title
  yl = range(M) + c(0, 0.1*diff(range(M)))
  plot(range(Hs), yl, type = 'n', xlab = 'Hidden units H', ylab = ylab, xaxt = 'n')
  axis(1, at = Hs)
  mygrid()
  for (j in 1:length(lams)) lines(Hs, M[, j], type = 'b', pch = 16, cex = 0.7, col = lam_cols[j], lwd = 1.5)
  points(Hs[k[1]], M[k[1], k[2]], pch = 21, cex = 1.8, lwd = 2, col = col_pick)
  mytitle(main)
}
nn_tune_plot = function(){
  mypanels(1, 2)
  nn_tune_panel(macc, kA, 'Mean test accuracy', 'Accuracy')
  nn_tune_panel(mbacc, kB, 'Mean balanced accuracy', 'Balanced accuracy')
  # this will draw one legend for lambda under both panels
  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  plot.new()
  # (lambda written as a plot expression so the symbol shows on any computer)
  lam_labs = sapply(lams, function(l) as.expression(bquote(lambda == .(l))))
  legend('bottom', legend = lam_labs, col = lam_cols, pch = 16, lwd = 1.5,
         horiz = TRUE, bty = 'n', cex = 0.8, text.col = col_ink, inset = 0.01)
}
nn_tune_plot()
mysavefig('q2_nn_tune.pdf', nn_tune_plot, height = 3.4)

# per-seed winners plot (the H picked over all 500 seeds is in red)
nn_seed_plot = function(){
  op = mytheme(); on.exit(par(op))
  counts = table(factor(seedH, levels = Hs))
  barplot(counts, col = ifelse(Hs == H_acc, col_pick, myalpha(col_band, 0.8)), border = 'white',
          xlab = 'Hidden units H', ylab = 'Number of seeds')
  mytitle('Best H on each single split', sub = paste(nseed, 'tuning splits'))
}
nn_seed_plot()
mysavefig('q2_nn_seedH.pdf', nn_seed_plot)


# TUNING THE CUTOFF TAU (same idea as Project 1)
# this will fit one model on a split and return P(Stage 4) for the test patients
# model = 'nn' (needs H and lambda), 'logit', or 'rf' (needs mtry)
q2_probs = function(model, sp, seed, H = NULL, lambda = NULL, mtry = 2){
  if (model == 'nn'){
    net = mynn_train(sp$Ztr, sp$ytr, H, lambda, seed = seed)
    p = mynn_predict(net, sp$Zte, prob = TRUE)
  } else if (model == 'logit'){
    dtr = data.frame(sp$Ztr, yy = sp$ytr)
    m = glm(yy ~ ., data = dtr, family = 'binomial')
    p = predict(m, newdata = data.frame(sp$Zte), type = 'response')
  } else {
    set.seed(seed)
    m = randomForest(sp$Ztr, factor(sp$ytr), ntree = 500, mtry = mtry)
    # share of the 500 trees voting Stage 4
    p = predict(m, sp$Zte, type = 'prob')[, '1']
  }
  return(as.vector(p))
}

# this will find the best tau on each tuning seed (for accuracy and for balanced
# accuracy) and average them over the seeds, as in Project 1
q2_tune_tau = function(model, H = NULL, lambda = NULL, mtry = 2, seeds = 1:500,
                       taus = seq(0.05, 0.95, 0.01)){
  t_acc = c(); t_bacc = c()
  for (s in seeds){
    sp = q2_split(seed = s)
    p = q2_probs(model, sp, s, H, lambda, mtry)
    sc = sapply(taus, function(t) q2_scores(as.integer(p >= t), sp$yte))
    t_acc = c(t_acc, taus[which.max(sc['acc', ])])
    t_bacc = c(t_bacc, taus[which.max(sc['bacc', ])])
  }
  return(c(tau_acc = mean(t_acc), tau_bacc = mean(t_bacc),
           sd_acc = sd(t_acc), sd_bacc = sd(t_bacc)))
}

# this will evaluate a model at several taus on NEW seeds (1001-1500), fitting it
# only once per seed; returns mean and SD of the scores and the summed confusion matrix
q2_eval = function(model, taus, H = NULL, lambda = NULL, mtry = 2, seeds = 1001:1500){
  out = list()
  for (t in 1:length(taus)) out[[t]] = list(sc = c(), conf = q2_conf(c(), c()))
  for (s in seeds){
    sp = q2_split(seed = s)
    p = q2_probs(model, sp, s, H, lambda, mtry)
    for (t in 1:length(taus)){
      yhat = as.integer(p >= taus[t])
      out[[t]]$sc = rbind(out[[t]]$sc, q2_scores(yhat, sp$yte))
      out[[t]]$conf = out[[t]]$conf + q2_conf(yhat, sp$yte)
    }
  }
  res = list()
  for (t in 1:length(taus)){
    res[[t]] = list(tau = taus[t], mean = colMeans(out[[t]]$sc),
                    sd = apply(out[[t]]$sc, 2, sd), conf = out[[t]]$conf)
  }
  names(res) = names(taus)
  return(res)
}

# tau tuning for the two chosen networks
tauNN_acc = q2_tune_tau('nn', H = H_acc, lambda = lam_acc)
tauNN_bacc = q2_tune_tau('nn', H = H_bacc, lambda = lam_bacc)
round(rbind(NN_acc = tauNN_acc, NN_bacc = tauNN_bacc), 3)

# evaluation: accuracy pick at tau = 0.5 and its accuracy tau,
# balanced accuracy pick at tau = 0.5 and its balanced accuracy tau
evNN_acc = q2_eval('nn', c(t0.5 = 0.5, tuned = unname(tauNN_acc['tau_acc'])), H = H_acc, lambda = lam_acc)
evNN_bacc = q2_eval('nn', c(t0.5 = 0.5, tuned = unname(tauNN_bacc['tau_bacc'])), H = H_bacc, lambda = lam_bacc)
saveRDS(list(evNN_acc = evNN_acc, evNN_bacc = evNN_bacc), 'q2_eval_nn.rds')

# NN results table: mean (and SD) over the 500 evaluation splits
nn_tab = rbind(NN_acc_t0.5 = evNN_acc$t0.5$mean, NN_acc_tuned = evNN_acc$tuned$mean,
               NN_bacc_t0.5 = evNN_bacc$t0.5$mean, NN_bacc_tuned = evNN_bacc$tuned$mean)
round(nn_tab, 3)
round(rbind(evNN_acc$t0.5$sd, evNN_acc$tuned$sd, evNN_bacc$t0.5$sd, evNN_bacc$tuned$sd), 3)



#5.2 COMPARISON
# Best Q1 method refit on y_cirr; confusion matrices side by side (myconfusion)
# Compare with the Project 1 Stage 4 sensitivity (0.682)
# (logistic regression = the network with no hidden layer; random forest at Rob's
#  balanced-accuracy pick mtry = 2; both get the same tau tuning and splits as the network)

# if the comparison is already saved, this will load it instead of rerunning (~10 minutes)
if (file.exists('q2_eval_cmp.rds')){
  cm = readRDS('q2_eval_cmp.rds')
  tauLogit = cm$tauLogit; tauRF = cm$tauRF
  evLogit = cm$evLogit; evRF = cm$evRF
} else {
  # tau tuning for the comparison models, seeds 1-500 (RF takes a few minutes)
  tauLogit = q2_tune_tau('logit')
  tauRF = q2_tune_tau('rf', mtry = 2)
  # evaluation on seeds 1001-1500 at tau = 0.5, the accuracy tau and the balanced accuracy tau
  evLogit = q2_eval('logit', c(t0.5 = 0.5, acc = unname(tauLogit['tau_acc']), bacc = unname(tauLogit['tau_bacc'])))
  evRF = q2_eval('rf', c(t0.5 = 0.5, acc = unname(tauRF['tau_acc']), bacc = unname(tauRF['tau_bacc'])), mtry = 2)
  saveRDS(list(tauLogit = tauLogit, tauRF = tauRF, evLogit = evLogit, evRF = evRF), 'q2_eval_cmp.rds')
}
round(rbind(Logit = tauLogit, RF = tauRF), 3)

# full comparison table: mean over the 500 evaluation splits
cmp_tab = rbind(NN_t0.5 = evNN_bacc$t0.5$mean, NN_tuned = evNN_bacc$tuned$mean,
                Logit_t0.5 = evLogit$t0.5$mean, Logit_acc = evLogit$acc$mean, Logit_bacc = evLogit$bacc$mean,
                RF_t0.5 = evRF$t0.5$mean, RF_acc = evRF$acc$mean, RF_bacc = evRF$bacc$mean)
round(cmp_tab, 3)

# split-to-split SD of every row (to judge whether the gaps between models are real)
cmp_sd = rbind(NN_t0.5 = evNN_bacc$t0.5$sd, NN_tuned = evNN_bacc$tuned$sd,
               Logit_t0.5 = evLogit$t0.5$sd, Logit_acc = evLogit$acc$sd, Logit_bacc = evLogit$bacc$sd,
               RF_t0.5 = evRF$t0.5$sd, RF_acc = evRF$acc$sd, RF_bacc = evRF$bacc$sd)
round(cmp_sd, 3)

# confusion matrices side by side, balanced-accuracy tau (summed over the 500 evaluation splits)
evNN_bacc$tuned$conf
evLogit$bacc$conf
evRF$bacc$conf

# confusion matrices as heatmaps, one per model
# (myconfplot wants rows = Predicted and columns = Actual, so q2_conf is transposed with t();
#  per = 500 shows the counts for an average test set instead of the sum over 500 splits)
q2_conf_plot = function(){
  par(mfrow = c(1, 3))
  myconfplot(t(evNN_bacc$tuned$conf), main = 'Neural network', per = 500)
  myconfplot(t(evLogit$bacc$conf), main = 'Logistic regression', per = 500)
  myconfplot(t(evRF$bacc$conf), main = 'Random forest', per = 500)
  par(mfrow = c(1, 1))
}
q2_conf_plot()
mysavefig('q2_conf.pdf', q2_conf_plot, height = 2.6)

# Stage 4 sensitivity of every row against Project 1's accuracy-tuned ridge (0.682)
round(cmp_tab[, 'sens'] - 0.682, 3)