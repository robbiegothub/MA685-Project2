# =============================================================================
# MA685 Project 2 - q2_cirrhosis_main.R
# Q2: Flagging cirrhosis (Stage 4 vs. Stages 1-3). Report Section 5.
# =============================================================================

#IMPORTS
source('685_MASTER_Doc.R')
source('plot_style.R')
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
plot(net1$loss, type = 'l', lwd = 2, xlab = 'Epoch', ylab = 'Training loss',
     main = 'Gradient Descent Convergence (H = 3, lambda = 0.01)')
pdf('q2_nn_loss.pdf', width = 7, height = 4.5)
plot(net1$loss, type = 'l', lwd = 2, xlab = 'Epoch', ylab = 'Training loss',
     main = 'Gradient Descent Convergence (H = 3, lambda = 0.01)')
dev.off()


# TUNING H AND LAMBDA (cutoff 0.5), SEEDS 1-500
Hs = 1:10
lams = c(0, 1e-4, 1e-3, 1e-2, 1e-1)
nseed = 500

# this will hold the test accuracy and balanced accuracy for every H x lambda x seed
acc = array(NA, c(length(Hs), length(lams), nseed), dimnames = list(H = Hs, lambda = lams, seed = 1:nseed))
bacc = acc

# 50 settings x 500 seeds, takes about an hour (try nseed = 20 first)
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
Sys.time() - t0
# saving so we never have to rerun the loop; to reload: tn = readRDS('q2_tune.rds')
saveRDS(list(acc = acc, bacc = bacc), 'q2_tune.rds')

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
nn_tune_plot = function(){
  par(mfrow = c(1, 2), oma = c(2.5, 0, 0, 0))
  matplot(Hs, macc, type = 'b', pch = 1:5, lty = 1:5, col = 1:5,
          xlab = 'Hidden units H', ylab = 'Mean test accuracy', main = 'Accuracy')
  matplot(Hs, mbacc, type = 'b', pch = 1:5, lty = 1:5, col = 1:5,
          xlab = 'Hidden units H', ylab = 'Mean balanced accuracy', main = 'Balanced Accuracy')
  # this will draw one legend under both panels
  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  plot.new()
  legend('bottom', legend = paste('lambda =', lams), pch = 1:5, lty = 1:5, col = 1:5,
         horiz = TRUE, bty = 'n', cex = 0.85)
  par(mfrow = c(1, 1))
}
nn_tune_plot()
pdf('q2_nn_tune.pdf', width = 10, height = 4.5); nn_tune_plot(); dev.off()

# per-seed winners plot
barplot(table(factor(seedH, levels = Hs)), xlab = 'Hidden units H',
        ylab = 'Number of seeds', main = 'Best H on Each Single Split')
pdf('q2_nn_seedH.pdf', width = 7, height = 4.5)
barplot(table(factor(seedH, levels = Hs)), xlab = 'Hidden units H',
        ylab = 'Number of seeds', main = 'Best H on Each Single Split')
dev.off()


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
# TODO
