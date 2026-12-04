# =============================================================================
# MA685 Project 2 - q1_stage_main.R
# Q1: Predicting histologic stage (4 classes). Report Section 4.
# =============================================================================

#IMPORTS
source('685_MASTER_Doc.R')
source('plot_style.R')
source('util_metrics.R')
source('hyper_param.R')
source('mc_bs.R')
source('data_prep.R')
library(rpart)
library(randomForest)
library(e1071)


#CLASS COUNTS AND WEIGHTS (Report Section 3)
table(y_stage)
# TODO: myclassweights(y_stage)


#4.2 K-NEAREST NEIGHBORS
# Euclidean distance on predictors z-scored with the training split (mystdsplit)
# Tune k in seq(1, 25, 2) with mytune_seeds; plain vote vs. class-weighted vote
# TODO


#4.3 DECISION TREE AND RANDOM FOREST
# Gini impurity at the root node by hand: gini(y_stage)
# Tree: rpart(..., method = 'class'), tune cp (or maxdepth)
# RF:   randomForest, tune mtry; ntree large, check plot(rf) (OOB error plot)
#       imbalance: classwt vs. strata / sampsize; importance vs. Project 1 LDA (mylda)
# TODO


#4.4 SOFT-MARGIN SVM
# Tune cost in 10^(-2:2) (and gamma for the radial kernel)
# One-vs-one: svm() default (myovo_votes to illustrate)
# One-vs-rest: mysvm_ovr with an EXPLICIT predictor formula (HANDOFF C2)
# TODO


#4.5 CLASSIFIER COMPARISON
# myeval_seeds on seeds 1001-1500 for each best model; myconfusion tables
# Bootstrap CI for the accuracy gap vs. Project 1 (myboot + mc_bs.R statfun)
# TODO
