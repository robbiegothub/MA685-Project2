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


#5.1 NEURAL NETWORK (own backpropagation)
# Standardize with mystdsplit; tune H in 1:10 and lambda on a log grid
# with mytune_seeds; option: tune on accuracy vs. Stage 4 sensitivity
# TODO


#5.2 COMPARISON
# Best Q1 method refit on y_cirr; confusion matrices side by side (myconfusion)
# Compare with the Project 1 Stage 4 sensitivity (0.682)
# TODO
