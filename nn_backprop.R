# =============================================================================
# MA685 Project 2 - nn_backprop.R
# One-hidden-layer neural network in base R with our own backpropagation.
#
# Use:  source('nn_backprop.R')   (needs mylogistic from 685_MASTER_Doc.R)
# Report: Section 5.1 (Q2: Stage 4 vs. Stages 1-3)
# Requirement: 2d (own backprop, binary label, tune hidden units and weight decay)
#
# Model:  A = sigmoid(X W1 + b1)   (n x H),   yhat = sigmoid(A W2 + b2)
# Loss:   cross-entropy + (lambda/2) * (||W1||^2 + ||W2||^2)   <- displayed LaTeX equation
# Inputs must be standardized with training statistics (mytune_seeds does this).
#
# Team decision (2026-12-04): NO weighted loss. The class imbalance (94 vs. 182) is
# handled by tuning the cutoff tau instead: predict Stage 4 when yhat >= tau.
# Tuning grid: expand.grid(tau = ..., H = 1:10, lambda = ...). The fitpred wrapper
# (fp_nn, classifiers.R) must train ONCE per (H, lambda, split) and reuse that
# network for every tau, so tau adds no training time.
# =============================================================================


# HANDOFF M1: mynn_init
# What:    small random starting weights W1 (p x H), b1, W2 (H x 1), b2, with set.seed(seed)
# Returns: list(W1, b1, W2, b2)
# TODO


# HANDOFF M1: mynn_forward
# What:    forward pass; keeps the hidden activations for backprop
# Returns: list(A, yhat)
# TODO


# HANDOFF M1: mynn_train
# What:    gradient descent on the decayed cross-entropy loss with our own gradients:
#          d2 = yhat - y;  dW2 = A'd2/n + lambda W2
#          d1 = (d2 W2') * A(1 - A);  dW1 = X'd1/n + lambda W1
# When:    fitting at one (H, lambda); called inside mytune_seeds
# Returns: list(net, loss (per epoch))
# TODO


# HANDOFF M1: mynn_predict
# What:    class '4' if yhat >= tau, else '1-3' (tau is TUNED, not fixed at 0.5)
# Returns: factor with levels c('1-3', '4')
# TODO
