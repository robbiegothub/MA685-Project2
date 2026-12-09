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

# weights start small and different from each other so the hidden units learn different things
mynn_init = function(p, H, seed = 1){
  set.seed(seed)
  net = list(W1 = matrix(runif(p*H, -0.5, 0.5), p, H),   # p x H input -> hidden weights
             b1 = rep(0, H),                             # one bias per hidden unit
             W2 = matrix(runif(H, -0.5, 0.5), H, 1),     # H x 1 hidden -> output weights
             b2 = 0)                                     # output bias
  return(net)
}


# HANDOFF M1: mynn_forward
# What:    forward pass; keeps the hidden activations for backprop
# Returns: list(A, yhat)

mynn_forward = function(X, net){
  n = nrow(X)
  # rep adds b1 to every row
  A = mylogistic(X %*% net$W1 + rep(net$b1, each = n))   # n x H hidden outputs
  yhat = mylogistic(A %*% net$W2 + net$b2)               # n x 1 probabilities
  return(list(A = A, yhat = as.vector(yhat)))
}


# ADDED
#returns a number 
mynn_loss = function(X, y, net, lambda){
  yhat = mynn_forward(X, net)$yhat
  # this keeps log() away from log(0)
  yhat = pmin(pmax(yhat, 1e-12), 1 - 1e-12)
  ce = -mean(y*log(yhat) + (1 - y)*log(1 - yhat))
  return(ce + (lambda/2)*(sum(net$W1^2) + sum(net$W2^2)))
}


# ADDED 
# returns list of grads with same shape 
mynn_backward = function(X, y, net, lambda){
  fw = mynn_forward(X, net)
  n = nrow(X)
  d2 = matrix((fw$yhat - y)/n, n, 1)                     # n x 1
  d1 = (d2 %*% t(net$W2)) * fw$A * (1 - fw$A)            # n x H
  grad = list(W1 = t(X) %*% d1 + lambda*net$W1,          # p x H
              b1 = colSums(d1),
              W2 = t(fw$A) %*% d2 + lambda*net$W2,       # H x 1
              b2 = sum(d2))
  return(grad)
}



# HANDOFF M1: mynn_train
# What:    gradient descent on the decayed cross-entropy loss with our own gradients:
#          d2 = yhat - y;  dW2 = A'd2/n + lambda W2
#          d1 = (d2 W2') * A(1 - A);  dW1 = X'd1/n + lambda W1
# When:    fitting at one (H, lambda); called inside mytune_seeds
# Returns: list(net, loss (per epoch))

# returns net with the loss stored in net$loss, so mynn_predict can take it directly 
# trace = TRUE fills in the loss for the convergence plot
mynn_train = function(X, y, H, lambda, eta = 0.5, epochs = 2000, seed = 1, trace = FALSE){
  X = as.matrix(X)
  net = mynn_init(ncol(X), H, seed)
  loss = if (trace) numeric(epochs) else NULL
  for (t in 1:epochs){
    # every epoch: weight = weight - eta * gradient
    g = mynn_backward(X, y, net, lambda)
    net$W1 = net$W1 - eta*g$W1
    net$b1 = net$b1 - eta*g$b1
    net$W2 = net$W2 - eta*g$W2
    net$b2 = net$b2 - eta*g$b2
    if (trace) loss[t] = mynn_loss(X, y, net, lambda)
  }
  net$loss = loss
  return(net)
}


# HANDOFF M1: mynn_predict
# What:    class '4' if yhat >= tau, else '1-3' (tau is TUNED, not fixed at 0.5)
# Returns: factor with levels c('1-3', '4')
#  prob = TRUE returns the probabilities instead, for tuning tau)
mynn_predict = function(net, X, tau = 0.5, prob = FALSE){
  p = mynn_forward(as.matrix(X), net)$yhat
  if (prob) return(p)
  return(as.integer(p >= tau))
} 


# ADDED 
# returns LAD, should be small ~1e-8
mynn_gradcheck = function(X, y, H, lambda, h = 1e-5, seed = 1){
  X = as.matrix(X)
  net = mynn_init(ncol(X), H, seed)
  g = unlist(mynn_backward(X, y, net, lambda))
  parts = c('W1', 'b1', 'W2', 'b2')
  v = unlist(net[parts])
  # this will put a long vector of weights back into the net's shapes
  refill = function(v){
    out = net; pos = 0
    for (nm in parts){
      k = length(net[[nm]])
      out[[nm]][] = v[pos + 1:k]; pos = pos + k
    }
    out
  }
  num = sapply(seq_along(v), function(i){
    up = v; dn = v; up[i] = up[i] + h; dn[i] = dn[i] - h
    (mynn_loss(X, y, refill(up), lambda) - mynn_loss(X, y, refill(dn), lambda))/(2*h)
  })
  return(max(abs(num - g)))
}

