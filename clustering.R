# =============================================================================
# MA685 Project 2 - clustering.R
# Additions to the k-means code in 685_MASTER_Doc.R (myinit, lloyd, mykmeans, ssct).
#
# Use:  source('clustering.R')   (needs 685_MASTER_Doc.R)
# Report: Section 6.1 (k-means), 6.2 (hierarchical)
# Requirements: 4a (own Phase 1 + Phase 2, compared with kmeans(), k justified),
#               4b (agglomerative + divisive, each with a dendrogram)
# =============================================================================


# HANDOFF M2 / C5: k-means++ Phase 1
# What:    first centroid uniform at random; each next centroid drawn with
#          probability proportional to D(x)^2 (squared distance to the nearest
#          centroid chosen so far)
# When:    Phase 1 for mykmeans; then lloyd() for Phase 2; compare with kmeans(nstart = 50)
# Note:    either add a 'kpp' branch to myinit in 685_MASTER_Doc.R or define
#          mykpp_init here and call it from the Q3 script
# Returns: k x p matrix of starting centroids
# AI-assisted: drafting mykpp_init, mykm_best and myelbow
mykpp_init = function(X, k, seed = 3){
  X = as.matrix(X); n = nrow(X)
  set.seed(seed)
  # this will pick the first centroid as one random patient
  C = X[sample(n, 1), , drop = FALSE]
  while (nrow(C) < k){
    # squared distance from every patient to the nearest centroid picked so far
    d2 = apply(X, 1, function(x) min(colSums((t(C) - x)^2)))
    # far-away patients are more likely to be the next centroid
    C = rbind(C, X[sample(n, 1, prob = d2), ])
  }
  rownames(C) = NULL
  return(C)
}

# Function: mykm_best
# What:    our own k-means (Phase 1 k-means++ + Phase 2 lloyd) from nstart starts,
#          keeping the run with the smallest SSCT (lloyd only finds a LOCAL minimum)
# When:    every k-means fit in Q3, so ours is run the same way as kmeans(nstart = 50)
# Returns: list(lab, C, iter, ssct, sizes) of the best run
mykm_best = function(X, k, nstart = 50){
  X = as.matrix(X)
  # with one cluster every patient is in it, so SSCT is the total sum of squares
  if (k == 1){
    lab = rep(1, nrow(X))
    return(list(lab = lab, C = matrix(colMeans(X), 1), iter = 0, ssct = ssct(X, lab),
                sizes = table(lab)))
  }
  best = NULL
  for (s in 1:nstart){
    fit = lloyd(X, mykpp_init(X, k, seed = s))
    # a run that ends with an empty cluster is skipped
    if (length(unique(fit$lab)) < k) next
    fit$ssct = ssct(X, fit$lab)
    fit$sizes = sort(table(fit$lab), decreasing = TRUE)
    if (is.null(best) || fit$ssct < best$ssct) best = fit
  }
  return(best)
}


# HANDOFF M8: myelbow
# What:    SSCT for k = 1..kmax using mykmeans, with a base-R elbow plot
# When:    choosing the number of clusters (Section 8.1)
# Returns: vector of SSCT values (and draws the plot)
# ss: SSCT values from an earlier call, so the plot can be redrawn (or saved) without
#     running k-means again
myelbow = function(X, kmax = 10, nstart = 50, plot = TRUE, ss = NULL){
  if (is.null(ss)){
    ss = c()
    for (k in 1:kmax) ss = c(ss, mykm_best(X, k, nstart)$ssct)
    names(ss) = 1:kmax
  }
  if (plot){
    op = mytheme(); on.exit(par(op))
    plot(1:kmax, ss, type = 'n', xlab = 'Number of clusters k', ylab = 'SSCT', xaxt = 'n')
    axis(1, at = 1:kmax)
    mygrid()
    lines(1:kmax, ss, type = 'b', pch = 16, col = col_ink, lwd = 1.5)
    mytitle('Elbow plot, own k-means', sub = paste(nstart, 'k-means++ starts per k'))
  }
  return(ss)
}

# Function: mypurity
# What:    purity = (1/n) * sum over clusters of the count of the most common stage in it.
#          1 = every cluster holds one stage; the floor is the largest stage's share
# When:    comparing any clustering with y_stage (Section 8.3)
# Returns: number
mypurity = function(cl, y){
  tab = table(cl, y)
  return(sum(apply(tab, 1, max))/length(y))
}
