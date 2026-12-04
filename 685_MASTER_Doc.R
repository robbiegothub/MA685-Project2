# =============================================================================
# MA 685 - Applied Statistical Analysis
# This is where all my functions relating to the course will be built
# Raul Valles
#
# How to use:   source('685.Func.R')   (put this file in your working directory)
#
# The functions are in lecture order. Each one has a short header:
#   What    - what the function does
#   When    - when it can or should be used in a modeling / analysis workflow
#   Returns - what comes back
#
# Packages some functions need (only loaded inside the function that uses them):
#   nnet (multinom), e1071 (svm, tune), CVXR (lasso / LAD fits)
#
# Typical analysis workflow these functions follow:
#   1. Describe the data .............. mysummary, mymaha, mymahaqq
#   2. Check assumptions .............. myppkl_nstat (normality), mybox (equal covariance)
#   3. Test means ..................... myelementci, myonesample, mytwosample_*, mymanova
#   4. Model ........................... mymmlr, glm / multinom, myridge, mypenfit
#   5. Pick variables / tune ......... myallmodels, mymodeltable, mytautune, myridge_rmse
#   6. Reduce dimension .............. mypca, mylda, myfastica, myisomap
#   7. Classify / cluster ............ knn_classify, best_split, svm helpers, mykmeans,
#                                       myagglom, mydivisive
#   8. Quantify uncertainty .......... myboot, mygini_mc
# =============================================================================


# =============================================================================
# LECTURES 1-3: Describing a multivariate sample and element-wise mean testing
# =============================================================================

# Function 1: mysummary
# What:    mean vector (xbar) and sample covariance matrix (sighat_x, divides by n-1)
# When:    first step on any multivariate sample; almost every other function needs these
# Returns: list(xbar, sighat_x)
mysummary = function(X){
  X = as.matrix(X)
  xbar = colMeans(X)
  sighat_x = cov(X)           # divides by n-1
  return(list(xbar = xbar, sighat_x = sighat_x))
}

# Function 1a: mytotvar
# What:    total variance V^T = tr(Sigma) and generalized variance V^G = det(Sigma)
# When:    one-number summaries of how spread out a multivariate sample is
#          (V^T for standardized data is always d)
# Returns: c(VT, VG)
mytotvar = function(X){
  S = cov(as.matrix(X))
  return(c(VT = sum(diag(S)), VG = det(S)))
}

# Function 2: myfwer
# What:    familywise Type I error rate of d independent tests, each run at alpha
#          alpha_fw = 1 - (1 - alpha)^d
# When:    to see how fast the chance of at least one false rejection grows when you
#          test d variables one at a time (why we need Bonferroni / simultaneous / T^2)
# Returns: alpha_fw
myfwer = function(alpha, d){
  return(1 - (1 - alpha)^d)
}

# Function 3: myelementci
# What:    element-wise confidence intervals for each mean, xbar_k -/+ M * s_k/sqrt(n),
#          with the critical-value multiplier M from one of the 4 lecture strategies:
#            1 = classical      t with alpha/2 per tail
#            2 = familywise     t with alpha_fw/2 per tail
#            3 = Bonferroni     t with alpha_fw/(2d) per tail
#            4 = simultaneous   sqrt( d(n-1)/(n-d) * F ) with alpha_fw/d in the F tail
#          alpha_fw defaults to 1 - (1 - alpha)^d (Lecture 2); pass afw to set it yourself
# When:    element-wise test of H0: mu = mu0; reject H0 if ANY mu0_k falls outside its CI.
#          Use when you want a per-variable answer; for one joint answer use myonesample
# Returns: data frame of lower, upper, mu0 and reject (TRUE/FALSE), plus M
myelementci = function(X, mu0, alpha = 0.05, strategy = 1, afw = NULL){
  X = as.matrix(X)
  n = nrow(X); d = ncol(X)
  xbar = colMeans(X); s = apply(X, 2, sd)
  if (is.null(afw)) afw = myfwer(alpha, d)
  # this will pick the critical-value multiplier for the chosen strategy
  M = switch(as.character(strategy),
             '1' = qt(1 - alpha/2, n - 1),
             '2' = qt(1 - afw/2, n - 1),
             '3' = qt(1 - afw/(2*d), n - 1),
             '4' = sqrt(d*(n - 1)/(n - d)*qf(1 - afw/d, d, n - d)))
  eps = M*s/sqrt(n)
  out = data.frame(xbar = xbar, lower = xbar - eps, upper = xbar + eps, mu0 = mu0,
                   reject = (mu0 < xbar - eps) | (mu0 > xbar + eps))
  return(list(ci = out, M = M, reject_H0 = any(out$reject)))
}


# =============================================================================
# LECTURES 3-5: Multivariate normality (Mahalanobis QQ, whitening, PPKL test)
# =============================================================================

# Function 4: mymaha
# What:    NON-squared Mahalanobis distances d_M(x_k, xbar) w.r.t. sighat_x
# When:    spotting multivariate outliers; input to the Mahalanobis QQ plots
# Returns: vector of n distances
mymaha = function(X){
  X = as.matrix(X)
  s = mysummary(X)
  D2 = mahalanobis(X, center = s$xbar, cov = s$sighat_x)   # squared distances
  return(sqrt(D2))
}

# Function 4a: mymahaqq
# What:    QQ plot of sorted NON-squared Mahalanobis distances against
#          sqrt( (1 - 1/n) * chi-square_d quantiles ) at Weibull positions k/(n+1)
# When:    quick visual (qualitative) check of multivariate normality;
#          points near the red line = consistent with multivariate normal
# Returns: (invisibly) the ideal and sample quantiles
mymahaqq = function(X){
  X = as.matrix(X)
  n = nrow(X); d = ncol(X)
  m = sort(mymaha(X))
  m2qq_ideal = (1 - 1/n) * qchisq((1:n)/(n+1), df = d, lower.tail = TRUE)
  plot(sqrt(m2qq_ideal), m,
       xlab = "Ideal quantiles (sqrt)", ylab = "Sorted Mahalanobis distances",
       main = "Non-squared QQ plot")
  abline(0, 1, col = "red")
  invisible(cbind(ideal = sqrt(m2qq_ideal), sample = m))
}

# Function 4b: mymaha2qq
# What:    same comparison for the SQUARED Mahalanobis distances vs chi-square quantiles
# When:    same as mymahaqq; the squared version spreads out the upper tail more
# Returns: (invisibly) the ideal and sample quantiles
mymaha2qq = function(X){
  X = as.matrix(X)
  n = nrow(X); d = ncol(X)
  m2 = sort(mymaha(X)^2)
  m2qq_ideal = (1 - 1/n) * qchisq((1:n)/(n+1), df = d, lower.tail = TRUE)
  plot(m2qq_ideal, m2,
       xlab = "Ideal chi-square quantiles",
       ylab = "Sorted squared Mahalanobis distances",
       main = "Squared QQ plot")
  abline(0, 1, col = "red")
  invisible(cbind(ideal = m2qq_ideal, sample = m2))
}

# Function 5: whiten
# What:    centres X and removes its covariance with the Cholesky factor:
#          Wx = (X - xbar) %*% solve(chol(sighat_x)), so cov(Wx) = I
# When:    before projection pursuit (PPKL). Do NOT whiten before PCA
#          (every eigenvalue becomes 1 and there is no direction of largest variance)
# Returns: whitened n x d matrix
whiten = function(X){
  X = as.matrix(X)
  Sig_hatx = cov(X)
  xbar = colMeans(X)
  Xc = sweep(X, 2, xbar, '-')
  Wx = Xc %*% solve(chol(Sig_hatx))
  return(Wx)
}

# Function 6: rsphere
# What:    m random unit vectors in R^d (uniform on the unit sphere)
# When:    projection directions for PPKL; call set.seed(...) right before it
# Returns: m x d matrix, one unit vector per row
rsphere = function(m, d){
  V = matrix(rnorm(m*d), m, d)
  return(V/sqrt(rowSums(V^2)))
}

# Function 7: myppkld
# What:    projects whitened data onto m random directions and computes the empirical
#          KL divergence of each projection from N(0,1) (Weibull positions, spacing
#          estimate of the density)
# When:    building block of the PPKL normality test (use myppkl_nstat for the statistic)
# Returns: list(V = directions, P = sorted projections, kl = m KL values, kl_sums)
myppkld = function(Wx, m = 10000){
  Wx = as.matrix(Wx)
  n = nrow(Wx); d = ncol(Wx)
  pvec = rsphere(m, d)
  pWx = Wx %*% t(pvec)
  pWx = apply(pWx, 2, sort)

  Fx = (1:n)/(n+1)
  qx_ideal = dnorm(qnorm(Fx))
  KL_values = c()

  for (k in 1:m){
    px_approx = 0*qx_ideal
    px_approx[1:(n-1)] = (1/(n+1))/(pWx[2:n, k] - pWx[1:(n-1), k])
    px_approx[n] = (1/(n+1))/(pWx[n, k] - pWx[n-1, k])
    KL_values = c(KL_values, mean(log(px_approx/qx_ideal)))
  }
  invisible(list(V = pvec, P = pWx, kl = KL_values, kl_sums = sum(KL_values)))
}

# Function 7a: myppkl_nstat
# What:    the PPKL test statistic  N_stat = (1/m) * sum_k ln(1 + KL_k)
#          for a GIVEN set of projection vectors pvec (so data and simulations use the
#          same directions). whiten = TRUE whitens X first
# When:    quantitative test of H0: the sample is multivariate normal (an assumption of
#          T^2, Box, MANOVA and MMLR inference). Larger N_stat = less normal
# Returns: list(nstat, kl)
myppkl_nstat = function(X, pvec, whiten = TRUE){
  X = as.matrix(X)
  Wx = if (whiten) whiten(X) else X
  n = nrow(Wx)
  pWx = apply(Wx %*% t(pvec), 2, sort)
  Fx = (1:n)/(n+1)
  qx_ideal = dnorm(qnorm(Fx))
  # this will compute every KL value at once (same spacing estimate as myppkld)
  sp = rbind(pWx[2:n, , drop = FALSE] - pWx[1:(n-1), , drop = FALSE],
             pWx[n, ] - pWx[n-1, ])
  px_approx = (1/(n+1))/sp
  kl = colMeans(log(px_approx/qx_ideal))
  return(list(nstat = mean(log(1 + kl)), kl = kl))
}

# Function 7b: myppkl_mc
# What:    Monte-Carlo null distribution of N_stat: simulates nmc samples of size n
#          from N_d(0, I) with base rnorm (no mvtnorm), using the same pvec
# When:    to get N_crit and a p-value for the PPKL test (reject H0 if N_stat > N_crit)
# Returns: list(nsim, N_crit, pval) (pval only if nstat is supplied)
myppkl_mc = function(n, d, pvec, nmc = 250, alpha = 0.05, seed = 2026, nstat = NULL){
  set.seed(seed)
  nsim = c()
  for (k in 1:nmc){
    S = matrix(rnorm(n*d), n, d)
    nsim = c(nsim, myppkl_nstat(S, pvec, whiten = TRUE)$nstat)
  }
  N_crit = quantile(nsim, 1 - alpha)
  pval = if (is.null(nstat)) NA else sum(c(nstat, nsim) >= nstat)/(1 + nmc)
  return(list(nsim = nsim, N_crit = N_crit, pval = pval))
}


# =============================================================================
# LECTURE 6: One-sample T^2 test and equality of variances / covariances
# =============================================================================

# Function 8: myonesample
# What:    one-sample Hotelling T^2 for H0: mu = mu0 (sigma unknown), and its exact F
#          F_stat = (n-d)/(d(n-1)) * T^2 ~ F(d, n-d)
# When:    ONE joint test of a whole mean vector (instead of d separate t tests).
#          Assumes independent observations and multivariate normality (myppkl_nstat)
# Returns: list(T2, Fstat, df, pval)
myonesample = function(X, mu0){
  X = as.matrix(X)
  n = nrow(X); d = ncol(X)
  s = mysummary(X)
  dif = s$xbar - mu0
  T2 = as.numeric(t(dif) %*% solve(s$sighat_x/n) %*% dif)
  Fstat = (n - d)/(d*(n - 1))*T2
  pval = pf(Fstat, d, n - d, lower.tail = FALSE)
  return(list(T2 = T2, Fstat = Fstat, df = c(d, n - d), pval = pval))
}

# Function 9: myvartest
# What:    two-sample F test of H0: sigma1^2 = sigma2^2 (two-sided, F = s1^2/s2^2)
# When:    d = 1, g = 2: decides pooled vs unpooled (Welch) two-sample t test.
#          Sensitive to non-normality
# Returns: list(Fstat, df, pval)
myvartest = function(x1, x2){
  Fstat = var(x1)/var(x2)
  df = c(length(x1) - 1, length(x2) - 1)
  pval = 2*min(pf(Fstat, df[1], df[2]), pf(Fstat, df[1], df[2], lower.tail = FALSE))
  return(list(Fstat = Fstat, df = df, pval = pval))
}

# Function 10: mybartlett
# What:    Bartlett test of H0: sigma_1^2 = ... = sigma_g^2 (d = 1, any g)
# When:    equal-variance check before a one-way ANOVA with g >= 3 groups
# Returns: list(Bastat, df, pval)
mybartlett = function(x, group){
  xs = split(x, group)
  g = length(xs)
  nuj = sapply(xs, length) - 1
  nu = sum(nuj)
  s2 = sapply(xs, var)
  s2p = sum(nuj*s2)/nu
  num = nu*log(s2p) - sum(nuj*log(s2))
  den = 1 + (sum(1/nuj) - 1/nu)/(3*(g - 1))
  Bastat = num/den
  return(list(Bastat = Bastat, df = g - 1,
              pval = pchisq(Bastat, g - 1, lower.tail = FALSE)))
}

# Function 11: mybox
# What:    Box test of H0: Sigma_1 = ... = Sigma_g (d >= 2), with the three multipliers
#          'original' (c_o), 'simplified' (c_s) and 'second' (second-order, c_f)
#          Bo = c * [ nu*ln det(Sp) - sum nu_j ln det(S_j) ] ~ chi-square(d(d+1)(g-1)/2)
# When:    before a two-sample mean test (pooled vs unpooled) and before MANOVA / LDA
#          (equal covariances is an assumption). Very sensitive to non-normality and
#          large n; a rejection means "look at the S_j side by side"
# Returns: list(Bostat, c, df, pval, Sp, Sj)
mybox = function(X, group, type = 'original'){
  X = as.matrix(X)
  d = ncol(X)
  Xs = split(as.data.frame(X), group)
  g = length(Xs)
  nuj = sapply(Xs, nrow) - 1
  nu = sum(nuj)
  Sj = lapply(Xs, function(df) cov(as.matrix(df)))
  Sp = Reduce('+', Map(function(S, v) v*S, Sj, nuj))/nu
  M = nu*log(det(Sp)) - sum(nuj*sapply(Sj, function(S) log(det(S))))
  nuBo = d*(d + 1)*(g - 1)/2
  # this will build the three multipliers from the lecture
  co = 1 - (2*d^2 + 3*d - 1)/(6*(d + 1)*(g - 1))*(sum(1/nuj) - 1/nu)
  cs = 1 - (sum(1/nuj) - 1/nu)
  cf = co - nuBo/(nuBo + 2)*abs((d - 1)*(d + 2)/(6*(g - 1))*(sum(1/nuj^2) - 1/nu^2) - (1 - co)^2)
  cc = switch(type, original = co, simplified = cs, second = cf)
  Bostat = cc*M
  return(list(Bostat = Bostat, c = cc, df = nuBo,
              pval = pchisq(Bostat, nuBo, lower.tail = FALSE), Sp = Sp, Sj = Sj))
}


# =============================================================================
# LECTURE 7: Two-sample mean vector tests (pooled and unpooled)
# =============================================================================

# Function 12: mytwosample_pooled
# What:    two-sample Hotelling T^2 with pooled covariance (Case I) and its exact F
#          F = (n1+n2-1-d)/(d(n1+n2-2)) * T^2 ~ F(d, n1+n2-1-d)
# When:    H0: mu1 = mu2 when Box does NOT reject equal covariances.
#          Report the F form (the chi-square form is too liberal at realistic n)
# Returns: list(T2, Fstat, df, pval, Sp)
mytwosample_pooled = function(X1, X2){
  X1 = as.matrix(X1); X2 = as.matrix(X2)
  n1 = nrow(X1); n2 = nrow(X2); d = ncol(X1)
  xD = colMeans(X1) - colMeans(X2)
  Sp = ((n1 - 1)*cov(X1) + (n2 - 1)*cov(X2))/(n1 + n2 - 2)
  T2 = as.numeric(t(xD) %*% solve(Sp*(1/n1 + 1/n2)) %*% xD)
  Fstat = (n1 + n2 - 1 - d)/(d*(n1 + n2 - 2))*T2
  df = c(d, n1 + n2 - 1 - d)
  return(list(T2 = T2, Fstat = Fstat, df = df,
              pval = pf(Fstat, df[1], df[2], lower.tail = FALSE), Sp = Sp))
}

# Function 13: mytwosample_unpooled
# What:    two-sample T^2 with unpooled covariance (Case II, multivariate Behrens-Fisher)
#          T^2 = xD' (S1/n1 + S2/n2)^-1 xD, F = (nu-d+1)/(nu*d) * T^2 ~ F(d, nu-d+1)
#          nu from 'KY' (Krishnamoorthy-Yu, recommended), 'Yao', or 'NvdM' (Nel-van der Merwe)
# When:    H0: mu1 = mu2 when Box rejects equal covariances. Report KY
# Returns: list(T2, nu, Fstat, df, pval)
mytwosample_unpooled = function(X1, X2, df = 'KY'){
  X1 = as.matrix(X1); X2 = as.matrix(X2)
  n1 = nrow(X1); n2 = nrow(X2); d = ncol(X1)
  xD = colMeans(X1) - colMeans(X2)
  St1 = cov(X1)/n1; St2 = cov(X2)/n2
  Su = St1 + St2
  Sui = solve(Su)
  T2 = as.numeric(t(xD) %*% Sui %*% xD)
  tr = function(A) sum(diag(A))
  if (df == 'KY'){
    den = sum(sapply(list(list(St1, n1), list(St2, n2)), function(z)
      (tr((z[[1]] %*% Sui) %*% (z[[1]] %*% Sui)) + tr(z[[1]] %*% Sui)^2)/(z[[2]] - 1)))
    nu = (d + d^2)/den
  } else if (df == 'NvdM'){
    den = sum(sapply(list(list(St1, n1), list(St2, n2)), function(z)
      (tr(z[[1]] %*% z[[1]]) + tr(z[[1]])^2)/(z[[2]] - 1)))
    nu = (tr(Su %*% Su) + tr(Su)^2)/den
  } else {   # Yao
    den = sum(sapply(list(list(St1, n1), list(St2, n2)), function(z)
      (as.numeric(t(xD) %*% Sui %*% z[[1]] %*% Sui %*% xD))^2/(z[[2]] - 1)))
    nu = T2^2/den
  }
  Fstat = (nu - d + 1)/(nu*d)*T2
  return(list(T2 = T2, nu = nu, Fstat = Fstat, df = c(d, nu - d + 1),
              pval = pf(Fstat, d, nu - d + 1, lower.tail = FALSE)))
}


# =============================================================================
# LECTURE 8 (and 10): MANOVA, the four test statistics, vec and Kronecker
# =============================================================================

# Function 14: myscatter
# What:    within-class (SSE), between-class (SSM) and total (SST) scatter matrices
#          SST = SSE + SSM; also the class means and sizes
# When:    MANOVA and LDA both start here
# Returns: list(SSE, SSM, SST, xbarc, nj)
myscatter = function(X, group){
  X = as.data.frame(X)
  Xs = split(X, group)
  xbarc = sapply(Xs, colMeans)
  Sj = lapply(Xs, function(df) {
    M = as.matrix(df)
    Xc = sweep(M, 2, colMeans(M), '-')
    t(Xc) %*% Xc
  })
  SSE = Reduce('+', Sj)
  nj = sapply(Xs, nrow)
  xbar = colMeans(X)
  D = sweep(xbarc, 1, xbar, '-')
  SSM = D %*% diag(nj) %*% t(D)
  Xc = sweep(as.matrix(X), 2, xbar, '-')
  SST = t(Xc) %*% Xc
  return(list(SSE = SSE, SSM = SSM, SST = SST, xbarc = xbarc, nj = nj))
}

# Function 15: mymvtests
# What:    the four multivariate test statistics (Roy, Hotelling-Lawley, Pillai, Wilks)
#          and their F / chi-square approximations, from SSE, SSM and SST
#          g = number of groups (MANOVA) or p + 1 (multivariate regression)
#          nuE = n - g (MANOVA) or n - p - 1 (regression)
# When:    called by mymanova and mymmlr. Report Wilks unless you have a reason:
#          Roy - one-dimensional separation (liberal: a screen, not a finding)
#          HL  - unequal group sizes;  Pillai - equal sizes or shaky assumptions
# Returns: data frame of statistic, F (or chi-square), df1, df2, p-value
mymvtests = function(SSE, SSM, SST, n, d, g){
  nuE = n - g
  lam = Re(eigen(solve(SSE) %*% SSM)$values)
  s = min(d, g - 1)
  # Roy
  Ro = max(lam); r = max(d, g - 1)
  Fro = (nuE - r + (g - 1))/r*Ro
  # Hotelling-Lawley
  HL = sum(diag(solve(SSE) %*% SSM))
  m = (abs(d - (g - 1)) - 1)/2; nst = (n - g - d - 1)/2
  Fhl = 2*(s*nst + 1)/(s^2*(2*m + s + 1))*HL
  # Pillai
  Pi = sum(diag(solve(SST) %*% SSM))
  Fpi = (2*nst + s + 1)/(2*m + s + 1)*Pi/(s - Pi)
  # Wilks: Bartlett chi-square and Rao F
  Lambda = det(SSE)/det(SST)
  w = n - 1 - (d + g)/2
  W = w*log(det(SST)/det(SSE))
  tt = if (d^2 + (g - 1)^2 - 5 > 0) sqrt((d^2*(g - 1)^2 - 4)/(d^2 + (g - 1)^2 - 5)) else 1
  nu2 = w*tt - (d*(g - 1) - 2)/2
  Wm = (Lambda^(-1/tt) - 1)*nu2/(d*(g - 1))
  out = data.frame(
    stat = c(Ro, HL, Pi, Lambda, Lambda),
    approx = c(Fro, Fhl, Fpi, W, Wm),
    df1 = c(r, d*(g - 1), d*(g - 1), d*(g - 1), d*(g - 1)),
    df2 = c(nuE - r + g - 1, 2*(s*nst + 1), s*(2*nst + s + 1), NA, nu2),
    row.names = c('Roy', 'Hotelling-Lawley', 'Pillai', 'Wilks (chi-sq)', 'Wilks (Rao F)'))
  out$pval = ifelse(is.na(out$df2), pchisq(out$approx, out$df1, lower.tail = FALSE),
                    pf(out$approx, out$df1, out$df2, lower.tail = FALSE))
  return(list(tests = out, eigenvalues = lam[1:s]))
}

# Function 16: mymanova
# What:    one-way MANOVA of H0: mu_1 = ... = mu_g
# When:    comparing g >= 3 groups on d responses at once (one test, uses correlations,
#          controls the familywise error). Check first: multivariate normality per group
#          (myppkl_nstat) and equal covariances (mybox)
# Returns: list(tests, eigenvalues, SSE, SSM, SST)
mymanova = function(X, group){
  X = as.matrix(X)
  n = nrow(X); d = ncol(X); g = length(unique(group))
  sc = myscatter(X, group)
  mt = mymvtests(sc$SSE, sc$SSM, sc$SST, n, d, g)
  return(c(mt, sc[c('SSE', 'SSM', 'SST')]))
}

# Function 17: myvec / myunvec
# What:    vec(A) stacks the columns of A; myunvec puts a vector back into m rows
# When:    working with the vectorized (Kronecker) form of multivariate regression:
#          vec(ABC) = (t(C) %x% A) vec(B)
# Returns: vector / matrix
myvec = function(A) c(A)
myunvec = function(a, m) matrix(a, nrow = m)


# =============================================================================
# LECTURE 10: Multivariate multiple linear regression (MMLR)
# =============================================================================

# Function 18: mymmlr
# What:    least-squares fit of Y (n x d) on X (n x p, intercept added for you):
#          bhat = (X'X)^-1 X'Y, hat matrix H, SST/SSE/SSM matrices, residual covariance
#          sigh = SSE/(n-p-1), V(bhat) = sigh %x% (X'X)^-1, and the four tests of
#          H0: all slopes = 0 (same statistics as MANOVA with g = p + 1)
# When:    several correlated responses predicted from the same predictors.
#          Assumes linearity, homoscedasticity, normality, independence
# Returns: list(bhat, fitted, resid, H, SST, SSE, SSM, sigh, varbhat, tests)
mymmlr = function(X, Y){
  X = cbind(1, as.matrix(X)); Y = as.matrix(Y)
  n = nrow(X); p = ncol(X) - 1; d = ncol(Y)
  bhat = solve(t(X) %*% X) %*% t(X) %*% Y
  H = X %*% solve(t(X) %*% X) %*% t(X)
  ones = matrix(1, n, n)
  SST = t(Y) %*% (diag(n) - ones/n) %*% Y
  SSE = t(Y) %*% (diag(n) - H) %*% Y
  SSM = t(Y) %*% (H - ones/n) %*% Y
  sigh = SSE/(n - p - 1)
  varbhat = kronecker(sigh, solve(t(X) %*% X))
  tests = mymvtests(SSE, SSM, SST, n, d, p + 1)$tests
  return(list(bhat = bhat, fitted = X %*% bhat, resid = Y - X %*% bhat, H = H,
              SST = SST, SSE = SSE, SSM = SSM, sigh = sigh, varbhat = varbhat,
              tests = tests))
}


# =============================================================================
# LECTURES 11-13: Logistic regression, partitions, model selection, tuning
# =============================================================================

# Function 19: mylogistic / mylogit
# What:    logistic f(x) = 1/(1 + e^-x) (log-odds -> probability) and its inverse,
#          logit p = ln(p/(1-p))
# When:    turning X %*% bhat from glm(..., family = 'binomial') into probabilities
# Returns: numeric
mylogistic = function(x) 1/(1 + exp(-x))
mylogit = function(p) log(p/(1 - p))

# Function 20: myrmse
# What:    RMSE = sqrt(mean((y - yhat)^2)); works for vectors and for 0/1 indicator
#          matrices vs predicted probability matrices (multinomial)
# When:    probability calibration on the TRAINING data (logistic ~0.15 is good,
#          >= 0.5 is bad); prediction error for regression / k-NN regression
# Returns: RMSE
myrmse = function(y, yhat) sqrt(mean((as.matrix(y) - as.matrix(yhat))^2))

# Function 21: mypartition
# What:    random training / testing split of 1..n, exactly as in lecture
#          (set.seed(seed); sample(indices, floor(ptrain*n)))
# When:    any time a model is chosen or tuned: fit on training, judge on testing
# Returns: list(itrain, itest)
mypartition = function(n, ptrain = 0.65, seed = 2026){
  ntrain = floor(ptrain*n)
  set.seed(seed)
  indices = seq(1, n, 1)
  itrain = sample(indices, ntrain, replace = F)
  itest = setdiff(indices, itrain)
  return(list(itrain = itrain, itest = itest))
}

# Function 22: mysoftmax
# What:    multinomial (softmax) probabilities from coef(multinom(...)), with the first
#          level as the reference: eta = cbind(0, X %*% t(bhat)), P = e^eta / rowSums
#          (X must include the column of 1s)
# When:    predicting / classifying with a multinomial logistic model on new data
# Returns: n x g matrix of probabilities (rows sum to 1)
mysoftmax = function(X, bhat){
  eta = cbind(0, as.matrix(X) %*% t(bhat))
  return(exp(eta)/rowSums(exp(eta)))
}

# Function 23: myclassify / myaccuracy
# What:    class with the largest probability in each row; accuracy = proportion correct
# When:    turning probabilities into predicted classes and scoring them on a test set
# Returns: vector of class labels / accuracy
myclassify = function(P, levels) levels[apply(P, 1, which.max)]
myaccuracy = function(pred, truth) mean(as.character(pred) == as.character(truth))

# Function 24: myallmodels
# What:    fits EVERY combination of the predictors (2^p - 1 models) with glm
# When:    all-possible-model analysis when p is small (computation is cheap)
# Returns: named list of fitted models (names like 'X1_X3')
myallmodels = function(df, yname, vars, family = 'binomial'){
  MM = list()
  for (k in 1:length(vars)){
    for (j in combn(vars, k, simplify = F)){
      form = as.formula(paste(yname, '~', paste(j, collapse = ' + ')))
      MM[[paste(j, collapse = '_')]] = glm(form, data = df, family = family)
    }
  }
  return(MM)
}

# Function 25: mymodeltable
# What:    the five comparison metrics of Lecture 13 for each binary logistic model:
#          training RMSE, testing accuracy (threshold tau), AIC, BIC, McFadden R^2
# When:    choosing among the models from myallmodels (lowest RMSE/AIC/BIC,
#          highest accuracy/R^2; the full model always has the largest R^2)
# Returns: data frame, one row per model
mymodeltable = function(MM, df, yname, itrain, itest, tau = 0.5){
  y = df[[yname]]
  Mnull = glm(as.formula(paste(yname, '~ 1')), data = df, family = 'binomial')
  out = t(sapply(MM, function(M){
    phat = fitted(M)
    Mtr = glm(formula(M), data = df[itrain, ], family = 'binomial')
    pte = predict(Mtr, newdata = df[itest, ], type = 'response')
    c(RMSE = sqrt(mean((y - phat)^2)),
      Accuracy = mean(ifelse(pte >= tau, 1, 0) == df[itest, yname]),
      AIC = AIC(M), BIC = BIC(M),
      R2McF = 1 - as.numeric(logLik(M))/as.numeric(logLik(Mnull)))
  }))
  return(as.data.frame(out))
}

# Function 26: mytautune
# What:    testing accuracy over a grid of thresholds tau; best tau and its accuracy
# When:    hyperparameter tuning of the classification threshold. Repeat over many
#          seeds (aggregation) before trusting the best tau from ONE partition
# Returns: list(tbest, accbest, acc)
mytautune = function(phat_te, y_te, taus = seq(0.01, 0.99, 0.01)){
  acc = sapply(taus, function(tau) mean(ifelse(phat_te >= tau, 1, 0) == y_te))
  return(list(tbest = taus[which.max(acc)], accbest = max(acc), acc = acc))
}


# =============================================================================
# LECTURE 14: Bootstrapping, Gini impurity, categorical Monte-Carlo
# =============================================================================

# Function 27: myboot
# What:    percentile bootstrap CI of any statistic. x is a vector (resample values) or
#          a matrix / data frame (resample ROWS, so pairs stay together);
#          statfun takes one resample and returns a number
# When:    a CI with no distribution formula (median, regression slope, McFadden R^2,
#          Gini impurity...). Needs a large, representative sample
# Returns: list(ci, boot)
myboot = function(x, statfun, nboot = 10000, alpha = 0.05, seed = 123){
  set.seed(seed)
  isrows = !is.null(dim(x))
  n = if (isrows) nrow(x) else length(x)
  boot = c()
  for (k in 1:nboot){
    sboot = sample(seq(1, n, 1), n, replace = T)
    xb = if (isrows) x[sboot, , drop = FALSE] else x[sboot]
    boot = c(boot, statfun(xb))
  }
  ci = quantile(boot, c(alpha/2, 1 - alpha/2))
  return(list(ci = ci, boot = boot))
}

# Function 28: impure
# What:    Gini impurity E_g(Y) = 1 - sum p_k^2 (0 = pure, (g-1)/g = most impure)
# When:    describing how mixed a categorical variable is; splitting rule for trees
# Returns: number
impure = function(Y){
  p = table(Y)/length(Y)
  return(1 - sum(p^2))
}

# Function 29: mygini_mc
# What:    Monte-Carlo test of H0: E_g(P) <= tau (population is tolerably pure):
#          simulates samples from a population with impurity exactly tau
#          (pmajor = (1 + sqrt((g-1)(g-1-g*tau)))/g)
# When:    deciding whether a sample's impurity is too large to come from a
#          (nearly) pure population. Reject if Eg > gini_crit
# Returns: list(gini_crit, pval, mcgini, pmajor)
mygini_mc = function(Eg, n, g, tau = 0.03, nmc = 25000, alpha = 0.05, seed = 1234){
  pmajor = (1 + sqrt((g - 1)*(g - 1 - g*tau)))/g
  pminor = (1 - pmajor)/(g - 1)
  set.seed(seed)
  mcgini = c()
  for (k in 1:nmc){
    S = sample(1:g, n, replace = T, prob = c(pmajor, rep(pminor, g - 1)))
    mcgini = c(mcgini, impure(S))
  }
  return(list(gini_crit = quantile(mcgini, 1 - alpha),
              pval = sum(c(Eg, mcgini) >= Eg)/(1 + nmc),
              mcgini = mcgini, pmajor = pmajor))
}


# =============================================================================
# LECTURE 15: Dimensionality reduction (PCA and LDA)
# =============================================================================

# Function 30: mypca
# What:    PCA on STANDARDIZED data (eigenpairs of cov(Z) = R_X). Reports eigenvalues,
#          cumulative proportions F_k, the number kept by Kaiser (lambda > 1) and by the
#          explained-variance threshold tau, and the reduced data Xnew = Z %*% Lam
# When:    unsupervised dimension reduction: collinear predictors, visualization, noise
#          removal, or before a regression (PCR). Loadings: only signs WITHIN a column
#          carry meaning. Also look at the scree plot for the elbow rule
# Returns: list(values, vectors, Flam, kaiser, ktau, Lam, Xnew)
mypca = function(X, tau = 0.85, dr = NULL, plot = FALSE){
  Zx = scale(as.matrix(X))
  Ez = eigen(cov(Zx))
  vtz = sum(diag(cov(Zx)))
  Flam = 1/(vtz)*cumsum(Ez$values)
  kaiser = sum(Ez$values > 1)
  ktau = which(Flam >= tau)[1]
  if (is.null(dr)) dr = ktau
  Lam = Ez$vectors[, 1:dr, drop = FALSE]
  if (plot) plot(Ez$values, type = 'b', xlab = 'Eigenvalue rank',
                 ylab = 'Eigenvalue', main = 'Scree plot')
  return(list(values = Ez$values, vectors = Ez$vectors, Flam = Flam,
              kaiser = kaiser, ktau = ktau, Lam = Lam, Xnew = Zx %*% Lam))
}

# Function 31: mylda
# What:    linear discriminant analysis: eigenpairs of S = SSE^-1 SSM; at most
#          min(d, g - 1) non-zero eigenvalues. Xlda = X %*% LL (raw X, not standardized)
# When:    SUPERVISED dimension reduction: directions that best separate known classes
#          (maximize between / within scatter). Use the share of the non-zero
#          eigenvalues (like a scree plot) to pick dr
# Returns: list(values, share, LL, Xlda, xbarc)
mylda = function(X, class, dr = 1){
  X = as.data.frame(X)
  sc = myscatter(X, class)
  S = solve(sc$SSE) %*% sc$SSM
  ES = eigen(S)
  s = min(ncol(X), length(unique(class)) - 1)
  vals = Re(ES$values)[1:s]
  LL = Re(ES$vectors[, 1:dr, drop = FALSE])
  return(list(values = vals, share = vals/sum(vals), LL = LL,
              Xlda = as.matrix(X) %*% LL, xbarc = sc$xbarc))
}


# =============================================================================
# LECTURES 16-17: Optimization and penalized multivariate regression
# =============================================================================

# Function 32: mynewton
# What:    Newton-Raphson root finding x_{n+1} = x_n - f(x_n)/fp(x_n).
#          To OPTIMIZE g, pass f = g' and fp = g''
# When:    1-D smooth problems; converges fast but needs a good start x0 (different
#          starts can reach different roots). Check fp(xopt): > 0 min, < 0 max
# Returns: list(xopt, iterates)
mynewton = function(f, fp, x0, tol = 1e-10, maxit = 100){
  x = x0; its = c()
  for (i in 1:maxit){
    xn = x - f(x)/fp(x)
    its = c(its, xn)
    if (abs(xn - x) < tol) break
    x = xn
  }
  return(list(xopt = xn, iterates = its))
}

# Function 33: mysecant
# What:    secant method x_{n+1} = x_n - f(x_n)(x_n - x_{n-1})/(f(x_n) - f(x_{n-1}))
# When:    root finding without a derivative (two starting points x_m1, x0)
# Returns: list(xopt, iterates)
mysecant = function(f, x_m1, x0, tol = 1e-10, maxit = 100){
  xo = x_m1; x = x0; its = c()
  for (i in 1:maxit){
    xn = x - f(x)*(x - xo)/(f(x) - f(xo))
    its = c(its, xn)
    if (abs(xn - x) < tol) break
    xo = x; x = xn
  }
  return(list(xopt = xn, iterates = its))
}

# Function 34: mystdreg
# What:    standardizes X and Y for penalized regression: Xz = cbind(1, scale(X)),
#          Yz = scale(Y), and D = diag(0, 1, ..., 1) so the intercept is never penalized
# When:    ALWAYS before ridge / lasso (a penalty treats every coefficient the same,
#          but coefficient size depends on units)
# Returns: list(Xz, Yz, D, p, d)
mystdreg = function(X, Y){
  Z = scale(as.matrix(X)); Yz = scale(as.matrix(Y))
  p = ncol(Z)
  return(list(Xz = cbind(1, Z), Yz = Yz, D = diag(c(0, rep(1, p))), p = p, d = ncol(Yz)))
}

# Function 35: myridge
# What:    ridge closed form bhat = (X'X + lam*D)^-1 X'Y (lam = 0 gives least squares)
# When:    collinear predictors: shrinks and stabilizes coefficients, shares weight
#          between correlated predictors. lam is TUNED (myridge_rmse), not estimated
# Returns: (p+1) x d coefficient matrix
myridge = function(Xz, Yz, lam){
  D = diag(c(0, rep(1, ncol(Xz) - 1)))
  return(solve(t(Xz) %*% Xz + lam*D) %*% t(Xz) %*% Yz)
}

# Function 36: mypenfit
# What:    numerical fits with CVXR (solver ECOS):
#          'lasso'    ||Y - XB||_F^2 + lam*sum|B[-1,]|   (sets some slopes to exactly 0)
#          'lad'      sum|Y - XB|                          (robust to outlying responses)
#          'ladlasso' sum|Y - XB| + lam*sum|B[-1,]|
#          'boxls'    ||Y - XB||^2 subject to |B| <= bound (constrained least squares)
# When:    variable selection (lasso), outliers in Y (LAD), or a hard constraint
# Returns: list(bhat, value)
mypenfit = function(Xz, Yz, lam = 0, type = 'lasso', bound = NULL){
  library(CVXR)   # note: CVXR masks sd, var, diag, outer; they still work on numbers
  Yz = as.matrix(Yz)
  pp = ncol(Xz); d = ncol(Yz)
  # this will make the coefficient matrix (newer CVXR versions take the shape as a vector)
  bhat = if (names(formals(Variable))[1] == 'shape') Variable(c(pp, d)) else Variable(pp, d)
  pen = lam*sum(abs(bhat[2:pp, ]))
  obj = switch(type,
               lasso    = Minimize(sum_squares(Yz - Xz %*% bhat) + pen),
               lad      = Minimize(sum(abs(Yz - Xz %*% bhat))),
               ladlasso = Minimize(sum(abs(Yz - Xz %*% bhat)) + pen),
               boxls    = Minimize(sum_squares(Yz - Xz %*% bhat)))
  prob = if (type == 'boxls') Problem(obj, list(abs(bhat) <= bound)) else Problem(obj)
  So = solve(prob, solver = 'ECOS')
  return(list(bhat = So$getValue(bhat), value = So$value))
}

# Function 37: myfvals
# What:    evaluates one coefficient matrix B on all five functionals
#          (LS, ridge, lasso, LAD, LAD-lasso)
# When:    comparing fits: each fit wins its OWN functional (the diagonal)
# Returns: named vector
myfvals = function(B, Xz, Yz, lam){
  R = Yz - Xz %*% B; S2 = sum(R^2); S1 = sum(abs(R))
  L2 = sum(B[-1, ]^2); L1 = sum(abs(B[-1, ]))
  return(c(LS = S2, Ridge = S2 + lam*L2, Lasso = S2 + lam*L1,
           LAD = S1, LADLasso = S1 + lam*L1))
}

# Function 38: mypcr
# What:    principal component regression: least squares on [1, Z %*% Lam] with the
#          first dr components, mapped back to the original standardized predictors
# When:    alternative to penalizing: drop the collinear direction first
# Returns: (p+1) x d coefficient matrix
mypcr = function(Z, Yz, dr){
  Ez = eigen(cov(Z))
  Lam = Ez$vectors[, 1:dr, drop = FALSE]
  Xs = cbind(1, Z %*% Lam)
  bhat_s = solve(t(Xs) %*% Xs) %*% t(Xs) %*% Yz
  return(rbind(bhat_s[1, ], Lam %*% bhat_s[-1, , drop = FALSE]))
}

# Function 39: mywls
# What:    weighted least squares, one weight column per response:
#          bhat_j = (X' W_j X)^-1 X' W_j Y_j, usually w = 1/variance
# When:    some observations are noisier than others (unequal residual variance)
# Returns: (p+1) x d coefficient matrix
mywls = function(Xz, Yz, W){
  Yz = as.matrix(Yz); W = as.matrix(W)
  B = matrix(0, ncol(Xz), ncol(Yz))
  for (j in 1:ncol(Yz)){
    Wj = diag(W[, j])
    B[, j] = solve(t(Xz) %*% Wj %*% Xz) %*% t(Xz) %*% Wj %*% Yz[, j]
  }
  return(B)
}

# Function 40: myridge_rmse
# What:    standardizes with the TRAINING statistics, fits ridge on the training rows for
#          every lam in lams and returns the RMSE on the evaluation rows (standardized scale)
# When:    tuning lam: evaluate on a VALIDATION set to choose, keep the TESTING set for
#          the honest final report (choosing on the test set is optimistic)
# Returns: vector of RMSEs, one per lam
myridge_rmse = function(X, Y, itrain, ieval, lams = seq(0, 200, 1)){
  X = as.matrix(X); Y = as.matrix(Y)
  mx = colMeans(X[itrain, ]); sx = apply(X[itrain, ], 2, sd)
  my = colMeans(Y[itrain, , drop = FALSE]); sy = apply(Y[itrain, , drop = FALSE], 2, sd)
  Ztr = cbind(1, scale(X[itrain, ], center = mx, scale = sx))
  Zev = cbind(1, scale(X[ieval, ], center = mx, scale = sx))
  Ytr = scale(Y[itrain, , drop = FALSE], center = my, scale = sy)
  Yev = scale(Y[ieval, , drop = FALSE], center = my, scale = sy)
  rmse = sapply(lams, function(lam)
    sqrt(mean((Yev - Zev %*% myridge(Ztr, Ytr, lam))^2)))
  return(rmse)
}


# =============================================================================
# LECTURE 18: k-nearest neighbours
# =============================================================================

# Function 41: mystdsplit
# What:    standardizes training AND testing predictors with the TRAINING means / SDs
# When:    before k-NN, SVM or any distance-based method (distances depend on units);
#          never scale the test set by its own statistics
# Returns: list(Ztr, Zte, mu, s)
mystdsplit = function(Xtr, Xte){
  Xtr = as.matrix(Xtr); Xte = as.matrix(Xte)
  mu = colMeans(Xtr); s = apply(Xtr, 2, sd)
  Ztr = sweep(sweep(Xtr, 2, mu, '-'), 2, s, '/')
  Zte = sweep(sweep(Xte, 2, mu, '-'), 2, s, '/')
  return(list(Ztr = Ztr, Zte = Zte, mu = mu, s = s))
}

# Function 42: knn_classify
# What:    k-NN classification: majority vote among the k nearest training points
#          (Euclidean). Ties go to the first level in levels(Ytr) (which.max)
# When:    non-parametric classification; nothing is fitted (the training set is the
#          model). Tune k without the test set. Poor when p is large (curse of dimension)
# Returns: predicted class for each row of Zte
knn_classify = function(Ztr, Ytr, Zte, k){
  apply(Zte, 1, function(z){
    d = sqrt(colSums((t(Ztr) - z)^2))
    nn = order(d)[1:k]
    votes = table(factor(Ytr[nn], levels = levels(Ytr)))
    names(votes)[which.max(votes)]
  })
}

# Function 43: knn_regress
# What:    k-NN regression: average response of the k nearest training points
# When:    non-linear prediction of a numeric response from a few predictors
# Returns: predicted value for each row of Zte
knn_regress = function(Ztr, ytr, Zte, k){
  apply(Zte, 1, function(z){
    d = sqrt(colSums((t(Ztr) - z)^2))
    mean(ytr[order(d)[1:k]])
  })
}


# =============================================================================
# LECTURE 19: Decision trees (Gini splits)
# =============================================================================

# Function 44: gini / gain / best_split
# What:    gini    - Gini impurity of a node (same as impure)
#          gain    - Gini gain of a yes/no split: gini(parent) - weighted gini(children)
#          best_split - tries every midpoint of the distinct values of x (cut sends x < c
#                       left) and returns the cut with the largest gain
# When:    growing a tree by hand: at each node pick the feature / cut with the largest
#          gain (greedy). For full trees use rpart(..., method = 'class')
# Returns: number / number / c(cut, gain)
gini = function(Y){
  p = table(Y)/length(Y)
  return(1 - sum(p^2))
}
gain = function(Y, split){
  w = table(split)/length(split)
  kids = sapply(names(w), function(s) gini(Y[split == s]))
  gini(Y) - sum(w*kids)
}
best_split = function(x, Y){
  u = sort(unique(x))
  cuts = (u[-1] + u[-length(u)])/2   # midpoints
  g = sapply(cuts, function(c) gain(Y, x < c))
  c(cut = cuts[which.max(g)], gain = max(g))
}

# Function 44a: myentropy
# What:    Shannon entropy H_2 = -sum p log2 p (base changes only rescale the gain)
# When:    alternative impurity for information gain
# Returns: number
myentropy = function(Y){
  p = table(Y)/length(Y); p = p[p > 0]
  return(-sum(p*log2(p)))
}


# =============================================================================
# LECTURES 20-21: Support vector machines
# =============================================================================

# Function 45: mysvmcoef
# What:    (beta0, beta) of a LINEAR two-class svm() fit, oriented so f(x) > 0 for the
#          class 'pos'. svm() makes f > 0 for the class of the FIRST ROW of the data,
#          so the sign is flipped when needed. Fit with scale = FALSE to get the
#          coefficients in the original units. Also returns the margin width 2/||beta||
# When:    reading the hyperplane by hand, margins, slack xi = max(0, 1 - y f(x))
# Returns: list(coef, width)
mysvmcoef = function(fit, data, yname, pos){
  beta = t(fit$coefs) %*% fit$SV
  cf = c(-fit$rho, beta)
  names(cf) = c('(Intercept)', colnames(fit$SV))
  if (as.character(data[[yname]][1]) != as.character(pos)) cf = -cf
  return(list(coef = cf, width = 2/sqrt(sum(cf[-1]^2))))
}

# Function 46: myovo_votes
# What:    counts one-versus-one votes from a row of svm decision values
#          (columns named 'A/B', positive for A)
# When:    checking which class svm() predicts with K > 2 classes and how many of the
#          K(K-1)/2 pairwise votes it got
# Returns: table of votes
myovo_votes = function(dv){
  dv = as.matrix(dv)
  pairs = strsplit(colnames(dv), '/')
  votes = sapply(seq_along(pairs), function(j)
    if (dv[1, j] > 0) pairs[[j]][1] else pairs[[j]][2])
  return(table(votes))
}

# Function 47: mysvm_ovr
# What:    one-versus-rest linear SVMs: one fit per class (k vs 'rest'), decision values
#          oriented positive for k, prediction = arg max f_k
# When:    comparison with one-versus-one (what svm() does). OvR fails for ordered
#          middle classes; count rows with no positive f_k
# Returns: list(fk, pred, nonepos)
mysvm_ovr = function(form, train, test, yname, lv, cost){
  library(e1071)
  fk = sapply(lv, function(k) {
    d = train
    d$Y2 = factor(ifelse(d[[yname]] == k, k, 'rest'))
    f = svm(update(form, Y2 ~ .), data = d, kernel = 'linear', cost = cost)
    dv = attr(predict(f, test, decision.values = TRUE), 'decision.values')
    dv * ifelse(sub('/.*', '', colnames(dv)) == k, 1, -1)
  })
  pred = lv[apply(fk, 1, which.max)]
  return(list(fk = fk, pred = pred, nonepos = sum(rowSums(fk > 0) == 0)))
}


# =============================================================================
# LECTURE 22: k-means clustering (written by hand)
# =============================================================================

# Function 48: ssct
# What:    SSCT = total within-cluster sum of squares (each point to its cluster average)
# When:    measuring how tight a clustering is; k-means minimizes it (locally)
# Returns: number
ssct = function(X, lab){
  X = as.matrix(X)
  s = 0
  for (j in unique(lab)) {
    Xj = X[lab == j, , drop = FALSE]
    s = s + sum(sweep(Xj, 2, colMeans(Xj))^2)
  }
  s
}

# Function 49: myinit
# What:    Phase 1 initial centroids (row j = centroid of cluster j), with set.seed(seed)
#          run right before: 'bbox' (uniform in the bounding box), 'forgy' (k random
#          data points) or 'rp' (random partition: random labels, then their averages)
# When:    starting k-means. Different starts can end in different local minima
# Returns: k x p matrix
myinit = function(X, k, method = 'forgy', seed = 3){
  X = as.matrix(X); n = nrow(X)
  set.seed(seed)
  if (method == 'bbox') {
    return(sapply(1:ncol(X), function(j) runif(k, min(X[, j]), max(X[, j]))))
  } else if (method == 'forgy') {
    return(X[sample(n, k), , drop = FALSE])
  } else {
    lab = sample(1:k, n, replace = TRUE)
    return(t(sapply(1:k, function(j) colMeans(X[lab == j, , drop = FALSE]))))
  }
}

# Function 50: macqueen / lloyd
# What:    Phase 2 iterations.
#          macqueen - ONE pass through the rows in order; each point joins its nearest
#                     centroid, which becomes the average of its members (the first
#                     member replaces the Phase 1 centroid)
#          lloyd    - assign every point to its nearest centroid, recompute every
#                     average, repeat until no point changes cluster
#          Ties go to the lowest-numbered centroid (which.min)
# When:    building k-means by hand; lloyd is what kmeans() iterates
# Returns: list(lab, C, iter)
mynearest = function(x, C) which.min(colSums((t(C) - x)^2))
macqueen = function(X, C){
  X = as.matrix(X); n = nrow(X); k = nrow(C)
  cnt = rep(0, k); lab = rep(0, n)
  for (i in 1:n) {
    j = mynearest(X[i, ], C)
    lab[i] = j
    cnt[j] = cnt[j] + 1
    C[j, ] = C[j, ] + (X[i, ] - C[j, ])/cnt[j]
  }
  list(lab = lab, C = C, iter = 1)
}
lloyd = function(X, C, maxit = 1000){
  X = as.matrix(X); k = nrow(C)
  lab = apply(X, 1, mynearest, C = C)
  for (it in 1:maxit) {
    for (j in 1:k) if (any(lab == j)) C[j, ] = colMeans(X[lab == j, , drop = FALSE])
    new = apply(X, 1, mynearest, C = C)
    if (all(new == lab)) break
    lab = new
  }
  list(lab = lab, C = C, iter = it)
}

# Function 51: mykmeans
# What:    runs one (init, method) combination and reports SSCT and cluster sizes
# When:    k-means clustering on STANDARDIZED data. Stops at a LOCAL minimum, so run
#          several starts / methods and keep the smallest SSCT
#          (built in: kmeans(X, k, nstart = 50))
# Returns: list(lab, C, ssct, sizes)
mykmeans = function(X, k, init = 'forgy', method = 'lloyd', seed = 3){
  C0 = myinit(X, k, init, seed)
  fit = if (method == 'lloyd') lloyd(X, C0) else macqueen(X, C0)
  fit$ssct = ssct(X, fit$lab)
  fit$sizes = sort(table(fit$lab), decreasing = TRUE)
  return(fit)
}


# =============================================================================
# LECTURE 24: Hierarchical clustering (agglomerative and divisive)
# =============================================================================

# Function 52: myagglom
# What:    agglomerative (bottom-up) clustering: start with n singletons, repeatedly
#          merge the two closest clusters until k remain. Cluster distance (linkage):
#          'single' (closest pair), 'complete' (farthest pair), 'average' (mean pair)
# When:    no k needed up front (look at the merge heights / dendrogram);
#          single linkage chains, complete gives compact clusters.
#          Built in: hclust(dist(X), method = linkage); cutree(..., k)
# Returns: list(lab, heights) - merge heights in the order the merges happened
myagglom = function(X, k = 1, linkage = 'complete'){
  D = as.matrix(dist(as.matrix(X)))
  n = nrow(D)
  cl = as.list(1:n)
  heights = c()
  while (length(cl) > k) {
    m = length(cl); best = Inf; bi = 0; bj = 0
    for (i in 1:(m - 1)) for (j in (i + 1):m) {
      dd = D[cl[[i]], cl[[j]]]
      dij = switch(linkage, single = min(dd), complete = max(dd), average = mean(dd))
      if (dij < best) { best = dij; bi = i; bj = j }
    }
    cl[[bi]] = c(cl[[bi]], cl[[bj]]); cl[[bj]] = NULL
    heights = c(heights, best)
  }
  lab = rep(0, n)
  for (j in seq_along(cl)) lab[cl[[j]]] = j
  return(list(lab = lab, heights = heights))
}

# Function 53: mydivisive
# What:    divisive (top-down, DIANA) clustering: start with one cluster; split the
#          cluster with the largest diameter by moving out the point with the largest
#          average distance (the "splinter group"), then keep moving points that are
#          closer on average to the splinter group; repeat until k clusters
# When:    when the few large clusters matter most (top splits are decided first).
#          Built in: cluster::diana(X); cutree(as.hclust(...), k)
# Returns: list(lab, diameters) - diameter of the cluster split at each step
mydivisive = function(X, k = 2){
  D = as.matrix(dist(as.matrix(X)))
  n = nrow(D)
  lab = rep(1, n); diams = c()
  while (length(unique(lab)) < k) {
    cls = unique(lab)
    dia = sapply(cls, function(j) max(D[lab == j, lab == j]))
    j = cls[which.max(dia)]; diams = c(diams, max(dia))
    idx = which(lab == j)
    if (length(idx) < 2) break
    # this will start the splinter group with the point farthest (on average) from the rest
    avg = sapply(idx, function(i) mean(D[i, setdiff(idx, i)]))
    splinter = idx[which.max(avg)]
    rest = setdiff(idx, splinter)
    repeat {
      if (length(rest) < 2) break
      diff = sapply(rest, function(i) mean(D[i, setdiff(rest, i)]) - mean(D[i, splinter]))
      if (max(diff) <= 0) break
      mv = rest[which.max(diff)]
      splinter = c(splinter, mv); rest = setdiff(rest, mv)
    }
    lab[splinter] = max(lab) + 1
  }
  return(list(lab = as.numeric(factor(lab, levels = unique(lab))), diameters = diams))
}


# =============================================================================
# LECTURE 25: Independent component analysis (FastICA by hand)
# =============================================================================

# Function 54: kurt
# What:    excess kurtosis E[Y^4] - 3 of the standardized variable
#          (0 normal, -1.2 uniform, -2 two-valued, > 0 peaked / heavy tails)
# When:    measuring non-Gaussianity; mixtures (sums) move kurtosis toward 0 (CLT)
# Returns: number
kurt = function(y) { y = (y - mean(y))/sd(y); mean(y^4) - 3 }

# Function 55: myicawhiten
# What:    centres and whitens with the eigen-decomposition: Z = Xc E D^(-1/2),
#          so cov(Z) = I (PCA with every component rescaled to variance 1)
# When:    step 1 of ICA; afterwards the unmixing matrix is a rotation
# Returns: n x p matrix Z
myicawhiten = function(X){
  X = as.matrix(X)
  Xc = sweep(X, 2, colMeans(X))
  E = eigen(cov(X))
  return(Xc %*% E$vectors %*% diag(1/sqrt(E$values)))
}

# Function 56: myfastica
# What:    FastICA with g(u) = tanh(u) and deflation (Gram-Schmidt) on WHITENED data:
#          w <- E[z g(w'z)] - E[g'(w'z)] w, normalize, stop when |w_new' w_old| ~ 1.
#          set.seed(seed) runs once; each direction starts from w = rnorm(p) normalized
# When:    separating independent, non-Gaussian sources mixed linearly (x = A s).
#          Needs at most one Gaussian source; scale, sign and order are not recoverable
#          (built in: fastICA::fastICA)
# Returns: list(W (columns = directions), S = Z %*% W)
myfastica = function(Z, ncomp = ncol(Z), seed = 13, tol = 1e-8, maxit = 1000){
  Z = as.matrix(Z); p = ncol(Z)
  set.seed(seed)
  W = matrix(0, p, ncomp)
  for (j in 1:ncomp) {
    w = rnorm(p); w = w/sqrt(sum(w^2))
    for (it in 1:maxit) {
      u = as.vector(Z %*% w)
      wn = colMeans(Z * tanh(u)) - mean(1 - tanh(u)^2) * w
      if (j > 1) for (i in 1:(j - 1)) wn = wn - sum(wn*W[, i]) * W[, i]
      wn = wn/sqrt(sum(wn^2))
      done = abs(abs(sum(wn*w)) - 1) < tol
      w = wn
      if (done) break
    }
    W[, j] = w
  }
  return(list(W = W, S = Z %*% W))
}


# =============================================================================
# LECTURE 26: Manifold learning (Isomap)
# =============================================================================

# Function 57: mygeodesic
# What:    geodesic distances: k-NN graph (edges = Euclidean length), made symmetric with
#          pmin(G, t(G)), then all shortest paths by Floyd-Warshall
# When:    data lying on a curved surface (e.g. Swiss roll) where straight-line distance
#          cuts across the manifold. Any Inf left = graph not connected (k too small)
# Returns: n x n matrix of geodesic distances
mygeodesic = function(X, k){
  D = as.matrix(dist(as.matrix(X)))
  n = nrow(D)
  G = matrix(Inf, n, n); diag(G) = 0
  for (i in 1:n) {
    nn = order(D[i, ])[2:(k + 1)]
    G[i, nn] = D[i, nn]
  }
  G = pmin(G, t(G))
  for (m in 1:n) G = pmin(G, outer(G[, m], G[m, ], '+'))
  return(G)
}

# Function 58: mycmds
# What:    classical MDS: B = -1/2 J D^2 J, coordinates = top dr eigenvectors * sqrt(values)
# When:    turning a distance matrix into coordinates (fed Euclidean distances it gives
#          the PCA scores; fed geodesic distances it is Isomap)
# Returns: n x dr matrix
mycmds = function(G, dr = 2){
  n = nrow(G)
  J = diag(n) - 1/n
  B = -0.5 * J %*% (G^2) %*% J
  e = eigen(B, symmetric = TRUE)
  return(e$vectors[, 1:dr, drop = FALSE] %*% diag(sqrt(e$values[1:dr]), dr))
}

# Function 59: myisomap / mysmallestk
# What:    myisomap    - Isomap = classical MDS on geodesic distances
#          mysmallestk - smallest k (1..kmax) that keeps the k-NN graph connected
# When:    non-linear dimension reduction. Pick the smallest connected k, then check the
#          embedding is stable as k moves a little (too large k short-circuits layers)
# Returns: list(Y, G) / k
myisomap = function(X, k, dr = 2){
  G = mygeodesic(X, k)
  if (any(is.infinite(G))) stop('graph not connected: increase k')
  return(list(Y = mycmds(G, dr), G = G))
}
mysmallestk = function(X, kmax = 20){
  for (k in 1:kmax) if (!any(is.infinite(mygeodesic(X, k)))) return(k)
  return(NA)
}

# forgot lle here it is 
                    
# Function 60: mylleweights
# What:    LLE reconstruction weights. For each x_i: its k nearest neighbours (Euclidean,
#          not counting itself), local Gram matrix C = Z Z' with Z = neighbours - x_i,
#          ridge C + r tr(C) I, solve Cw = 1, rescale so the weights sum to one
# When:    step 1-2 of LLE. The ridge is needed whenever k > p (C has rank <= min(k, p))
# Returns: list(W (n x n, row i rebuilds x_i), trC (tr(C) before the ridge, per point))
mylleweights = function(X, k, r = 1e-3){
  X = as.matrix(X)
  n = nrow(X)
  D = as.matrix(dist(X))
  W = matrix(0, n, n)
  trC = rep(0, n)
  for (i in 1:n) {
    # this will pick the k nearest neighbours, skipping the point itself
    nb = order(D[i, ])[2:(k + 1)]
    # this will subtract x_i from each neighbour row
    Z = sweep(X[nb, , drop = FALSE], 2, X[i, ])
    C = Z %*% t(Z)
    trC[i] = sum(diag(C))
    # this will add the ridge, solve Cw = 1 and rescale to sum one
    C = C + r * trC[i] * diag(k)
    w = solve(C, rep(1, k))
    W[i, nb] = w / sum(w)
  }
  return(list(W = W, trC = trC))
}

# Function 61: mylle
# What:    LLE embedding: M = (I - W)'(I - W), coordinates = eigenvectors of the 2nd to
#          (dr+1)th SMALLEST eigenvalues (the smallest is the constant vector, skipped).
#          No rescaling by eigenvalues (unlike classical MDS)
# When:    non-linear dimension reduction using only local relations (sparse, no
#          geodesics). Says nothing about far-apart distances; sign / rotation arbitrary
# Returns: list(Y, W, M, values (smallest dr+1 eigenvalues), trC)
mylle = function(X, k, dr = 2, r = 1e-3){
  lw = mylleweights(X, k, r)
  n = nrow(lw$W)
  IW = diag(n) - lw$W
  M = t(IW) %*% IW
  e = eigen(M, symmetric = TRUE)
  # this will take columns n-1 down to n-dr (eigen() sorts largest to smallest)
  Y = e$vectors[, (n - 1):(n - dr), drop = FALSE]
  return(list(Y = Y, W = lw$W, M = M, values = e$values[n:(n - dr)], trC = lw$trC))
}
