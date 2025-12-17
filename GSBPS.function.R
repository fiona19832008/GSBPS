###### Functions for estimating the balancing of both global and subgroup covariate
###### with Ridge penalty term
###### use continuous updating GMM (generalized method of moments) estimator
#### Loss function
require(MASS)
##Generates ATT weights.	Called by loss function, etc.
ATT.wt<-function(probs.curr, treat){
  n.c<-sum(treat==0)
  n.t<-sum(treat==1)
  n<-n.c+n.t
  w1<-n/n.t*(treat-probs.curr)/(1-probs.curr)
  w1
}
# GMM estimating function
exact.gmm.ridge.loss = function(beta.curr, X, treat, alpha, tr.effect) {
  require(MASS)
  n = dim(X)[1]
  probs.min = 1e-6
  #X = as.matrix(cbind(rep(1,n), X))
  X = as.matrix(X)
  # Calculate the propensity score probs.curr
  theta.curr = as.vector(X%*%beta.curr)
  probs.curr = (1+exp(-theta.curr))^-1
  probs.curr = pmin(1-probs.min,probs.curr)
  probs.curr = pmax(probs.min,probs.curr)	
  probs.curr = as.vector(probs.curr)
  # Generate the vector of mean imbalance.
  if (tr.effect == "ATE") {
    w.curr = (probs.curr-1+treat)^-1
  } else if (tr.effect == "ATT" | tr.effect == "ATC") {
    w.curr = ATT.wt(probs.curr = probs.curr, treat = treat)
  } 
  w.curr.del = (1/n)*t(X)%*%(w.curr)
  gbar = as.vector(w.curr.del)
  ##Generate the covariance matrix used in the GMM estimate.
  #X.2 = X*(probs.curr*(1-probs.curr))^-.5		
  #V = (1/n)*(t(X.2)%*%X.2)
  V = (t(X)%*%X)
  invV = ginv(V)
  #invVsolve = solve(V, gbar)
  ##Calculate the Ridge penalty
  ridge = alpha*sum((beta.curr)^2)
  ##Calculate the GMM loss.
  loss = abs(as.vector(t(gbar)%*%invV%*%gbar))	+ ridge
  #print(paste0("loss=",loss))
  #print(paste0("gbar = ",t(gbar)))
  return(loss)
}

exact.gmm.ridge.gradient = function(beta.curr, X, treat, alpha, tr.effect) {
  require(MASS)
  probs.min = 1e-6
  n = dim(X)[1]
  #X = as.matrix(cbind(rep(1,n), X))
  X = as.matrix(X)
  no.cov = dim(X)[2]
  theta.curr<-as.vector(X%*%beta.curr)
  probs.curr<-(1+exp(-theta.curr))^-1
  probs.curr<-pmin(1-probs.min,probs.curr)
  probs.curr<-pmax(probs.min,probs.curr)
  # Generate the vector of mean imbalance.
  if (tr.effect == "ATE") {
    w.curr = (probs.curr-1+treat)^-1
  } else if (tr.effect == "ATT" | tr.effect == "ATC") {
    w.curr = ATT.wt(probs.curr = probs.curr, treat = treat)
  } 
  w.curr.del = (1/n)*t(X)%*%(w.curr)
  ##Generate g-bar, as in the CBPS paper.
  gbar = as.vector(w.curr.del)
  ##Generate the covariance matrix used in the GMM estimate.
  #X.2 = X*(probs.curr*(1-probs.curr))^(-0.5)	
  V = (t(X)%*%X)
  invV = ginv(V)
  # Generate loss
  invVsolve = invV%*%gbar
  loss1 = t(gbar)%*%invVsolve
  ##Generate g-bar.
  if (tr.effect == "ATE") {
    dgbar = -1/n*t(X*(treat - probs.curr)^2/(probs.curr*(1-probs.curr)))%*%X
  } else if (tr.effect == "ATT" | tr.effect == "ATC") {
    n.t = sum(treat == 1)
    dw2 = -n/n.t*probs.curr/(1 - probs.curr)
    dw2[treat==1] = 0
    dgbar = 1/n*t(X*dw2)%*%X
  }
  # Ridge gradient
  ridge.dev = 2*alpha*beta.curr
  ridge.dev = matrix(ridge.dev, ncol = 1)
  # Gradient of the loss function
  out = sapply(2*dgbar%*%invVsolve, 
               function (x) ifelse((x > 0 & loss1 > 0) | (x < 0 & loss1 < 0), abs(x), -abs(x)))
  out = out + ridge.dev
  #print(out)
  return(out)
}

Data.localization = function(X, V, GroupID, standardize.X = TRUE, 
                             obs.cov.include = TRUE) {
  n = nrow(X)
  # Calculate subgroup minimum covariates
  if (is.null(dim(GroupID))) {
    Kij = matrix(GroupID, ncol = 1)
  } else {
    Kij = GroupID
  }
  no.cov = ncol(X)
  # Calculate subgroup balance covariates: Kij*X
  X_local = Kij*X[,1]
  for(i in 2:no.cov) {
    X_local = cbind(X_local, Kij*X[,i])
  }
  if (obs.cov.include == TRUE) {
    X_fit = cbind(Kij, X, X_local, V)
  } else if (obs.cov.include == FALSE) {
    X_fit = cbind(Kij, X_local, V)
  }
  # Remove duplicated columns
  dup = duplicated(t(X_fit))
  X_fit = X_fit[,!dup]
  # Add intercept
  X.orig = cbind(rep(1,n), X_fit)
  # standardize covariate matrix
  if (standardize.X == TRUE) {
    S = standardize(X_fit)
    if (sum(S$x.sd == 0) > 0) {
      X.std = S$X[,-which(S$x.sd == 0)]
    } else if (sum(S$x.sd == 0) == 0) {
      X.std = S$X
    }
    x.mean = S$x.mean
    x.sd = S$x.sd
  } else if (standardize.X == FALSE) {
    X.std = X.fit
    x.mean = NA
    x.sd = NA
  }
  #X.std = cbind(rep(1,n), Kij, X.std)
  X.std = cbind(rep(1,n), X.std)
  X.out = svd(X.std)
  out = list(u = X.out$u, d = X.out$d, v = X.out$v, 
             x.mean = x.mean, x.sd = x.sd, X.orig = X.orig)
  return(out)
}

ReverseSVD = function(par, svd) {
  v = svd$v
  par.matrix = matrix(par,ncol = 1)
  d.inv = svd$d
  d.inv[d.inv > 1e-5] = 1/d.inv[d.inv > 1e-5]
  d.inv[d.inv <= 1e-5] = 0
  par.opt = v%*%diag(d.inv)%*%par.matrix
  return(par.opt)
} 

# Estimation function
# Derivative free method: NLOPT_LN_COBYLA
# Derivative method: NLOPT_LD_MMA; NLOPT_LD_SLSQP
SubGBPS.optim = function(X, treat, alpha, GroupID, tr.effect, n.cores = NULL, X.sd = NULL,
                         est.method = "BFGS", theta0 = NULL, iterations = 10000, 
                         standardize.X = TRUE, obs.cov.include = TRUE, V = NULL) {
  #require(nloptr)
  n = nrow(X)
  # Convert local balance
  X_svd = Data.localization(X, V, GroupID, standardize.X, obs.cov.include)
  I = which(X_svd$d<=1e-5)
  if (length(I) == 0) {
    X_fit = X_svd$u
  } else if (length(I) != 0) {
    X_fit = X_svd$u[,-I]
  }
  dcov = ncol(X_svd$u)
  par0 = rep(0, dcov)
  # Calculate initial value
  if (is.null(theta0) == TRUE) {
    theta0 = as.vector(suppressWarnings(glm(treat~X_fit-1, family = "binomial"))$coefficients)
  } else {
    theta0 = theta0
  }
  if (sum(is.na(theta0)) > 0) {
    theta0[which(is.na(theta0))] = 0
  } else {
    theta0 = theta0
  }
  # optim estimation
  res = NULL
  if (is.null(n.cores)) {
    tryCatch({res = optim(par = theta0, fn = exact.gmm.ridge.loss, gr = exact.gmm.ridge.gradient, 
                          control = list("maxit" = iterations), method = est.method, hessian = TRUE,
                          X = X_fit, treat = treat, alpha = alpha, tr.effect = tr.effect)},
             error = function(e) {
               res = NULL
             })
  } else if (!is.null(n.cores)) {
    require(parallel)
    #require(optimParallel)
    cl = makeCluster(n.cores)
    clusterExport(cl, "Boston")
    #setDefaultCluster(cl)
    tryCatch({res = optimParallel(par = theta0, fn = exact.gmm.ridge.loss, gr = exact.gmm.ridge.gradient, 
                                  control = list("maxit" = iterations), method = est.method, hessian = TRUE,
                                  X = X_fit, treat = treat, alpha = alpha, tr.effect = tr.effect,
                                  parallel = list(cl = cl, forward = FALSE, loginfo = FALSE))},
             error = function(e) {
               res = NULL
             })
  }
  
  # if solved successfully
  if (!is.null(res) && res$convergence == 0) {
    if (length(I) == 0) {
      #par0 = as.vector(res$par)
      par1 = as.vector(res$par)
    } else if (length(I) != 0) {
      par0[-I] = as.vector(res$par)
      # Reverse the svd, centering and scaling
      par1 = ReverseSVD(par0, X_svd)
      par1 = as.vector(par1)
    }
    if (standardize.X == TRUE & sum(X_svd$x.sd == 0) == 0) {
      beta.opt = par1[-1]/X_svd$x.sd
      par.int = par1[1] - matrix(X_svd$x.mean%*%beta.opt)
      par = c(par.int, beta.opt)
      par = as.vector(par)  
    } else if (standardize.X == TRUE & sum(X_svd$x.sd == 0) > 0) {
      par.init = rep(0, ncol(X_svd$X.orig))
      I.sd = which(X_svd$x.sd == 0)
      beta.opt = par1[-1]/X_svd$x.sd[-I.sd]
      par.int = par1[1] - matrix(X_svd$x.mean[-I.sd]%*%beta.opt)
      par1 = c(par.int, beta.opt)
      par.init[-I.sd] = par1
      par = as.vector(par.init)
    } else if (standardize.X == FALSE & sum(X_svd$x.sd == 0) > 0) {
      par.init = rep(0, ncol(X_svd$X.orig))
      I.sd = which(X_svd$x.sd == 0)
      par.init[-I.sd] = par1
      par = as.vector(par.init)
    } else if (standardize.X == FALSE & sum(X_svd$x.sd == 0) == 0) {
      par = par1
    }
    # Calculate the propensity score and weight
    # Calculate the Propensity score and the weight
    probs.min = 1e-6
    ps = 1/(1+exp(-X_fit%*%res$par))
    probs.opt <- pmin(1 - probs.min, ps)
    probs.opt <- pmax(probs.min, probs.opt)
    w = weight.calculate.ps(Z = treat, ps = probs.opt, standardize = TRUE, tr.effect = tr.effect)
    # overall and subgroup S/D
    if (is.null(X.sd)) {
      DM.diff = cbind(treat, X, V)
    } else if (!is.null(X.sd)) {
      DM.diff = cbind(treat, X.sd, V)
    }
    all.sd = abs(Standardized_diff(DM = DM.diff, w$weight,2:ncol(DM.diff),1,estimand = tr.effect)[,6])
    sub.sd = abs(Subgroup.diff(X = DM.diff[,-1], treat, w$weight, GroupID, ej = NULL, ps = NULL, tr.effect = tr.effect))
    overall.sd = all.sd
    subgroup.sd = sub.sd[-1,]
    
    out = list(par = par, propensity.score = w$ps, weights = w$weight,
               overall.sd = overall.sd, subgroup.sd = subgroup.sd, status = res$convergence, 
               iterations = res$counts, message = res$message, X = X_svd$X.orig)
  } else if (is.null(res)) {
    par = rep(1, dcov)
    out = list(par = par, propensity.score = NA, weights = NA,
               overall.sd = NA, subgroup.sd = NA, status = -1000, 
               iterations = NA, message = "optim optimization failed", X = X_svd$X.orig)
  } else {
    par = rep(1, dcov)
    out = list(par = par, propensity.score = NA, weights = NA,
               overall.sd = NA, subgroup.sd = NA, status = res$convergence, 
               iterations = res$counts, message = res$message, X = X_svd$X.orig)
  }
  return(out)
}


SubGBPS.fit = function(X, treat, alpha, GroupID, tr.effect, n.cores = NULL, X.sd = NULL,
                       est.method = "BFGS", theta0 = NULL, iterations = 10000, 
                       standardize.X = TRUE, obs.cov.include = TRUE, V = NULL) {
  dcov = (ncol(X) + 1)*(ncol(GroupID) + 1)
  fit.list = list()
  bal = matrix(nrow = length(alpha), ncol = 2)
  for (i in 1:length(alpha)) {
    fit = NA
    tryCatch({fit = SubGBPS.optim(X = X, treat = treat, alpha = alpha[i], 
                        GroupID = GroupID, tr.effect = tr.effect, n.cores = n.cores, 
                        X.sd = X.sd, est.method = est.method, theta0 = theta0,
                        iterations = iterations, standardize.X = standardize.X,
                        obs.cov.include = obs.cov.include, V = V)},
             error = function(e) {
               fit = NA
             })
    if (is.na(fit)[1]) {
      fit = list(par = NA, propensity.score = NA, weights = NA,
                 overall.sd = NA, subgroup.sd = NA, status = NA, 
                 iterations = NA, message = "GBPS failed and NA generated", X = NA)
    }
    if (sum(is.na(fit$overall.sd)) == 1 && length(fit$overall.sd) == 1) {
      o.max = NA
    } else {
      o.max = max(fit$overall.sd, na.rm = T)
    }
    if (sum(is.na(fit$subgroup.sd)) == 1 && length(fit$subgroup.sd) == 1) {
      s.mean = NA
    } else {
      s.mean = mean(fit$subgroup.sd, na.rm = T)
    }
    bal[i,] = c(o.max, s.mean)
    fit.list[[i]] = fit
    rm(fit)
  }
  
  if (sum(is.na(bal[,1])) == nrow(bal) | sum(is.na(bal[,2])) == nrow(bal)) {
    par = rep(1, dcov)
    me = "Fittings fail for each alpha value."
    fit.best = list(par = par, propensity.score = NA, weights = NA,
                    overall.sd = NA, subgroup.sd = NA, status = 1, 
                    iterations = NA, message = me, X = X) 
    best.alpha = list("alpha" = NA)
  } else {
    o.min = min(bal[,1], na.rm = T)
    if (o.min > 10) {
      I = which(bal[,1] == o.min)
      fit.best = fit.list[[I]]
      me = "There is no overall balance less than 10 percent for all alpha."
      fit.best$status = 2
      fit.best$message = me
      best.alpha = list("alpha" = alpha[I])
    } else {
      I = which(bal[,1]<=10)
      sub = bal[I,2]
      if (sum(is.na(sub)) == length(sub)) {
        I.select = which(bal[,1] == min(bal[I,1], na.rm = T))
      } else {
        min.sub = min(sub, na.rm = T)
        I.select = which(bal[,2] == min.sub)
      }
      fit.best = fit.list[[I.select]]
      fit.best$status = 0
      best.alpha = list("alpha" = alpha[I.select])
    }
  }
  fit.best = append(fit.best, best.alpha)
  return(fit.best)
}

Subgroup_Gaussian = function(X, Z, n_sigma = 20, k = 500, p = 0.9) {
  require(CBPS)
  n = nrow(X)
  k = min(k, n)
  kernel.fit = Gaussian_Kernel_choose_sigma(X, n_sigma = n_sigma, k = k)
  r95 = c()
  for(i in 1:length(kernel.fit$features)){
    d_cum = cumsum(kernel.fit$d[[i]])/sum(kernel.fit$d[[i]])
    r95[i] = sum(d_cum<=p)
  }
  features.out = list()
  for (i in 1:length(r95)) {
    features.out[[i]] = kernel.fit$features[[i]][,1:r95[i]]
  }
  out = list(features = features.out, r = r95,
             d = kernel.fit$d, sigma_seq = kernel.fit$sigma_seq)
  return(out)
}

Subgroup.CBPS.kernel = function(X, Z, tr.effect, GroupID = NULL, ej = cbind(seq(0,0.8,0.2), seq(0.2,1,0.2)), 
                                n_sigma = 20, k = 500, p = 0.9, method = "exact", criteria = "mean") {
  if (tr.effect == "ATE") {
    te = 0
  } else if (tr.effect == "ATT") {
    te = 1
  }
  X.k = Subgroup_Gaussian(X = X, Z = Z, n_sigma = n_sigma, k = k, p = p)
  X.fit = X.k$features
  para = cbind(seq(1,length(X.fit)), X.k$sigma_seq)
  M = matrix(nrow = nrow(X), ncol = length(X.fit))
  cbps.fit = list(ps = M, weight = M, coef = list())
  for (i in 1:length(X.fit)) {
    fit = CBPS(Z~X.fit[[i]], ATT = te, method = method)
    cbps.fit$ps[,i] = fit$fitted.values
    cbps.fit$weight[,i] = fit$weights
    cbps.fit$coef[[i]] = as.vector(fit$coefficients)
  }
  best = T4subG(ps = cbps.fit$ps, weight = cbps.fit$weight, X = X, Z = Z, para = para,
                tr.effect = tr.effect, ej = ej, GroupID = GroupID, criteria = criteria)
  if (is.null(GroupID)) {
    local.neighbor = ej
  } else if (!is.null(GroupID)) {
    local.neighbor = GroupID
  }
  out = list(feature = X.fit[[best$parameter[1]]], Z = Z, propensity.score = best$propensity.score,
             weight = best$weight, balance = best$balance, best.para = best$parameter, tr.effect = tr.effect,
             local.neighbor = local.neighbor)
  return(out)
}

Subgroup.kernel = function(X, treat, alpha, GroupID, tr.effect, n_sigma = 20, k = 500, 
                           p = 0.99, criteria = "mean", n.cores = NULL, X.sd = NULL,
                           est.method = "BFGS", theta0 = NULL, iterations = 10000, 
                           standardize.X = TRUE, obs.cov.include = TRUE, V = NULL) {
  #browser()
  X.k = Subgroup_Gaussian(X = X, Z = treat, n_sigma = n_sigma, k = k, p = p)
  X.fit = X.k$features
  para = cbind(seq(1,length(X.fit)), X.k$sigma_seq)
  M = matrix(nrow = nrow(X), ncol = length(X.fit))
  fit = list(ps = M, weight = M, coef = list())
  fit.all = list()
  ti = list()
  k.dim = matrix(nrow = length(X.fit), ncol = 2)
  for (i in 1:length(X.fit)) {
    k.dim[i,] = dim(X.fit[[i]])
    if (ncol(X.fit[[i]])>80) {
      I = 80
    } else {
      I = ncol(X.fit[[i]])
    }
    t1 = Sys.time()
    A = SubGBPS.fit(X = X.fit[[i]][,1:I], treat = treat, alpha = alpha, GroupID = GroupID, tr.effect = tr.effect,
                    n.cores = n.cores, X.sd = X, est.method = est.method, theta0 = theta0,
                    iterations = iterations, standardize.X = standardize.X, obs.cov.include = obs.cov.include,
                    V = V)
    t2 = Sys.time()
    if (is.na(A$propensity.score[1])) {
      fit$ps[,i] = rep(NA, nrow(X))
      fit$weight[,i] = rep(NA, nrow(X))
      fit$coef[[i]] = NA
    } else {
      fit$ps[,i] = A$propensity.score
      fit$weight[,i] = A$weights
      fit$coef[[i]] = as.vector(A$par)
    }
    fit.all[[i]] = A
    ti[[i]] = t2-t1
  }
  rm(A)
  best = T4subG(ps = fit$ps, weight = fit$weight, X = X, Z = treat, para = para,
                tr.effect = tr.effect, ej = NULL, GroupID = GroupID, criteria = criteria)
  if (is.null(GroupID)) {
    local.neighbor = ej
  } else if (!is.null(GroupID)) {
    local.neighbor = GroupID
  }
  out = fit.all[[best$parameter[1]]]
  o1 = list("time" = ti, "best.para" = best$parameter, "kerenl.dim" = k.dim)
  out = append(out, o1)
  return(out)
}


Gaussian_Kernel_choose_sigma = function(X, n_sigma, k = 500) {
  require(kernlab)
  require(RSpectra)
  set.seed(5050)
  X_mean = colMeans(X)
  X_sd = apply(X, 2, sd)
  X_std = matrix(nrow = nrow(X), ncol = ncol(X), byrow = T)
  for (i in 1:nrow(X)) {
    X_std[i, ] = (X[i, ] - X_mean)/X_sd
  }
  sigma = sigest(X_std)
  sigma_range = c(as.numeric(sigma[1]),  as.numeric(sigma[3]))
  log_sigma_range = log(sigma_range)
  sigma_seq = seq(from = log_sigma_range[1], to = log_sigma_range[2], length.out =  n_sigma)
  sigma_seq = exp(sigma_seq)
  eigen.out = list()
  d_out = list()
  features_out = list()
  for(i in 1:length(sigma_seq)) {
    rbf = rbfdot(sigma = sigma_seq[i])
    K = kernelMatrix(rbf, X_std)
    #K.eigen = eigen(K)
    #eigen = K.eigen$vectors
    defaultW <- getOption("warn")
    options(warn = -1)
    K.eigen = eigs(K, k = k)
    options(warn = defaultW)
    eigen = K.eigen$vectors
    d = K.eigen$values
    I = which(abs(d) <= 1e-10)
    d[I] = 0
    features = t(t(eigen)*sqrt(d))
    #features = features[, 1:r]
    #d = 1/d[1:r]
    eigen.out[[i]] = eigen
    d_out[[i]] = d
    #d_cum = cumsum(d)
    #d_cum_out[[i]] = d_cum/sum(d)
    features_out[[i]] = features
  }
  return(list(features = features_out, eigen.vector = eigen.out, d = d_out, sigma_seq = sigma_seq))
}

Gaussian_Kernel_fix_sigma = function(X, sigma, p = 0.99, k = 500) {
  require(kernlab)
  require(RSpectra)
  set.seed(5050)
  X_mean = colMeans(X)
  X_sd = apply(X, 2, sd)
  X_std = matrix(nrow = nrow(X), ncol = ncol(X), byrow = T)
  for (i in 1:nrow(X)) {
    X_std[i, ] = (X[i, ] - X_mean)/X_sd
  }
  # Kernel PCA
  rbf = rbfdot(sigma = sigma)
  K = kernelMatrix(rbf, X_std)
  #K.eigen = eigen(K)
  #eigen = K.eigen$vectors
  defaultW <- getOption("warn")
  options(warn = -1)
  K.eigen = eigs(K, k = k)
  options(warn = defaultW)
  eigen = K.eigen$vectors
  d = K.eigen$values
  I = which(abs(d) <= 1e-10)
  d[I] = 0
  features = t(t(eigen)*sqrt(d))
  d_cum = cumsum(d)/sum(d)
  r95 = sum(d_cum<=p)
  features = features[,1:r95]
  return(list(features = features, eigen.vector = eigen, d = d, sigma = sigma))
}

