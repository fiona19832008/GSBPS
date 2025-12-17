sbps_simulation = function(Nr, R, alpha = c(-1.5,-0.5,0.5,-0.5,0.5,0.5), 
                           beta = c(20,10,10,10,-5,10), betaN = c(20,10,10,10,0,0),
                           beta0 = 200, seeds, s = NULL) {
  alpha = matrix(alpha, ncol = 1)
  beta = matrix(beta, ncol = 1)
  betaN = matrix(betaN, ncol = 1)
  G = rep(seq(1,R), each = Nr)
  N = Nr*R
  mu_r = c()
  for (i in 1:R) {
    if (is.null(s)) {
      mu_r[i] = 3-3*(i-1)/(R-1)
    } else if (s == 1) {
      mu_r[i] = 3-3*(i-1)/(R+1)
    }
  }
  set.seed(seeds)
  X1 = rnorm(n = Nr, mean = mu_r[1], sd = 1)
  for (i in 2:R) {
    X1 = c(X1, rnorm(n = Nr, mean = mu_r[i], sd = 1))
  }
  X2 = runif(n = N, min = 0, max = 1)
  X3 = rnorm(n = N, mean = 0, sd = 1)
  X4 = rbinom(n = N, size = 1, prob = 0.4)
  X = cbind(X1, X2, X3, X4, X1^2, X1*X4)
  colnames(X) = c("X1", "X2", "X3", "X4", "X1_2", "X1*X4")
  delta_r = c()
  for (i in 1:R) {
    delta_r[i] = -1 + 2*(i-1)/(R-1)
  }
  X_alpha = X%*%alpha
  X_alpha = X_alpha + rep(delta_r, each = Nr)
  ps = exp(X_alpha)/(1+exp(X_alpha))
  Tr = c()
  for (i in 1:N) {
    Tr[i] = rbinom(n = 1, size = 1, prob = ps[i])
  }
  #beta0 = rep(beta0, N)
  eta_r = c()
  for (i in 1:R) {
    eta_r[i] = -10 + 20*(i-1)/(R-1)
  }
  eta_r_v = rep(eta_r, each = Nr)
  eta_r_v = eta_r_v*Tr
  epsilon = rnorm(n = N, mean = 0, sd = 1)
  Y = X%*%beta + eta_r_v + beta0 + epsilon
  Y0 = X%*%betaN + eta_r_v + beta0 + epsilon
  Y0a = X%*%c(0,0,0,0,-5,10) + eta_r_v + beta0 + epsilon
  data = cbind(Y, Tr, G, X, ps,Y0, Y0a)
  colnames(data) = c("Y","Tr","Group","X1","X2","X3","X4","X1_2","X1*X4","ps","Ytrue","Ytest")
  out = list(Data = data, treat.effect = eta_r)
  return(out)
}

sbps_simulation_s = function(Nr, R, alpha = c(-1.5,-0.5,0.5,-0.5,0.5,0.5), 
                             beta = c(20,10,10,10,-5,10), betaN = c(20,10,10,10,0,0),
                             beta0 = 200, seeds) {
  alpha = matrix(alpha, ncol = 1)
  beta = matrix(beta, ncol = 1)
  betaN = matrix(betaN, ncol = 1)
  #G = rep(seq(1,R), each = Nr)
  G = rep(1, Nr[1])
  for(i in 2:R) {
    G = c(G, rep(i, Nr[i]))
  }
  N = length(G)
  mu_r = c()
  for (i in 1:R) {
    mu_r[i] = 3-3*(i-1)/(R+1)
  }
  set.seed(seeds)
  X1 = rnorm(n = Nr[1], mean = mu_r[1], sd = 1)
  for (i in 2:R) {
    X1 = c(X1, rnorm(n = Nr[i], mean = mu_r[i], sd = 1))
  }
  X2 = runif(n = N, min = 0, max = 1)
  X3 = rnorm(n = N, mean = 0, sd = 1)
  X4 = rbinom(n = N, size = 1, prob = 0.4)
  X = cbind(X1, X2, X3, X4, X1^2, X1*X4)
  colnames(X) = c("X1", "X2", "X3", "X4", "X1_2", "X1*X4")
  delta_r = c()
  for (i in 1:R) {
    delta_r[i] = -1 + 2*(i-1)/(R-1)
  }
  X_alpha = X%*%alpha
  #X_alpha = X_alpha + rep(delta_r, each = Nr)
  A = rep(delta_r[1], Nr[1])
  for(i in 2:R) {
    A = c(A, rep(delta_r[i], Nr[i]))
  }
  X_alpha = X_alpha + A
  ps = exp(X_alpha)/(1+exp(X_alpha))
  Tr = c()
  for (i in 1:N) {
    Tr[i] = rbinom(n = 1, size = 1, prob = ps[i])
  }
  #beta0 = rep(beta0, N)
  eta_r = c()
  for (i in 1:R) {
    eta_r[i] = -10 + 20*(i-1)/(R-1)
  }
  #eta_r_v = rep(eta_r, each = Nr)
  eta_r_v = rep(eta_r[1], Nr[1])
  for(i in 2:R) {
    eta_r_v = c(eta_r_v, rep(eta_r[i], Nr[i]))
  }
  eta_r_v = eta_r_v*Tr
  epsilon = rnorm(n = N, mean = 0, sd = 1)
  Y = X%*%beta + eta_r_v + beta0 + epsilon
  Y0 = X%*%betaN + eta_r_v + beta0 + epsilon
  Y0a = X%*%c(0,0,0,0,-5,10) + eta_r_v + beta0 + epsilon
  data = cbind(Y, Tr, G, X, ps,Y0, Y0a)
  colnames(data) = c("Y","Tr","Group","X1","X2","X3","X4","X1_2","X1*X4","ps","Ytrue","Ytest")
  out = list(Data = data, treat.effect = eta_r)
  return(out)
}

sbps_simulation_more = function(Nr, R, rr = NULL, alpha = c(-1.5,-0.5,0.5,-0.5,0.5,0.5), 
                                beta = c(20,10,10,10,-5,10), betaN = c(20,10,10,10,0,0),
                                beta0 = 200, seeds, s = NULL) {
  alpha = matrix(alpha, ncol = 1)
  beta = matrix(beta, ncol = 1)
  betaN = matrix(betaN, ncol = 1)
  G = rep(seq(1,R), each = Nr)
  N = Nr*R
  if(is.null(rr)) {
    rr = R-1
  } else {
    rr = rr
  }
  #rr = R-1
  mu_r = c()
  for (i in 1:R) {
    if (is.null(s)) {
      mu_r[i] = rr-rr*(i-1)/(R-1)
    } else if (s == 1) {
      mu_r[i] = rr-rr*(i-1)/(R+1)
    }
  }
  set.seed(seeds)
  X1 = rnorm(n = Nr, mean = mu_r[1], sd = 1)
  for (i in 2:R) {
    X1 = c(X1, rnorm(n = Nr, mean = mu_r[i], sd = 1))
  }
  X2 = runif(n = N, min = 0, max = 1)
  X3 = rnorm(n = N, mean = 0, sd = 1)
  X4 = rbinom(n = N, size = 1, prob = 0.4)
  X = cbind(X1, X2, X3, X4, X1^2, X1*X4)
  colnames(X) = c("X1", "X2", "X3", "X4", "X1_2", "X1*X4")
  delta_r = c()
  for (i in 1:R) {
    delta_r[i] = -1 + 2*(i-1)/(R-1)
  }
  X_alpha = X%*%alpha
  X_alpha = X_alpha + rep(delta_r, each = Nr)
  ps = exp(X_alpha)/(1+exp(X_alpha))
  Tr = c()
  for (i in 1:N) {
    Tr[i] = rbinom(n = 1, size = 1, prob = ps[i])
  }
  #beta0 = rep(beta0, N)
  eta_r = c()
  for (i in 1:R) {
    eta_r[i] = -10 + 20*(i-1)/(R-1)
  }
  eta_r_v = rep(eta_r, each = Nr)
  eta_r_v = eta_r_v*Tr
  epsilon = rnorm(n = N, mean = 0, sd = 1)
  Y = X%*%beta + eta_r_v + beta0 + epsilon
  Y0 = X%*%betaN + eta_r_v + beta0 + epsilon
  Y0a = X%*%c(0,0,0,0,-5,10) + eta_r_v + beta0 + epsilon
  data = cbind(Y, Tr, G, X, ps,Y0, Y0a)
  colnames(data) = c("Y","Tr","Group","X1","X2","X3","X4","X1_2","X1*X4","ps","Ytrue","Ytest")
  out = list(Data = data, treat.effect = eta_r)
  return(out)
}
