main = function() {
  source("GSBPS.function.R")
  source("Methods.R")
  source("SBPS_simulation.R")
  source("CBPS.kernel.R")
  source("optimParallel.R")
  source("zzz.R")
  
  args = commandArgs(T)
  iter = args[1]
  Nr = args[2]
  R = args[3]
  SaveName = args[4]
  tr.effect = args[5]
  PSmodel = args[6]
  a = args[7]
  
  iter = as.numeric(iter)
  Nr = as.numeric(Nr)
  R = as.numeric(R)
  a = as.numeric(a)
  
  require(CBPS)
  require(WeightIt)
  set.seed(1234)
  seeds = sample(seq(1,10000),1000)
  for(i in 1:iter) {
    if (PSmodel == "true") {
      alphaDM = c(-0.2,-0.2,0.4,-0.4,0,0)
    } else if (PSmodel == "mis") {
      alphaDM = c(-1.5,-0.5,0.5,-0.5,0.5,0.5)
    } else if (PSmodel == "misATT") {
      alphaDM = c(-1.5,-0.8,0.2,-0.8,0.4,0.4)
    } else if (PSmodel == "X1_3") {
      # mis ATT
      alphaDM = c(-1,-0.8,-1,-2,0.2,0.2)
    } else if (PSmodel == "X1_5") {
      # mis ATT
      alphaDM = c(-1.5,-1,-1,-1,0.4,0.4)
    } else if (PSmodel == "T3") {
      # mis ATT
      alphaDM = c(-0.8,-0.8,-0.8,-0.8,0.2,0.2)
    }
    DM = sbps_simulation(Nr = Nr, R = R, alpha = alphaDM, 
                         seeds = seeds[i+a])
    s.out = seeds[i+a]
    # The four covariates
    X = DM$Data[,4:7]
    #X = DM$Data[,c(4,6,7)]
    # Subgroup information matrix
    G = unique(DM$Data[,3])
    X.group = ifelse(DM$Data[,3] == G[1], 1, 0)
    for(j in 2:R) {
      X.group = cbind(X.group, ifelse(DM$Data[,3] == G[j], 1, 0))
    }
    colnames(X.group) = paste0("G",seq(1,R))
    # Equation 11 SBPS paper model
    X11 = cbind(X, X.group)
    # Treatment vector
    Tr = DM$Data[,2]
    # PS
    ps.fit = glm(Tr~X11, family = binomial)
    log.w = weight.calculate.ps(Z = Tr, ps = ps.fit$fitted.values, standardize = TRUE, 
                                tr.effect = tr.effect)
    log.fit = list(weight = log.w$weight, propensity.score = log.w$ps, 
                   coef = as.vector(ps.fit$coefficients))
    # PS X
    data = data.frame("treat" = DM$Data[,2],"group" = paste0("g", DM$Data[,3]), X)
    psX.fit = weightit(treat ~ X1 + X3 + X4, data = data, method = "ps", estimand = tr.effect, 
                       by = "group")
    logX.fit = list(weight = psX.fit$weights, propensity.score = psX.fit$ps)
    # CBPS
    if (tr.effect == "ATE") {
      tr.e = 0
    } else if (tr.effect == "ATT") {
      tr.e = 1
    }
    cbps1 = CBPS(Tr~X11, ATT = tr.e, method = "exact")
    cbps.exact = list(weight = cbps1$weights, propensity.score = cbps1$fitted.values,
                      coef = cbps1$coefficients)
    # SBPS
    W1 = weightit(treat ~ X1 + X3 + X4, data = data, method = "ps", estimand = tr.effect)
    S = sbps(W1, psX.fit)
    SBPS.fit = list(weight = S$weights, propensity.score = S$ps)
    # new method: GBPS
    alpha = c(0)
    new.fit = NA
    tryCatch({new.fit = SubGBPS.fit(X = X, treat = Tr, alpha = alpha, GroupID = X.group, tr.effect = tr.effect)},
             error = function(e) {
               print("New subgroup fit failed.")
             })
    if (is.na(new.fit[1])) {
      new.fit = new.fit
    } else {
      new.fit = new.fit[-9]
    }
    # new method: kGBPS
    new.fit.kernel = NA
    tryCatch({new.fit.kernel = Subgroup.kernel(X = X, treat = Tr, alpha = c(0), GroupID = X.group, 
                                               tr.effect = tr.effect, n_sigma = 20, X.sd = X)},
             error = function(e) {
               print("New subgroup kernel fit failed.")
             })
    if (is.na(new.fit.kernel[1])) {
      new.fit.kernel = new.fit.kernel
    } else {
      new.fit.kernel = new.fit.kernel[-9]
    }
    # output
    out = list(log.fit = log.fit, logX.fit = logX.fit, cbps.exact = cbps.exact, 
               SBPS.fit = SBPS.fit, new.fit = new.fit, new.fit.kernel = new.fit.kernel,
               seeds = s.out, tr.effect = DM$treat.effect, group = G, XZ = DM$Data)
    save(out, file = paste0(SaveName, "seed",s.out,".RData"))
  }
}

main()