# SOR 4008 - package versions of each method

source("01_simulate_data.R")
library(coda)
library(LearnBayes)
library(MCMCpack)

iterations = 50000
burnIn = 5000
nsamples = 1000

# log posterior
## same model and priors as our own code
logpost = function(theta, data){
  if (theta[4] <= 0) return(-Inf)
  pred = theta[1] + theta[2]*data$x1 + theta[3]*data$x2
  loglik = sum(dnorm(data$y, mean = pred, sd = 1/sqrt(theta[4]), log = TRUE))
  logprior = dnorm(theta[1], data$prior$alphamean, sqrt(data$prior$alphavar), log = TRUE) +
    dnorm(theta[2], data$prior$beta1mean, sqrt(data$prior$beta1var), log = TRUE) +
    dnorm(theta[3], data$prior$beta2mean, sqrt(data$prior$beta2var), log = TRUE) +
    dgamma(theta[4], data$prior$taushape, rate = data$prior$taurate, log = TRUE)
  return(loglik + logprior)
}

# frequentist
fit_lm = function(y, x1, x2){
  fit = lm(y ~ x1 + x2)
  ci = confint(fit)
  out = data.frame(mean = coef(fit), sd = summary(fit)$coef[,2],
                   lower = ci[,1], upper = ci[,2])
  rownames(out) = c("alpha", "beta1", "beta2")
  SSR = sum(fit$residuals^2)
  df = fit$df.residual
  out["tau",] = c(1/summary(fit)$sigma^2, NA, qchisq(0.025, df)/SSR, qchisq(0.975, df)/SSR)
  return(out)
}

# importance sampling - LearnBayes::sir
fit_sir = function(y, x1, x2, prior, nsamples){
  data = list(y = y, x1 = x1, x2 = x2, prior = prior)
  start = c(mean(y), 0, 0, 1)
  lap = laplace(logpost, start, data)
  tpar = list(m = lap$mode, var = 2*lap$var, df = 4)
  post = sir(logpost, tpar, nsamples, data)
  colnames(post) = c("alpha", "beta1", "beta2", "tau")
  return(as.data.frame(post))
}

# MH - MCMCpack::MCMCmetrop1R
fit_metrop = function(y, x1, x2, prior, iterations, burnIn){
  data = list(y = y, x1 = x1, x2 = x2, prior = prior)
  post = MCMCmetrop1R(logpost, theta.init = c(mean(y), 0, 0, 1), data = data,
                      burnin = burnIn, mcmc = iterations - burnIn, verbose = 0)
  colnames(post) = c("alpha", "beta1", "beta2", "tau")
  return(as.data.frame(post))
}

# Gibbs - MCMCpack::MCMCregress
fit_regress = function(y, x1, x2, prior, iterations, burnIn){
  post = MCMCregress(y ~ x1 + x2, burnin = burnIn, mcmc = iterations - burnIn,
                     b0 = c(prior$alphamean, prior$beta1mean, prior$beta2mean),
                     B0 = diag(1/c(prior$alphavar, prior$beta1var, prior$beta2var)),
                     c0 = 2*prior$taushape, d0 = 2*prior$taurate)
  post = as.data.frame(post)
  post = data.frame(alpha = post[,1], beta1 = post[,2], beta2 = post[,3], tau = 1/post[,4])
  return(post)
}

# example dataset
x1 = x_example$x1
x2 = x_example$x2

## lm
time_lm = system.time(lm_example <- fit_lm(y_example, x1, x2))
round(lm_example, 4)

## sir
set.seed(4)
time_sir = system.time(sir_example <- fit_sir(y_example, x1, x2, vague, nsamples))
post_summary(sir_example)
cat("distinct draws out of", nsamples, ":", length(unique(sir_example$alpha)), "\n")

## MCMCmetrop1R
set.seed(5)
time_metrop = system.time(metrop_example <- fit_metrop(y_example, x1, x2, vague, iterations, burnIn))
post_summary(metrop_example)
metrop_ess = effectiveSize(as.mcmc(metrop_example))
metrop_ess
cat("acceptance rate:", round(1 - rejectionRate(as.mcmc(metrop_example))[1], 3), "\n")

## MCMCregress
set.seed(6)
time_regress = system.time(regress_example <- fit_regress(y_example, x1, x2, vague, iterations, burnIn))
post_summary(regress_example)
regress_ess = effectiveSize(as.mcmc(regress_example))
regress_ess

## CPU times
c(lm = time_lm["user.self"], sir = time_sir["user.self"],
  metrop = time_metrop["user.self"], regress = time_regress["user.self"])

## min ESS per second for the MCMC packages
c(metrop = min(metrop_ess) / time_metrop["user.self"],
  regress = min(regress_ess) / time_regress["user.self"])
