# SOR 4008 - Metropolis-Hastings (own code)

source("01_simulate_data.R")
library(coda)

iterations = 50000
burnIn = 5000

# likelihood
likelihood = function(param, y, x1, x2){
  a = param[1]
  b1 = param[2]
  b2 = param[3]
  tau = param[4]
  pred = a + b1*x1 + b2*x2
  singlelikelihoods = dnorm(y, mean = pred, sd = 1/sqrt(tau), log = TRUE)
  sumll = sum(singlelikelihoods)
  return(sumll)
}

# prior
prior_MH = function(param, prior){
  aprior = dnorm(param[1], mean = prior$alphamean, sd = sqrt(prior$alphavar), log = TRUE)
  b1prior = dnorm(param[2], mean = prior$beta1mean, sd = sqrt(prior$beta1var), log = TRUE)
  b2prior = dnorm(param[3], mean = prior$beta2mean, sd = sqrt(prior$beta2var), log = TRUE)
  tauprior = dgamma(param[4], shape = prior$taushape, rate = prior$taurate, log = TRUE)
  return(aprior + b1prior + b2prior + tauprior)
}

# posterior
posterior = function(param, y, x1, x2, prior){
  ## tau can't be negative
  if (param[4] <= 0) {
    return(-Inf)
  }
  return(likelihood(param, y, x1, x2) + prior_MH(param, prior))
}

# proposal
proposalfunction = function(param, n){
  stepsize = c(1.8, 0.6, 0.9, 1.05) / sqrt(n)
  return(rnorm(4, mean = param, sd = stepsize))
}

# MH algorithm
run_metropolis_MCMC = function(startvalue, iterations, y, x1, x2, prior){
  n = length(y)
  chain = array(dim = c(iterations+1, 4))
  chain[1,] = startvalue
  current = posterior(startvalue, y, x1, x2, prior)
  accepted = 0

  for (i in 1:iterations){
    proposal = proposalfunction(chain[i,], n)
    proposed = posterior(proposal, y, x1, x2, prior)

    probab = exp(proposed - current)
    if (runif(1) < probab){
      chain[i+1,] = proposal
      current = proposed
      accepted = accepted + 1
    }else{
      chain[i+1,] = chain[i,]
    }
  }
  colnames(chain) = c("alpha", "beta1", "beta2", "tau")
  return(list(chain = chain, acceptance = accepted/iterations))
}

# example dataset
set.seed(2)
startvalue = c(4, 0, 0, 0.5)
time_MH = system.time(
  MH_example <- run_metropolis_MCMC(startvalue, iterations, y_example, x_example$x1, x_example$x2, vague)
)
MH_post = as.data.frame(MH_example$chain[-(1:(burnIn+1)),])

## posterior summaries
MH_summary = post_summary(MH_post)
MH_summary

## acceptance rate, ESS and time
cat("acceptance rate:", round(MH_example$acceptance, 3), "\n")
MH_ess = effectiveSize(as.mcmc(MH_post))
MH_ess
cat("CPU time (s):", time_MH["user.self"], "\n")
cat("min ESS per second:", round(min(MH_ess) / time_MH["user.self"], 1), "\n")

## burn-in check - first 2000 iterations including burn-in
par(mfrow = c(2,2))
truevals = c(truealpha, truebeta1, truebeta2, truetau)
for (j in 1:4){
  plot(MH_example$chain[1:2000,j], type = "l", xlab = "iteration", ylab = "",
       main = paste("Start of chain for", colnames(MH_example$chain)[j]))
  abline(h = truevals[j], col = "red")
}

## histograms and chains
par(mfrow = c(2,4))
for (j in 1:4){
  hist(MH_post[,j], nclass = 30, main = paste("Posterior of", names(MH_post)[j]),
       xlab = "True value = red line")
  abline(v = mean(MH_post[,j]))
  abline(v = truevals[j], col = "red")
}
for (j in 1:4){
  plot(MH_post[,j], type = "l", xlab = "True value = red line",
       main = paste("Chain values of", names(MH_post)[j]))
  abline(h = truevals[j], col = "red")
}
par(mfrow = c(1,1))

## AC
acf(MH_post$beta1, main = "ACF of beta1")

# figures
dir.create("figures", showWarnings = FALSE)

## burn-in - first 2000 iterations
png("figures/mh_burnin.png", width = 1600, height = 1200, res = 200)
par(mfrow = c(2,2), mar = c(4.5, 4.5, 3, 1))
for (j in 1:4){
  plot(MH_example$chain[1:2000,j], type = "l", xlab = "iteration", ylab = "",
       main = paste("Start of chain for", colnames(MH_example$chain)[j]))
  abline(h = truevals[j], col = "red")
}
invisible(dev.off())

## trace plots 
png("figures/mh_trace_5000.png", width = 1600, height = 1200, res = 200)
par(mfrow = c(2,2), mar = c(4.5, 4.5, 3, 1))
for (j in 1:4){
  plot(MH_post[1:5000,j], type = "l", xlab = "iteration after burn-in", ylab = "",
       main = paste("Chain values of", names(MH_post)[j]))
  abline(h = truevals[j], col = "red")
}
invisible(dev.off())

## histograms
png("figures/mh_hist.png", width = 1600, height = 1200, res = 200)
par(mfrow = c(2,2), mar = c(4.5, 4.5, 3, 1))
for (j in 1:4){
  hist(MH_post[,j], nclass = 30, main = paste("Posterior of", names(MH_post)[j]),
       xlab = "True value = red line")
  abline(v = mean(MH_post[,j]))
  abline(v = truevals[j], col = "red")
}
invisible(dev.off())

## ACF
png("figures/mh_acf.png", width = 1600, height = 1200, res = 200)
par(mfrow = c(2,2), mar = c(4.5, 4.5, 3, 1))
for (j in 1:4){
  acf(MH_post[,j], lag.max = 50, main = paste("ACF of", names(MH_post)[j]))
}
invisible(dev.off())
par(mfrow = c(1,1))


# multiple chains
starts = rbind(c(4, 0, 0, 0.5), c(-2, 4, 2, 3), c(0, -1, -3, 0.2), c(3, 3, 0, 1.5))
MH_full = list()
MH_chains = list()
set.seed(7)
for (c in 1:4){
  MH_full[[c]] = run_metropolis_MCMC(starts[c,], iterations, y_example, x_example$x1, x_example$x2, vague)$chain
  MH_chains[[c]] = as.mcmc(MH_full[[c]][-(1:(burnIn+1)),])
}
MH_chains = mcmc.list(MH_chains)
gelman.diag(MH_chains)

## posterior means from each chain
round(sapply(MH_chains, colMeans), 4)

## first 2000 iterations of each chain
png("figures/mh_multichain.png", width = 1600, height = 1200, res = 200)
par(mfrow = c(2,2), mar = c(4.5, 4.5, 3, 1))
chaincols = c("black", "blue", "darkgreen", "orange")
for (j in 1:4){
  plot(MH_full[[1]][1:2000,j], type = "l", col = chaincols[1], xlab = "iteration", ylab = "",
       ylim = range(sapply(MH_full, function(ch) range(ch[1:2000,j]))),
       main = paste("4 chains for", colnames(MH_example$chain)[j]))
  for (c in 2:4) lines(MH_full[[c]][1:2000,j], col = chaincols[c])
  abline(h = truevals[j], col = "red")
}
invisible(dev.off())
