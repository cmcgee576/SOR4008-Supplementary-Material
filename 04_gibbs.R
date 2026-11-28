# SOR 4008 - Gibbs sampler (own code)

source("01_simulate_data.R")
library(coda)

iterations = 50000
burnIn = 5000

# Gibbs sampler
run_gibbs = function(startvalue, iterations, y, x1, x2, prior){
  n = length(y)
  chain = array(dim = c(iterations+1, 4))
  chain[1,] = startvalue

  a = startvalue[1]
  b1 = startvalue[2]
  b2 = startvalue[3]
  tau = startvalue[4]

  for (i in 1:iterations){

    ## alpha given the rest
    r = y - b1*x1 - b2*x2
    prec = n*tau + 1/prior$alphavar
    a = rnorm(1, (tau*sum(r) + prior$alphamean/prior$alphavar)/prec, sqrt(1/prec))

    ## beta1 given the rest
    r = y - a - b2*x2
    prec = tau*sum(x1^2) + 1/prior$beta1var
    b1 = rnorm(1, (tau*sum(x1*r) + prior$beta1mean/prior$beta1var)/prec, sqrt(1/prec))

    ## beta2 given the rest
    r = y - a - b1*x1
    prec = tau*sum(x2^2) + 1/prior$beta2var
    b2 = rnorm(1, (tau*sum(x2*r) + prior$beta2mean/prior$beta2var)/prec, sqrt(1/prec))

    ## tau given the rest
    SSR = sum((y - a - b1*x1 - b2*x2)^2)
    tau = rgamma(1, prior$taushape + n/2, rate = prior$taurate + SSR/2)

    chain[i+1,] = c(a, b1, b2, tau)
  }
  colnames(chain) = c("alpha", "beta1", "beta2", "tau")
  return(chain)
}

# example dataset
set.seed(3)
startvalue = c(4, 0, 0, 0.5)
time_gibbs = system.time(
  gibbs_example <- run_gibbs(startvalue, iterations, y_example, x_example$x1, x_example$x2, vague)
)
gibbs_post = as.data.frame(gibbs_example[-(1:(burnIn+1)),])

## posterior summaries
gibbs_summary = post_summary(gibbs_post)
gibbs_summary

## ESS and time
gibbs_ess = effectiveSize(as.mcmc(gibbs_post))
gibbs_ess
cat("CPU time (s):", time_gibbs["user.self"], "\n")
cat("min ESS per second:", round(min(gibbs_ess) / time_gibbs["user.self"], 1), "\n")

## burn-in check
par(mfrow = c(2,2))
truevals = c(truealpha, truebeta1, truebeta2, truetau)
for (j in 1:4){
  plot(gibbs_example[1:200,j], type = "l", xlab = "iteration", ylab = "",
       main = paste("Start of chain for", colnames(gibbs_example)[j]))
  abline(h = truevals[j], col = "red")
}

## histograms and chains
par(mfrow = c(2,4))
for (j in 1:4){
  hist(gibbs_post[,j], nclass = 30, main = paste("Posterior of", names(gibbs_post)[j]),
       xlab = "True value = red line")
  abline(v = mean(gibbs_post[,j]))
  abline(v = truevals[j], col = "red")
}
for (j in 1:4){
  plot(gibbs_post[,j], type = "l", xlab = "True value = red line",
       main = paste("Chain values of", names(gibbs_post)[j]))
  abline(h = truevals[j], col = "red")
}
par(mfrow = c(1,1))

## AC
acf(gibbs_post$beta1, main = "ACF of beta1")

# figures
dir.create("figures", showWarnings = FALSE)

## burn-in
png("figures/gibbs_burnin.png", width = 1600, height = 1200, res = 200)
par(mfrow = c(2,2), mar = c(4.5, 4.5, 3, 1))
for (j in 1:4){
  plot(gibbs_example[1:200,j], type = "l", xlab = "iteration", ylab = "",
       main = paste("Start of chain for", colnames(gibbs_example)[j]))
  abline(h = truevals[j], col = "red")
}
invisible(dev.off())

## trace plot
png("figures/gibbs_trace_5000.png", width = 1600, height = 1200, res = 200)
par(mfrow = c(2,2), mar = c(4.5, 4.5, 3, 1))
for (j in 1:4){
  plot(gibbs_post[1:5000,j], type = "l", xlab = "iteration after burn-in", ylab = "",
       main = paste("Chain values of", names(gibbs_post)[j]))
  abline(h = truevals[j], col = "red")
}
invisible(dev.off())

## histograms
png("figures/gibbs_hist.png", width = 1600, height = 1200, res = 200)
par(mfrow = c(2,2), mar = c(4.5, 4.5, 3, 1))
for (j in 1:4){
  hist(gibbs_post[,j], nclass = 30, main = paste("Posterior of", names(gibbs_post)[j]),
       xlab = "True value = red line")
  abline(v = mean(gibbs_post[,j]))
  abline(v = truevals[j], col = "red")
}
invisible(dev.off())

## ACF for all four parameters
png("figures/gibbs_acf.png", width = 1600, height = 1200, res = 200)
par(mfrow = c(2,2), mar = c(4.5, 4.5, 3, 1))
for (j in 1:4){
  acf(gibbs_post[,j], lag.max = 50, main = paste("ACF of", names(gibbs_post)[j]))
}
invisible(dev.off())
par(mfrow = c(1,1))


# multiple chains
## same 4 starting values as MH
starts = rbind(c(4, 0, 0, 0.5), c(-2, 4, 2, 3), c(0, -1, -3, 0.2), c(3, 3, 0, 1.5))
gibbs_full = list()
gibbs_chains = list()
set.seed(8)
for (c in 1:4){
  gibbs_full[[c]] = run_gibbs(starts[c,], iterations, y_example, x_example$x1, x_example$x2, vague)
  gibbs_chains[[c]] = as.mcmc(gibbs_full[[c]][-(1:(burnIn+1)),])
}
gibbs_chains = mcmc.list(gibbs_chains)
gelman.diag(gibbs_chains)

## posterior means from each chain
round(sapply(gibbs_chains, colMeans), 4)

## first 200 iterations of each chain
png("figures/gibbs_multichain.png", width = 1600, height = 1200, res = 200)
par(mfrow = c(2,2), mar = c(4.5, 4.5, 3, 1))
chaincols = c("black", "blue", "darkgreen", "orange")
for (j in 1:4){
  plot(gibbs_full[[1]][1:200,j], type = "l", col = chaincols[1], xlab = "iteration", ylab = "",
       ylim = range(sapply(gibbs_full, function(ch) range(ch[1:200,j]))),
       main = paste("4 chains for", colnames(gibbs_example)[j]))
  for (c in 2:4) lines(gibbs_full[[c]][1:200,j], col = chaincols[c])
  abline(h = truevals[j], col = "red")
}
invisible(dev.off())
