# SOR 4008 - importance sampling (own code)

source("01_simulate_data.R")

K = 8000          
nsamples = 1000   

# log likelihood
loglik_IS = function(y, x1, x2, alpha_vals, beta1_vals, beta2_vals, tau_vals){
  n = length(y)
  mu = outer(rep(1, n), alpha_vals) + outer(x1, beta1_vals) + outer(x2, beta2_vals)
  SSR = colSums((y - mu)^2)
  return(n/2*log(tau_vals) - tau_vals/2*SSR)
}

# importance sampling
run_IS = function(y, x1, x2, prior, K, nsamples){
  alpha_post = numeric(nsamples)
  beta1_post = numeric(nsamples)
  beta2_post = numeric(nsamples)
  tau_post = numeric(nsamples)
  ess = numeric(nsamples)

  for (i in 1:nsamples){

    alpha_vals = rnorm(K, prior$alphamean, sqrt(prior$alphavar))
    beta1_vals = rnorm(K, prior$beta1mean, sqrt(prior$beta1var))
    beta2_vals = rnorm(K, prior$beta2mean, sqrt(prior$beta2var))
    tau_vals = rgamma(K, prior$taushape, rate = prior$taurate)

    logw = loglik_IS(y, x1, x2, alpha_vals, beta1_vals, beta2_vals, tau_vals)
    w = exp(logw - max(logw))
    w = w / sum(w)

    k = sample(1:K, size = 1, prob = w)
    alpha_post[i] = alpha_vals[k]
    beta1_post[i] = beta1_vals[k]
    beta2_post[i] = beta2_vals[k]
    tau_post[i] = tau_vals[k]

    ess[i] = 1 / sum(w^2)
  }

  post = data.frame(alpha = alpha_post, beta1 = beta1_post, beta2 = beta2_post, tau = tau_post)
  return(list(post = post, ess = mean(ess)))
}

# example dataset
set.seed(1)
time_IS = system.time(
  IS_example <- run_IS(y_example, x_example$x1, x_example$x2, vague, K, nsamples)
)

IS_summary = post_summary(IS_example$post)
IS_summary

cat("average ESS of the weights:", round(IS_example$ess, 1), "out of", K, "\n")
cat("CPU time (s):", time_IS["user.self"], "\n")

## predictive distribution at x1 = 3, x2 = 0
pred_IS = IS_example$post$alpha + IS_example$post$beta1*3 +
  rnorm(nsamples, 0, 1/sqrt(IS_example$post$tau))
quantile(pred_IS, c(0.025, 0.5, 0.975))

## histograms
par(mfrow = c(2,2))
truevals = c(truealpha, truebeta1, truebeta2, truetau)
for (j in 1:4){
  hist(IS_example$post[,j], nclass = 30, main = paste("Posterior of", names(IS_example$post)[j]),
       xlab = "True value = red line")
  abline(v = mean(IS_example$post[,j]))
  abline(v = truevals[j], col = "red")
}
par(mfrow = c(1,1))
