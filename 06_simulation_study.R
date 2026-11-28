# SOR 4008 - simulation study

## this took rougly 3 hours for me to run 
## Run 'main.R' with 'code/' as the working directory. It loads `simulation_results.rds`
## and regenerates all tables and figures in a few seconds rather than waiting all that 
## time like i had to wait

if (!exists("run_IS")) source("02_importance_sampling.R")
if (!exists("run_metropolis_MCMC")) source("03_metropolis_hastings.R")
if (!exists("run_gibbs")) source("04_gibbs.R")
if (!exists("fit_lm")) source("05_packages.R")

nreps = 100
K = 8000
nsamples = 1000
iterations = 50000
burnIn = 5000
startvalue = c(4, 0, 0, 0.5)

# storing results
save_rows = function(summ, n, prior, rep, method, time, ess){
  data.frame(n = n, prior = prior, rep = rep, method = method,
             param = c("alpha", "beta1", "beta2", "tau"),
             mean = summ$mean, sd = summ$sd, lower = summ$lower, upper = summ$upper,
             true = c(truealpha, truebeta1, truebeta2, truetau),
             time = as.numeric(time), ess = ess)
}

results = list()
counter = 1

# main loop
for (j in 1:length(nvec)){
  n = nvec[j]
  x1 = xlist[[as.character(n)]]$x1
  x2 = xlist[[as.character(n)]]$x2

  for (rep in 1:nreps){

    ## same dataset is used
    set.seed(10000*j + rep)
    y = simulate_y(xlist[[as.character(n)]])

    for (p in names(priors)){
      prior = priors[[p]]

      ## lm
      t = system.time(fit <- fit_lm(y, x1, x2))["user.self"]
      results[[counter]] = save_rows(fit, n, p, rep, "lm", t, NA)
      counter = counter + 1

      ## own IS
      t = system.time(fit <- run_IS(y, x1, x2, prior, K, nsamples))["user.self"]
      results[[counter]] = save_rows(post_summary(fit$post), n, p, rep, "IS (own)", t, fit$ess)
      counter = counter + 1

      ## sir
      t = system.time(post <- fit_sir(y, x1, x2, prior, nsamples))["user.self"]
      results[[counter]] = save_rows(post_summary(post), n, p, rep, "IS (sir)", t, NA)
      counter = counter + 1

      ## own MH
      t = system.time(fit <- run_metropolis_MCMC(startvalue, iterations, y, x1, x2, prior))["user.self"]
      post = as.data.frame(fit$chain[-(1:(burnIn+1)),])
      ess = min(effectiveSize(as.mcmc(post)))
      results[[counter]] = save_rows(post_summary(post), n, p, rep, "MH (own)", t, ess)
      results[[counter]]$acceptance = fit$acceptance
      counter = counter + 1

      ## MCMCmetrop1R
      capture.output(t <- system.time(post <- fit_metrop(y, x1, x2, prior, iterations, burnIn))["user.self"])
      ess = min(effectiveSize(as.mcmc(post)))
      results[[counter]] = save_rows(post_summary(post), n, p, rep, "MH (MCMCpack)", t, ess)
      counter = counter + 1

      ## own Gibbs
      t = system.time(chain <- run_gibbs(startvalue, iterations, y, x1, x2, prior))["user.self"]
      post = as.data.frame(chain[-(1:(burnIn+1)),])
      ess = min(effectiveSize(as.mcmc(post)))
      results[[counter]] = save_rows(post_summary(post), n, p, rep, "Gibbs (own)", t, ess)
      counter = counter + 1

      ## MCMCregress
      t = system.time(post <- fit_regress(y, x1, x2, prior, iterations, burnIn))["user.self"]
      ess = min(effectiveSize(as.mcmc(post)))
      results[[counter]] = save_rows(post_summary(post), n, p, rep, "Gibbs (MCMCpack)", t, ess)
      counter = counter + 1
    }
    if (rep %% 10 == 0) cat("n =", n, "rep", rep, "done\n")
  }

  ## save after each n in case it stops part way
  results_df = do.call(rbind, lapply(results, function(r) { if (is.null(r$acceptance)) r$acceptance = NA; r }))
  saveRDS(results_df, "simulation_results.rds")
}

rownames(results_df) = NULL
head(results_df)
cat("total rows:", nrow(results_df), "\n")

summary(warnings())

## time table
runs = results_df[results_df$param == "alpha",]

time_table = data.frame(
  n20  = tapply(runs$time[runs$n == 20],  runs$method[runs$n == 20],  median),
  n100 = tapply(runs$time[runs$n == 100], runs$method[runs$n == 100], median),
  n500 = tapply(runs$time[runs$n == 500], runs$method[runs$n == 500], median),
  total_mins = tapply(runs$time, runs$method, sum) / 60
)
time_table = time_table[order(time_table$total_mins, decreasing = TRUE),]
round(time_table, 3)

write.csv(round(time_table, 3), "time_table.csv")
