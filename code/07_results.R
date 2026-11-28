# SOR 4008 - results from the simulation study

## I had to use AI to help with this section because I had zero idea how to get CPU statistics
## in R.

results = readRDS("simulation_results.rds")
dir.create("figures", showWarnings = FALSE)
dir.create("tables", showWarnings = FALSE)

methods = c("lm", "IS (own)", "IS (sir)", "MH (own)", "MH (MCMCpack)", "Gibbs (own)", "Gibbs (MCMCpack)")
params = c("alpha", "beta1", "beta2", "tau")
nvec = c(20, 100, 500)
priornames = c("vague", "informative", "wrong")
nreps = max(results$rep)

# lm interval for tau
i = results$method == "lm" & results$param == "tau"
df = results$n[i] - 3
results$lower[i] = qchisq(0.025, df) * results$mean[i] / df
results$upper[i] = qchisq(0.975, df) * results$mean[i] / df

# performance measures
results$error = results$mean - results$true
results$cover = (results$lower <= results$true) & (results$true <= results$upper)
results$width = results$upper - results$lower

## summary statistics
perf = aggregate(cbind(error, cover, width) ~ method + n + prior + param, data = results, FUN = mean)
names(perf)[names(perf) == "error"] = "bias"
perf$empSE = aggregate(mean ~ method + n + prior + param, data = results, FUN = sd)$mean
perf$rmse = aggregate(error ~ method + n + prior + param, data = results,
                      FUN = function(e) sqrt(mean(e^2)))$error

## Monte Carlo SE of the coverage
perf$cover_mcse = sqrt(perf$cover * (1 - perf$cover) / nreps)

perf$method = factor(perf$method, levels = methods)
perf$prior = factor(perf$prior, levels = priornames)
perf = perf[order(perf$param, perf$prior, perf$n, perf$method),]
rownames(perf) = NULL

write.csv(perf, "tables/performance_all.csv", row.names = FALSE)

## printed per parameter
for (p in params){
  cat("\n----", p, "----\n")
  print(perf[perf$param == p, c("prior", "n", "method", "bias", "empSE", "rmse", "cover", "width")],
        digits = 3, row.names = FALSE)
}

# computation
runs = results[results$param == "alpha",]

## median CPU time per run
time_table = data.frame(
  n20 = tapply(runs$time[runs$n == 20], runs$method[runs$n == 20], median),
  n100 = tapply(runs$time[runs$n == 100], runs$method[runs$n == 100], median),
  n500 = tapply(runs$time[runs$n == 500], runs$method[runs$n == 500], median),
  total_mins = tapply(runs$time, runs$method, sum) / 60
)
time_table = time_table[methods,]
round(time_table, 3)
write.csv(round(time_table, 3), "tables/time_table.csv")

## median minimum ESS per second for the MCMC methods
mcmc = runs[runs$method %in% c("MH (own)", "MH (MCMCpack)", "Gibbs (own)", "Gibbs (MCMCpack)"),]
mcmc$ess_per_sec = mcmc$ess / mcmc$time
ess_table = data.frame(
  ess_n20 = tapply(mcmc$ess[mcmc$n == 20], mcmc$method[mcmc$n == 20], median),
  ess_n500 = tapply(mcmc$ess[mcmc$n == 500], mcmc$method[mcmc$n == 500], median),
  esspersec_n20 = tapply(mcmc$ess_per_sec[mcmc$n == 20], mcmc$method[mcmc$n == 20], median),
  esspersec_n500 = tapply(mcmc$ess_per_sec[mcmc$n == 500], mcmc$method[mcmc$n == 500], median)
)
ess_table = ess_table[c("MH (own)", "MH (MCMCpack)", "Gibbs (own)", "Gibbs (MCMCpack)"),]
round(ess_table, 0)
write.csv(round(ess_table, 0), "tables/ess_table.csv")

## own IS - median ESS of the weights (out of K = 8000)
IS_runs = runs[runs$method == "IS (own)",]
IS_ess = xtabs(ess ~ prior + n, aggregate(ess ~ prior + n, data = IS_runs, FUN = median))
IS_ess = IS_ess[priornames,]
round(IS_ess, 1)
write.csv(round(IS_ess, 1), "tables/IS_ess.csv")

## own MH - median acceptance rate
MH_runs = runs[runs$method == "MH (own)",]
MH_acc = xtabs(acceptance ~ prior + n, aggregate(acceptance ~ prior + n, data = MH_runs, FUN = median))
MH_acc = MH_acc[priornames,]
round(MH_acc, 3)
write.csv(round(MH_acc, 3), "tables/MH_acceptance.csv")

# figures
cols = c("black", "red", "orange", "blue", "skyblue", "darkgreen", "green3")
pchs = c(15, 16, 1, 17, 2, 18, 5)

## RMSE against n for each prior
plot_measure = function(p, measure, ylab, filename, logy = FALSE, hline = NULL){
  png(filename, width = 2800, height = 900, res = 200)
  ## 4th panel is just for the legend so it doesn't cover any points
  layout(matrix(1:4, 1), widths = c(1, 1, 1, 0.6))
  par(mar = c(4.5, 4.5, 3, 1))
  sub = perf[perf$param == p,]
  ylim = range(sub[[measure]])
  if (!is.null(hline)) ylim = range(c(ylim, hline))
  for (pr in priornames){
    plot(NA, xlim = c(1, 3), ylim = ylim, xaxt = "n", log = ifelse(logy, "y", ""),
         xlab = "sample size n", ylab = ylab, main = paste(pr, "prior"))
    axis(1, at = 1:3, labels = nvec)
    if (!is.null(hline)) abline(h = hline, lty = 2, col = "grey40")
    for (m in 1:length(methods)){
      vals = sub[sub$prior == pr & sub$method == methods[m], measure]
      lines(1:3, vals, col = cols[m], type = "b", pch = pchs[m])
    }
  }
  plot.new()
  legend("center", legend = methods, col = cols, pch = pchs, lty = 1, cex = 1.1, bty = "n")
  invisible(dev.off())
}

plot_measure("beta1", "rmse", "RMSE of beta1", "figures/rmse_beta1.png", logy = TRUE)
plot_measure("tau", "rmse", "RMSE of tau", "figures/rmse_tau.png", logy = TRUE)
plot_measure("beta1", "bias", "bias of beta1", "figures/bias_beta1.png", hline = 0)
plot_measure("tau", "bias", "bias of tau", "figures/bias_tau.png", hline = 0)

## coverage with the Monte Carlo band around 0.95
plot_measure("beta1", "cover", "coverage of 95% interval (beta1)", "figures/coverage_beta1.png",
             hline = c(0.95 - 2*0.022, 0.95, 0.95 + 2*0.022))

## ESS per second (log scale)
png("figures/ess_per_sec.png", width = 1600, height = 1000, res = 200)
par(mar = c(4.5, 9, 2, 1))
esps = as.matrix(ess_table[, c("esspersec_n20", "esspersec_n500")])
barplot(t(esps), beside = TRUE, horiz = TRUE, log = "x", las = 1,
        names.arg = rownames(esps), col = c("grey70", "grey30"),
        xlab = "median min ESS per second (log scale)")
legend("bottomright", legend = c("n = 20", "n = 500"), fill = c("grey70", "grey30"), cex = 0.8)
invisible(dev.off())

cat("tables saved in tables/, figures saved in figures/\n")
