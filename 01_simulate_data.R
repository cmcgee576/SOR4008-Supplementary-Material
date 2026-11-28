# SOR 4008 - simulating the data
# model: y = alpha + beta1*x1 + beta2*x2 + epsilon, epsilon ~ N(0, 1/tau)

set.seed(4008)

# true parameter values
truealpha = 1.5
truebeta1 = 2.0
truebeta2 = -1.0
truetau = 1.0

# sample sizes
nvec = c(20, 100, 500)

# simulating x and y
make_x = function(n){
  x1 = runif(n, 0, 5)
  x2 = rnorm(n, 0, 1)
  return(data.frame(x1, x2))
}

simulate_y = function(xdata){
  n = nrow(xdata)
  y = truealpha + truebeta1*xdata$x1 + truebeta2*xdata$x2 + rnorm(n, 0, 1/sqrt(truetau))
  return(y)
}

xlist = list()
for (n in nvec){
  xlist[[as.character(n)]] = make_x(n)
}

# priors
vague = list(alphamean=0, alphavar=100, beta1mean=0, beta1var=100,
             beta2mean=0, beta2var=100, taushape=0.5, taurate=0.5)

informative = list(alphamean=1.5, alphavar=0.25, beta1mean=2, beta1var=0.25,
                   beta2mean=-1, beta2var=0.25, taushape=10, taurate=10)

wrong = list(alphamean=0, alphavar=0.25, beta1mean=1, beta1var=0.25,
             beta2mean=0, beta2var=0.25, taushape=10, taurate=10)

priors = list(vague=vague, informative=informative, wrong=wrong)

# posterior summaries
post_summary = function(post){
  out = data.frame(mean = apply(post, 2, mean),
                   sd = apply(post, 2, sd),
                   lower = apply(post, 2, quantile, 0.025),
                   upper = apply(post, 2, quantile, 0.975))
  out$true = c(truealpha, truebeta1, truebeta2, truetau)[1:nrow(out)]
  return(round(out, 4))
}

# example dataset
## n = 100
x_example = xlist[["100"]]
y_example = simulate_y(x_example)
data_example = data.frame(y = y_example, x1 = x_example$x1, x2 = x_example$x2)

head(data_example)
summary(data_example)

par(mfrow = c(1,2))
plot(data_example$x1, data_example$y, xlab = "x1", ylab = "y", main = "y against x1")
plot(data_example$x2, data_example$y, xlab = "x2", ylab = "y", main = "y against x2")
par(mfrow = c(1,1))
