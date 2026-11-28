# SOR 4008 - main file
# runs every script in order, the working directory needs to be the code folder

## packages (run once if not already installed)
# install.packages(c("coda", "LearnBayes", "MCMCpack"))

source("01_simulate_data.R")
source("02_importance_sampling.R")
source("03_metropolis_hastings.R")
source("04_gibbs.R")
source("05_packages.R")

# simulation study
## takes about 3.5 hours of computation, so it is commented out
## simulation_results.rds is already included and 07 reads from it
# source("06_simulation_study.R")

# tables and figures from the simulation
source("07_results.R")

print(sessionInfo())
