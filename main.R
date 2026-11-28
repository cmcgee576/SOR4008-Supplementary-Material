# SOR 4008 - main file
# runs every script in order, working directory needs to be the code folder (look at the github path)

## packages
install.packages(c("coda", "LearnBayes", "MCMCpack"))

source("01_simulate_data.R")
source("02_importance_sampling.R")
source("03_metropolis_hastings.R")
source("04_gibbs.R")
source("05_packages.R")

# simulation study
## takes a long time (about 3.5 hours of computation, longer if the computer sleeps) simulation_results.rds is already included
## so this line can be skipped and 07 will still run
source("06_simulation_study.R")

# tables and figures from simulation
source("07_results.R")

print(sessionInfo())
