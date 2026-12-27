
#####################
# SIMULATION SETTINGS
#####################

source("brown-resnick/BrownResnick_SimulationFunctions.R")
set.seed(123)

n_sim <- 1000
rel_thresh <- 1  # Use the full threshold-stopping bound
run_sup <- FALSE  # Set TRUE to also run sup normalisation

s1 <- seq(0, 5, length.out = 10)
s2 <- seq(0, 5, length.out = 10)
a <- 1  # Semivariogram exponent
c <- 1  # Semivariogram scale

grid <- fBF_grid(s1 = s1, s2 = s2, a = a, c = c)

###############################
# SIMULATE BROWN-RESNICK FIELDS
###############################

start <- Sys.time()
fit_sum <- simu_sumnormal(no.simu = n_sim, grid = grid, rel.thresh = rel_thresh)
fit_sup <- if (run_sup) {
  simu_supnormal(no.simu = n_sim, grid = grid, rel.thresh = rel_thresh)
} else {
  NULL
}
print(Sys.time() - start)
