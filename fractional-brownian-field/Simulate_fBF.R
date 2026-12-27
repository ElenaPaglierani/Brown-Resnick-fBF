#####################
# SIMULATION SETTINGS
#####################

source("fractional-brownian-field/fBF_SimulationFunction.R")
set.seed(456)

s1 <- seq(0, 5, length.out = 100)
s2 <- seq(0, 5, length.out = 100)
n_sampled_sites <- 10
M <- 1000  # Number of fields
a <- 1  # Semivariogram exponent
c <- 1  # Semivariogram scale

###################
# SELECT SITE PAIRS
###################

grid <- expand.grid(i = seq_along(s1), j = seq_along(s2))
points <- grid[sample.int(nrow(grid), n_sampled_sites), ]
rownames(points) <- NULL

pair_ids <- t(combn(seq_len(nrow(points)), 2))
pairs <- data.frame(
  i1 = points$i[pair_ids[, 1]],
  j1 = points$j[pair_ids[, 1]],
  i2 = points$i[pair_ids[, 2]],
  j2 = points$j[pair_ids[, 2]]
)

#################
# SIMULATE FIELDS
#################

fields <- array(NA_real_, dim = c(length(s2), length(s1), M))  # Rows, columns, realisations

start <- Sys.time()
for (b in seq_len(M)) {
  fields[, , b] <- simulation_fBF(a = a, s1 = s1, s2 = s2, c = c)
}
print(Sys.time() - start)

########################
# ESTIMATE SEMIVARIOGRAM
########################

empirical <- matrix(NA_real_, nrow = M, ncol = nrow(pairs))
for (k in seq_len(nrow(pairs))) {
  # The field uses s2 along rows and s1 along columns.
  value1 <- fields[pairs$j1[k], pairs$i1[k], ]
  value2 <- fields[pairs$j2[k], pairs$i2[k], ]
  empirical[, k] <- 0.5 * (value1 - value2)^2
}

empirical_mean <- colMeans(empirical)  # One estimate per pair
delta1 <- s1[pairs$i1] - s1[pairs$i2]
delta2 <- s2[pairs$j1] - s2[pairs$j2]
distance <- sqrt(delta1^2 + delta2^2)
theoretical <- c * distance^a

results <- data.frame(pairs, distance, empirical_mean, theoretical)
print(results, row.names = FALSE)
