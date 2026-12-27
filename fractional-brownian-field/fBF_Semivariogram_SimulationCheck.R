#####################
# SIMULATION SETTINGS
#####################

source("fractional-brownian-field/fBF_SimulationFunction.R")
set.seed(456)

s1 <- seq(0, 5, length.out = 100)
s2 <- seq(0, 5, length.out = 100)
n_sampled_sites <- 10
M <- 1000  # Fields per repetition
repetitions <- 100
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

##########################
# ESTIMATE SEMIVARIOGRAMS
##########################

# Reuse the same pairs and theoretical values in every repetition
delta1 <- s1[pairs$i1] - s1[pairs$i2]
delta2 <- s2[pairs$j1] - s2[pairs$j2]
distance <- sqrt(delta1^2 + delta2^2)
theoretical <- c * distance^a

# The simulated field has s2 along rows and s1 along columns
index1 <- cbind(pairs$j1, pairs$i1)
index2 <- cbind(pairs$j2, pairs$i2)
empirical_means <- matrix(NA_real_, nrow = repetitions, ncol = nrow(pairs))

start <- Sys.time()

for (r in seq_len(repetitions)) {
  empirical <- matrix(NA_real_, nrow = M, ncol = nrow(pairs))

  for (b in seq_len(M)) {
    field <- simulation_fBF(a = a, s1 = s1, s2 = s2, c = c)
    empirical[b, ] <- 0.5 * (field[index1] - field[index2])^2
  }

  empirical_means[r, ] <- colMeans(empirical)  # One estimate per pair in this repetition
}

print(Sys.time() - start)

#####################
# SEMIVARIOGRAM PLOT
#####################

ord <- order(distance)
boxplot(
  empirical_means[, ord, drop = FALSE],
  names = round(distance[ord], 2),
  xlab = "Distance between sites", ylab = "Semivariogram",
  las = 2, cex.axis = 0.6
)
points(seq_along(ord), theoretical[ord], col = "red", pch = 19)  # Theoretical values
