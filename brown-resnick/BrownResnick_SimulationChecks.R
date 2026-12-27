
################
# CHECK SETTINGS
################

# The marginal checks compare simulated quantiles with standard Gumbel quantiles. 
# The Q-Q plot uses the car package.
# The dependence checks compare two estimates of the pairwise extremal
# coefficient with the theoretical curve. 

# Run brown-resnick/Simulate_BrownResnick.R first
set.seed(456)  

Z <- fit_sum$res  # Rows are realisations and columns are grid sites

n_marginal_sites <- min(40, ncol(Z))
n_dependency_sites <- min(20, ncol(Z))
p <- 0.5  # Use the theoretical median for the joint-probability check

point_col <- "grey20"
theory_col <- "steelblue"

#################
# MARGINAL CHECKS 
#################

Y <- log(Z)  # Transform unit Frechet margins to the standard Gumbel scale

qgumbel <- function(p) -log(-log(p))
dgumbel <- function(x) exp(-x - exp(-x))

probs <- c(0.25, 0.50, 0.75)  
sites <- sort(sample.int(ncol(Y), n_marginal_sites))
q_emp <- t(apply(Y[, sites, drop = FALSE], 2, quantile, probs = probs))
x <- seq_along(sites)
q_teo <- qgumbel(probs)

# First quantile, median and third quantile
matplot(
  x, q_emp,
  type = "p", pch = 16, cex = 0.7, col = point_col,
  xaxt = "n", ylim = range(q_emp, q_teo),
  main = "Marginal quantiles on the Gumbel scale",
  xlab = "Grid site", ylab = "Gumbel quantile"
)
axis(1, at = x, labels = sites, las = 2, cex.axis = 0.8)
abline(h = q_teo, col = theory_col, lty = 2)  # Theoretical Gumbel quartiles

# QQ plot
qq_site <- sample.int(ncol(Y), 1)
car::qqPlot(
  Y[, qq_site],
  distribution = "gumbel",
  line = "none", envelope = TRUE, id = FALSE,
  pch = 16, cex = 0.7, col = point_col,
  main = sprintf("Gumbel Q-Q plot for site %d", qq_site),
  xlab = "Theoretical Gumbel quantiles", ylab = "Empirical quantiles"
)
abline(0, 1, col = theory_col, lty = 2)  # Reference for standard Gumbel margins

###################
# DEPENDENCY CHECKS
###################

dep_sites <- sort(sample.int(ncol(Y), n_dependency_sites))
pairs <- combn(dep_sites, 2)  # Use these same pairs for both estimators
site_1 <- pairs[1, ]
site_2 <- pairs[2, ]

delta <- grid$coord[site_1, , drop = FALSE] - grid$coord[site_2, , drop = FALSE]
distance <- sqrt(rowSums(delta^2))  # Distinct pairs can share the same distance

# Joint probabilities. Estimate C_ij(p, p) by counting joint non-exceedances.
q <- qgumbel(p)
both_below <- (Y[, site_1, drop = FALSE] <= q) & (Y[, site_2, drop = FALSE] <= q)
C_emp <- colMeans(both_below)
theta_emp <- rep(NA_real_, length(C_emp))  # log(C_emp) needs a positive count
positive_count <- C_emp > 0
theta_emp[positive_count] <- log(C_emp[positive_count]) / log(p)

# Madogram. Rank the realisations at each site once, then match rows by pair.
sqrt_percentiles <- sqrt(apply(Y, 2, rank) / nrow(Y))
differences <- sqrt_percentiles[, site_1, drop = FALSE] - sqrt_percentiles[, site_2, drop = FALSE]
nu <- colMeans(abs(differences)) / 2
theta_mad <- (2 + 3 * nu) / (2 - 6 * nu)

# The model uses a semivariogram, which is half the Gaussian increment variance.
gamma_teo <- grid$c * distance^grid$a
theta_teo <- 2 * pnorm(sqrt(gamma_teo / 2))

results <- data.frame(site_1, site_2, distance, C_emp, theta_emp, theta_mad, theta_teo)
results <- results[order(results$distance), ]  # Sort before drawing the reference curve

theta_limits <- range(theta_emp, theta_mad, theta_teo, finite = TRUE)

plot(
  results$distance, results$theta_emp,
  pch = 16, cex = 0.5, col = point_col, ylim = theta_limits,
  main = "Extremal coefficient from joint probabilities",
  xlab = "Distance between sites",
  ylab = expression("Extremal coefficient " * theta)
)
lines(results$distance, results$theta_teo, col = theory_col, lty = 2)

plot(
  results$distance, results$theta_mad,
  pch = 16, cex = 0.5, col = point_col, ylim = theta_limits,
  main = "Extremal coefficient from the madogram",
  xlab = "Distance between sites",
  ylab = expression("Extremal coefficient " * theta)
)
lines(results$distance, results$theta_teo, col = theory_col, lty = 2)
