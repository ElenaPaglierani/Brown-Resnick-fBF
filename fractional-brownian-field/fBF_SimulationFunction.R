#################################################
# SIMULATE AN ISOTROPIC FRACTIONAL BROWNIAN FIELD 
#################################################

# Kroese and Botev (2015), Spatial Process Simulation, Section 12.4.4.
# https://doi.org/10.1007/978-3-319-10064-7_12
#
# The semivariogram is gamma(h) = c * ||h||^a, with 0 < a < 2 and c > 0.
# Use increasing, equally spaced axes starting at zero.
# In the result, rows follow s2 and columns follow s1.

simulation_fBF <- function(a, s1, s2, c) {
  H <- a / 2
  R <- if (a <= 1.5) 1 else 2
  n <- length(s1)
  m <- length(s2)

  A <- max(s1) - min(s1)
  B <- max(s2) - min(s2)
  stopifnot(A > 0, B > 0, n >= 2, m >= 2, H > 0, H < 1)

  # Auxiliary stationary covariance from Equation (12.18)
  psi <- function(s, t, R, alpha) {
    if (alpha <= 1.5) {
      beta <- 0
      c2 <- alpha / 2
      c0 <- 1 - alpha / 2
    } else {
      beta <- alpha * (2 - alpha) / (3 * R * (R^2 - 1))
      c2 <- (alpha - beta * (R - 1)^2 * (R + 2)) / 2
      c0 <- beta * (R - 1)^3 + 1 - c2
    }

    h <- sqrt((s[1] - t[1])^2 + (s[2] - t[2])^2)

    if (h <= 1) {
      output <- c0 - h^alpha + c2 * h^2
    } else if (h <= R) {
      output <- beta * (R - h)^3 / h
    } else {
      output <- 0
    }

    return(list(output = output, c0 = c0, c2 = c2))
  }

  # Simulate the auxiliary Gaussian field by circulant embedding
  circulant_embedding_2d <- function(s1, s2, R, H) {
    n <- length(s1)
    m <- length(s2)

    Rows <- matrix(0, nrow = m, ncol = n)
    for (i in 1:n) {
      for (j in 1:m) {
        Rows[j, i] <- psi(
          c(s1[i], s2[j]), c(s1[1], s2[1]), R, 2*H
        )$output
      }
    }

    fft2 <- function(x) {
      t(mvfft(t(mvfft(x))))
    }

    BlkCirc_row <- rbind(
      cbind(Rows, Rows[, (n-1):2]),
      cbind(Rows[(m-1):2, ], Rows[(m-1):2, (n-1):2])
    )

    lam <- Re(fft2(BlkCirc_row)) / (4 * (m-1) * (n-1))
    lam <- sqrt(pmax(lam, 0))

    Z <- matrix(complex(
      real = rnorm(2*(m-1) * 2*(n-1)),
      imaginary = rnorm(2*(m-1) * 2*(n-1))
    ),
    nrow = 2*(m-1), ncol = 2*(n-1))

    F <- fft2(lam * Z)
    F <- F[1:m, 1:n]

    return(F)
  }

  # Rescale the grid to unit diameter before embedding
  corners <- expand.grid(s1 = range(s1), s2 = range(s2))
  L <- max(dist(corners))

  u1 <- s1 / L
  u2 <- s2 / L

  # Extend each axis to the covariance range at the same spacing
  du1 <- u1[2] - u1[1]
  du2 <- u2[2] - u2[1]
  n_aux <- max(3, ceiling(R / du1) + 1)
  m_aux <- max(3, ceiling(R / du2) + 1)
  s1_aux <- seq(0, by = du1, length.out = n_aux)
  s2_aux <- seq(0, by = du2, length.out = m_aux)

  result <- psi(c(0, 0), c(0, 0), R, 2*H)
  c2 <- result$c2

  F <- circulant_embedding_2d(s1_aux, s2_aux, R, H)
  F <- F[1:m, 1:n, drop = FALSE]
  X_hat <- Re(F)

  # Add the Gaussian correction for the quadratic covariance term
  z1 <- rnorm(1)
  z2 <- rnorm(1)

  correction <- outer(u2 * z2, u1 * z1, FUN = "+")

  X_tilda_unit <- X_hat - X_hat[1, 1] + sqrt(2*c2) * correction
  # Restore the original grid scale and apply the semivariogram scale c
  X_tilda <- L^H * X_tilda_unit

  return(sqrt(c)*X_tilda)
}
 