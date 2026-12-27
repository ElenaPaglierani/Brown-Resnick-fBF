
###############################################
# BROWN-RESNICK SIMULATION ON A REGULAR 2D GRID
###############################################

# Threshold stopping adapted from Oesting and Strokorb (2022), Algorithms.R
# https://doi.org/10.1214/20-STS820
# https://github.com/Oesting/Comparative-tour-through-simulation-algorithms-for-max-stable-processes
# Modified on 2026-12-27.
# Distributed under GNU GPL v3. See LICENCES/GPL-3.0.txt.

# Build the grid and store its parameters
fBF_grid <- function(s1, s2, a, c) {
  coord <- as.matrix(expand.grid(s1 = s1, s2 = s2))
  list(s1 = s1, s2 = s2, a = a, c = c, coord = coord, N = nrow(coord))
}

# Fractional Brownian Field simulation function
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

# Generate one anchored spectral profile per row
simu_px_brownresnick <- function(no.simu = 1, idx, grid) {
  res <- matrix(0, nrow = no.simu, ncol = grid$N)

  for (i in seq_len(no.simu)) {
    B.mat <- simulation_fBF(a = grid$a, s1 = grid$s1, s2 = grid$s2, c = grid$c)
    B <- as.vector(t(B.mat))  # Match expand.grid(), with s1 varying fastest

    S <- idx[i]
    dx <- grid$coord[, 1] - grid$coord[S, 1]
    dy <- grid$coord[, 2] - grid$coord[S, 2]

    gamma <- grid$c * (dx^2 + dy^2)^(grid$a / 2)

    res[i, ] <- exp(B - B[S] - gamma)  # Anchor at site S and apply the variance correction
  }
  res
}

####################
# SUM NORMALISATION
####################
# res has one row per simulation and one column per site
simu_sumnormal <- function(no.simu = 1, grid, rel.thresh = 1, calc.err = TRUE) {
  coord <- grid$coord
  N <- nrow(coord)

  stopifnot(rel.thresh > 0)
  stopifnot(rel.thresh <= 1)
  thresh <- rel.thresh * N

  if (calc.err) {
    max.thresh <- N
  } else {
    max.thresh <- thresh
  }

  res <- matrix(0, nrow = no.simu, ncol = N)
  res.full <- matrix(0, nrow = no.simu, ncol = N)
  poi <- rexp(no.simu)
  counter <- rep(0, no.simu)
  counter.full <- rep(0, no.simu)

  # Continue while a future profile can increase at least one site
  while (any(1 / poi * max.thresh > apply(res.full, 1, min))) {
    ind.full <- which(1 / poi * max.thresh > apply(res.full, 1, min))

    counter.full[ind.full] <- counter.full[ind.full] + 1
    N.ind <- length(ind.full)

    S <- sample(1:N, N.ind, replace = TRUE, prob = rep(1 / N, times = N))
    W <- simu_px_brownresnick(no.simu = N.ind, idx = S, grid = grid)
    stopifnot(nrow(W) == N.ind)

    W <- W / rowSums(W)  
    res.full[ind.full, ] <- pmax(
      1 / poi[ind.full] * N * W,
      res.full[ind.full, ]
    )

    ind <- which(1 / poi * thresh > apply(res, 1, min))
    if (length(ind) > 0) {
      res[ind, ] <- res.full[ind, ]
      counter[ind] <- counter.full[ind]
    }

    poi[ind.full] <- poi[ind.full] + rexp(N.ind) 
  }

  if (calc.err) {
    err <- apply(res.full - res, 1, function(x) any(x > 1e-8))
    return(list(
      res = res, spec.counter = counter, Gauss.counter = counter,
      err = err, res.full = res.full, spec.counter.full = counter.full,
      Gauss.counter.full = counter.full
    ))
  } else {
    return(list(res = res, spec.counter = counter, Gauss.counter = counter))
  }
}

####################
# SUP NORMALISATION
####################
# res has one row per simulation and one column per site
simu_supnormal <- function(no.simu = 1, grid, rel.thresh = 1, calc.err = TRUE) {
  coord <- grid$coord
  N <- nrow(coord)

  stopifnot(rel.thresh > 0)
  stopifnot(rel.thresh <= 1)

  if (calc.err) {
    max.thresh <- 1
  } else {
    max.thresh <- rel.thresh
  }

  res <- matrix(0, nrow = no.simu, ncol = N)
  res.full <- matrix(0, nrow = no.simu, ncol = N)
  poi <- rexp(no.simu)
  counter <- rep(0, no.simu)
  counter.full <- rep(0, no.simu)
  Gauss.counter <- rep(0, no.simu)
  Gauss.counter.full <- rep(0, no.simu)
  extr.coeff <- 0

  while (any(1 / poi * max.thresh > apply(res.full, 1, min))) {
    ind.full <- which(1 / poi * max.thresh > apply(res.full, 1, min))
    counter.full[ind.full] <- counter.full[ind.full] + 1
    N.ind <- length(ind.full)

    W <- matrix(NA, nrow = N.ind, ncol = N)
    while (any(is.na(W))) {
      prop.ind <- which(is.na(W[, 1]))
      S <- sample(1:N, length(prop.ind), replace = TRUE, prob = rep(1 / N, times = N))
      W.prop <- simu_px_brownresnick(
        no.simu = length(prop.ind), idx = S, grid = grid
      )

      Gauss.counter.full[ind.full][prop.ind] <-
        Gauss.counter.full[ind.full][prop.ind] + 1

      extr.coeff <- extr.coeff + sum(apply(W.prop, 1, max))
      acc.probab <- apply(W.prop, 1, max) / apply(W.prop, 1, sum)
      coins <- runif(length(prop.ind))
      W[prop.ind[coins < acc.probab], ] <- W.prop[coins < acc.probab, ]
    }

    W <- W / apply(W, 1, max)
    res.full[ind.full, ] <- pmax(
      1 / poi[ind.full] * W,
      res.full[ind.full, ]
    )

    ind <- which(1 / poi * rel.thresh > apply(res, 1, min))
    if (length(ind) > 0) {
      res[ind, ] <- res.full[ind, ]
      counter[ind] <- counter.full[ind]
      Gauss.counter[ind] <- Gauss.counter.full[ind]
    }
    poi[ind.full] <- poi[ind.full] + rexp(N.ind)  
  }

  extr.coeff <- extr.coeff / sum(Gauss.counter.full)
  res.full <- res.full * extr.coeff
  res <- res * extr.coeff

  if (calc.err) {
    err <- apply(res.full - res, 1, function(x) any(x > 1e-8))
    return(list(
      res = res, spec.counter = counter, Gauss.counter = Gauss.counter,
      err = err, res.full = res.full, spec.counter.full = counter.full,
      Gauss.counter.full = Gauss.counter.full
    ))
  } else {
    return(list(res = res, spec.counter = counter, Gauss.counter = Gauss.counter))
  }
}
