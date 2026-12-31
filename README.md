# Fractional Brownian fields and Brown–Resnick simulation in R

R scripts for simulating fractional Brownian fields and Brown–Resnick
max-stable processes on regular two-dimensional grids.

## Fractional Brownian fields

To check the field simulation, compare the empirical semivariogram
with the theoretical semivariogram at selected distances between sites.

- [`fBF_SimulationFunction.R`](fractional-brownian-field/fBF_SimulationFunction.R)
  simulates an isotropic fractional Brownian field by circulant embedding.
- [`Simulate_fBF.R`](fractional-brownian-field/Simulate_fBF.R)
  simulates 1,000 fields and prints the empirical and theoretical
  semivariogram values for selected pairs of sites.
- [`fBF_Semivariogram_SimulationCheck.R`](fractional-brownian-field/fBF_Semivariogram_SimulationCheck.R)
  repeats the experiment 100 times. Each repetition averages over 1,000
  simulated fields to obtain one semivariogram estimate per pair of sites.
  Each boxplot shows the 100 estimates for one pair, with the theoretical
  value marked in red.

## Brown–Resnick processes

- [`BrownResnick_SimulationFunctions.R`](brown-resnick/BrownResnick_SimulationFunctions.R)
  implements the sum- and sup-normalisation simulation algorithms.
- [`Simulate_BrownResnick.R`](brown-resnick/Simulate_BrownResnick.R)
  sets the grid and model parameters and runs the simulation.
- [`BrownResnick_SimulationChecks.R`](brown-resnick/BrownResnick_SimulationChecks.R)
  checks the margins using quantile comparisons and a Q–Q plot on the
  Gumbel scale. It also compares pairwise extremal coefficients estimated
  from joint probabilities and from the madogram with the theoretical curve.

## Running the scripts

Run the scripts in R from the main repository folder using `source()` with
the file path shown above. For the Brown–Resnick checks, install `car` with
`install.packages("car")` and run `Simulate_BrownResnick.R` before
`BrownResnick_SimulationChecks.R` in the same R session.

## References

- Kroese and Botev (2015), *Spatial Process Simulation*. [DOI](https://doi.org/10.1007/978-3-319-10064-7_12)
- Oesting and Strokorb (2022), *A Comparative Tour through the Simulation Algorithms for Max-Stable Processes*. The threshold-stopping routines are adapted from their code. [DOI](https://doi.org/10.1214/20-STS820) · [Code and licence](https://github.com/Oesting/Comparative-tour-through-simulation-algorithms-for-max-stable-processes)
