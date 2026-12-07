# Aproximated Bayesian Computation to derive Z (ABC-to-z)

Aproximated Bayesian Computation to derive Z (ABC-to-z)

## Usage

``` r
abctoz(
  p,
  operator = NULL,
  nsim = 1e+05,
  prior_mu = c(1, 1),
  prior_sd = c(1, 2),
  prior_threshold = c(1.96, 0.1),
  prior_cens = c(1, 1.5),
  distribution = "z",
  density_steps = 100,
  seed = 1
)
```

## Arguments

- p:

  A numeric vector of p-values

- operator:

  A vector that contains either \<, \> or NA (exact p-value)

- nsim:

  Number of simulations

- prior_mu:

  Prior values for mu(Z) following a truncated (0) normal distribution,
  which needs to notated c(mean, sd)

- prior_sd:

  Prior values for sd(Z) following a gamma distribution, which needs to
  be notated c(shape, rate)

- prior_threshold:

  Prior values for the threshold for 'significance'

- prior_cens:

  Prior values for the fractions of censored samples following a beta
  distribution, which needs to be notated as c(alpha, beta)

- distribution:

  Either z-distribution or shifted t-distribution with 1 df

- density_steps:

  An argument that determines the number of steps of the density
  function to derive the fit of the simulated to the data

- seed:

  Set the seed
