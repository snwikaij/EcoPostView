# Sensitivity check

Sensitivity check

## Usage

``` r
senscheck(
  mod1,
  mod0,
  interval = 0.9,
  order_predictor = NULL,
  order_group = NULL,
  xlab = "Log(P(M1|Data, Info)/P(M0|Data, Info))"
)
```

## Arguments

- mod1:

  First model preferable the model fitted using clearly defined priors

- mod0:

  An empty model only using a vague prior

- interval:

  What credibility level to display

- order_predictor:

  The order of the predictors

- order_group:

  The order of the groups

- xlab:

  The x-label text
