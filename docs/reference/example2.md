# Example data for meta-analysis of model parameters

Example meta-analytic dataset containing parameter estimates and
associated standard errors obtained from linear and generalized linear
models.

## Usage

``` r
example2
```

## Format

A data frame containing:

- est:

  Estimated model parameter.

- se:

  Standard error of the estimated model parameter.

- parameter:

  Model parameter (b0 or b1).

- predictor:

  Predictor variable.

- link:

  Link function used in the fitted model.

- group:

  Response or organism group.

- n:

  Sample size of the fitted model.

## Details

The dataset is used to demonstrate Bayesian meta-analysis across
different predictors, response groups, and link functions.

## See also

[`meta()`](https://snwikaij.github.io/EcoPostView/reference/meta.md),
[`rescheck()`](https://snwikaij.github.io/EcoPostView/reference/rescheck.md),
[`pdplot()`](https://snwikaij.github.io/EcoPostView/reference/pdplot.md),
[`hop()`](https://snwikaij.github.io/EcoPostView/reference/hop.md)

## Examples

``` r
data(example2)
head(example2)
#> # A tibble: 6 × 9
#>   doi                link  group predictor parameter     est    se     n    mean
#>   <chr>              <chr> <chr> <chr>     <chr>       <dbl> <dbl> <dbl>   <dbl>
#> 1 10.1127/1863-9135… log   Inve… Salinity  b1         0.0697 0.202    10 870.   
#> 2 10.1127/1863-9135… log   Inve… Oxygen    b1         0.319  0.196    10   8.15 
#> 3 10.1127/1863-9135… log   Inve… Sediment  b1         0.258  0.164    10   0.385
#> 4 10.1127/1863-9135… logit Inve… Salinity  b1        -0.950  0.723    10 870.   
#> 5 10.1127/1863-9135… logit Inve… Oxygen    b1        -0.136  0.353    10   8.15 
#> 6 10.1127/1863-9135… logit Inve… Sediment  b1         0.266  0.309    10   0.385
```
