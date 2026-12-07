# Example data for prior specification and Bayesian model averaging

Example dataset containing prior information for the meta-analysis of
model parameters.

## Usage

``` r
example3
```

## Format

A data frame containing prior means and standard deviations for the
corresponding model parameters.

## Details

The dataset is used to demonstrate the specification of multiple prior
distributions and Bayesian model averaging.

## See also

[`meta()`](https://snwikaij.github.io/EcoPostView/reference/meta.md),
[`senscheck()`](https://snwikaij.github.io/EcoPostView/reference/senscheck.md)

## Examples

``` r
data(example3)
head(example3)
#> # A tibble: 6 × 7
#>   Levels                        mu1   se1   mu2   se2   mu3   se3
#>   <chr>                       <dbl> <dbl> <dbl> <dbl> <dbl> <dbl>
#> 1 b0_NA_log_Fish                  0  10     0    10     0   10   
#> 2 b0_NA_log_Invertebrates         0  10     0    10     0   10   
#> 3 b0_NA_logit_Fish                0  10     0    10     0   10   
#> 4 b0_NA_logit_Invertebrates       0  10     0    10     0   10   
#> 5 b1_Oxygen_log_Fish              0   0.5   0.3   0.5   0.3  0.15
#> 6 b1_Oxygen_log_Invertebrates     0   0.5   0.3   0.5   0.3  0.15
```
