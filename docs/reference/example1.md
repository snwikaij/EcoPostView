# Example data for meta-analysis of effect sizes

Example meta-analytic dataset used to demonstrate Bayesian meta-analysis
of effect sizes, inclusion of moderators, assessment of statistical
bias, and bias adjustment.

## Usage

``` r
example1
```

## Format

A data frame containing:

- est:

  Estimated effect size.

- se:

  Standard error of the estimated effect size.

- mod:

  Moderator variable.

## See also

[`meta()`](https://snwikaij.github.io/EcoPostView/reference/meta.md),
[`rescheck()`](https://snwikaij.github.io/EcoPostView/reference/rescheck.md)

## Examples

``` r
data(example1)
head(example1)
#>      est         se         mod
#> 1 -0.388 0.18391253 -0.02622388
#> 2 -0.213 0.09631394 -0.11511026
#> 3 -0.365 0.14983196 -0.22225653
#> 4 -0.470 0.18248494  0.02053545
#> 5 -0.413 0.14855903 -0.10914890
#> 6 -0.308 0.10378275 -0.17408495
```
