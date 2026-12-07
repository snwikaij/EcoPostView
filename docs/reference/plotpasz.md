# Plot p-values as z-values

Plot p-values as z-values

## Usage

``` r
plotpasz(
  p,
  operator = NULL,
  plot_operator = T,
  line_position = 1.96,
  bin_limit = 6,
  bin_width = 0.5
)
```

## Arguments

- p:

  a vector of numeric p-values

- operator:

  an operator indication \< or \>

- plot_operator:

  the operators =, \< or \> as a stacked barplot

- line_position:

  postion of the vertical line

- bin_limit:

  maximum value on the x-axis for the bins

- bin_width:

  width of the of the bins
