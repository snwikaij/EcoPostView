# Extract ABC values

Extract ABC values

## Usage

``` r
extrabc(
  obj,
  dist_threshold = NULL,
  warning = 50,
  interval = 0.9,
  n_dens = 100,
  line_position = 1.96,
  lab_size = 4,
  bin_limit = 6,
  bin_width = 0.5,
  xpos = 10,
  ypos_lim = 0.99,
  alpha_dens = 0.3
)
```

## Arguments

- obj:

  An object from the abctoz function

- dist_threshold:

  A threshold to accept the number of iterations

- warning:

  Gives a warning when the number of accepted simulation is \< warning

- interval:

  Interval level

- n_dens:

  Number of density curves to generate

- line_position:

  The position of the vertical line in the histogram

- lab_size:

  Text size of the label within the plot

- bin_limit:

  The limit to which the bins in the histogram extend

- bin_width:

  The width of the bins in the histogram

- xpos:

  Values for position of text along x-axis

- ypos_lim:

  A value in fraction of the maximum density that indicates limits of
  the y-axis

- alpha_dens:

  Transparency of the density lines
