# Get Bayes Factor

This simple function only works when one uses at least two priors in the
meta function. It returns a table with the number of simulation from
each prior or the fraction of the simulates. Dividing one by the other
would then generate the "Stochastic" Bayes factor. It is not a 'true'
Bayes Factor, because normaly the prior odds Are treated as fixed. Since
there is no focus on hypothesis testing via Bayes Factors this is not a
major concern, but it gives a good posterior description of what prior
model is most plausible.

## Usage

``` r
get_BF(object, prior_names = NULL)
```

## Arguments

- object:

  Model object from the meta function

- prior_names:

  names to place above the priors in the table
