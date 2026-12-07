
# Introduction

## Overview

This website provides an introduction to statistical methods for
synthesising ecological data and scientific literature, with an emphasis
on Bayesian approaches and their implementation in R with JAGS.

Ecological information is scattered throughout the scientific literature
in various formats. This information is often case-specific and does not
necessarily represent the full range of ecological conditions
encountered in nature. There is no common framework for gathering,
synthesizing, reusing, and generalizing information into visualization.
This lack of structure limits our ability to build upon existing
knowledge and may lead to the loss of valuable information.

EcoPostView was developed to facilitate this process by providing
statistical methods for synthesizing information from multiple sources.

The methodological basis of EcoPostView lies in the synthesis of effect
sizes and model parameters obtained from independent studies, including
parameters from linear models (LMs) and generalized linear models
(GLMs).

EcoPostView provides tools for ecological statistical modelling, with an
emphasis on Bayesian inference, information synthesis, and
visualization. A basic understanding of R is sufficient to use the core
functions, although familiarity with statistical modelling and
probability distributions will help users understand and extend their
applications. The website is still a work in progress, and its content
will gradually be extended.

## R-package installation

To use EcoPostView, users must first install JAGS and the R package
devtools. JAGS can be downloaded from
<https://sourceforge.net/projects/mcmc-jags/>, whereas devtools can be
installed directly from CRAN.

The development version of EcoPostView is available on GitHub and can be
installed using the following R code. Questions, suggestions for
improvements, and reports of technical issues are welcome.

``` r
#install.packages("devtools")
library(devtools)
#> Loading required package: usethis

#install.github("snwikaij/EcoPostView")
library(EcoPostView)
```
