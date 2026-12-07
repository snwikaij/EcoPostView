# 

## Introduction

Ecological information is scattered throughout the scientific literature
in various formats. This information is often case-specific and does not
necessarily represent the full range of ecological conditions
encountered in nature. Consequently, the applicability of ecological
models and the generalizability of their associated claims remain
limited. Moreover, ecology lacks a common framework for gathering,
synthesizing, reusing, and generalizing information into interpretable
and predictive models. This lack of structure limits our ability to
build upon existing knowledge and may lead to the loss of valuable
information.

As ecologists, we aim not only to explain individual observations but
also to learn iteratively from these observations and apply what we have
learned across a broader range of ecological conditions. Logic,
mathematics, and statistics provide tools for expressing ecological
relationships explicitly, formulating testable propositions, quantifying
uncertainty, and generating predictions. EcoPostView was developed to
facilitate this process by providing statistical methods for
synthesizing information from multiple sources.

The methodological basis of EcoPostView lies in the synthesis of effect
sizes and model parameters obtained from independent studies, including
parameters from linear models (LMs) and generalized linear models
(GLMs). The package uses Bayesian methods to combine this information
into meta-analytic models while accounting for uncertainty and, where
appropriate, between-study heterogeneity. Researchers can subsequently
visualize these models, generate predictions, and evaluate their
predictive performance using new data (see, for example,
<https://snwikaij.shinyapps.io/ppmn>). The underlying aim is to develop
a cumulative understanding of ecological relationships by integrating
existing and newly acquired information.

EcoPostView provides tools for ecological statistical modelling, with an
emphasis on Bayesian inference, information synthesis, prediction, and
visualization. A basic understanding of R is sufficient to use the core
functions, although familiarity with statistical modelling and
probability distributions will help users understand and extend their
applications. Both the package and this website are under active
development, and their content and functionality may change over time.

### R-package installation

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
```

    ## Loading required package: usethis

``` r
#install.github("snwikaij/EcoPostView")
library(EcoPostView)
```
