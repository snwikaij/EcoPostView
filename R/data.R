#' Example data for meta-analysis of effect sizes
#'
#' Example meta-analytic dataset used to demonstrate Bayesian
#' meta-analysis of effect sizes, inclusion of moderators,
#' assessment of statistical bias, and bias adjustment.
#'
#' @format A data frame containing:
#' \describe{
#'   \item{est}{Estimated effect size.}
#'   \item{se}{Standard error of the estimated effect size.}
#'   \item{mod}{Moderator variable.}
#' }
#'
#' @examples
#' data(example1)
#' head(example1)
#'
#' @seealso [meta()], [rescheck()]
#' @keywords datasets
"example1"


#' Example data for meta-analysis of model parameters
#'
#' Example meta-analytic dataset containing parameter estimates
#' and associated standard errors obtained from linear and
#' generalized linear models.
#'
#' The dataset is used to demonstrate Bayesian meta-analysis
#' across different predictors, response groups, and link functions.
#'
#' @format A data frame containing:
#' \describe{
#'   \item{est}{Estimated model parameter.}
#'   \item{se}{Standard error of the estimated model parameter.}
#'   \item{parameter}{Model parameter (b0 or b1).}
#'   \item{predictor}{Predictor variable.}
#'   \item{link}{Link function used in the fitted model.}
#'   \item{group}{Response or organism group.}
#'   \item{n}{Sample size of the fitted model.}
#' }
#'
#' @examples
#' data(example2)
#' head(example2)
#'
#' @seealso [meta()], [rescheck()], [pdplot()], [hop()]
#' @keywords datasets
"example2"


#' Example data for prior specification and Bayesian model averaging
#'
#' Example dataset containing prior information for the
#' meta-analysis of model parameters.
#'
#' The dataset is used to demonstrate the specification of
#' multiple prior distributions and Bayesian model averaging.
#'
#' @format A data frame containing prior means and standard
#' deviations for the corresponding model parameters.
#'
#' @examples
#' data(example3)
#' head(example3)
#'
#' @seealso [meta()], [senscheck()]
#' @keywords datasets
"example3"
