#' @name ridge_regression
#'
#' @aliases ridge
#' 
#' @title Ridge Regression
#'
#' @description Add brief description here. Explain that this is
#'   intentionally simple because this is used more to illustrate
#'   key ideas of the ebverse interface rather than a fully
#'   implemented ridge regression method.
#' 
#' @param variable.names The names of the variables in the
#'   ridge regression model.
#'
#' @param b Initial estimate or \dQuote{guess} of the regression
#'   coefficients.
#'
#' @param shrinkage_level Tuning parameter that controls the amount of
#'   shrinkage.
#'
#' @return \code{init_ridge_model} and \code{fit_ridge_model} return
#'     objects of class \sQuote{ridge} storing the state of the ridge
#'     regression model fit. It is a list with the following elements:
#'
#'   \item{shrinkage_level}{Describe the "shrinkage_level" output here.}
#'
#'   \item{b}{Describe the "b" output here.}
#'
#'   \item{converged}{Describe the "converged" output here.}
#' 
#'   \item{control}{A list containing the settings that affect how the
#'     model fitting is performed. See \sQuote{Details} for more
#'     information.}
#' 
#' @details Here we define ridge regression as a multiple linear
#'   regression model of an outcome y, \eqn{y = Xb + e}, \eqn{e \sim
#'   N(0, \sigma^2 I)}, in which the estimate of b is obtained by
#'   solving for \code{b} in the following J x J system linear of
#'   equations:
#'   \deqn{(X^TX + a I) b = X^Ty,}
#'   where I denotes the J x J identity matrix, and
#'   \eqn{a \ge 0} is the shrinkage level.
#' 
#' @seealso \link{mlm_data}
#' 
#' @examples
#' # TO DO: Add one or several examples.
#'
#' @importFrom utils modifyList
#' 
#' @export
#'
init_ridge_model <- function (variable.names, 
                              b = rep(0,length(variable.names)),
                              shrinkage_level = 0.01,
                              control = list()) {
   
  # Basic checks and processing of the inputs.
  nvar <- length(variable.names)
  if (length(b) != nvar)
    stop("variable.names and b should be the same length",domain = NA)
  if (shrinkage_level < 0)
    stop("shrinkage_level should be zero or greater",domain = NA)
  names(b) <- variable.names
  control <- modifyList(ridge_control_default(),control,keep.null = TRUE)

  # Initialize the ridge regression model.
  fit <- list(shrinkage_level = shrinkage_level,
              b               = b,
              converged       = as.logical(NA),
              control         = control)
  class(fit) <- c("ridge","list")
  return(fit)
}

#' @rdname ridge_regression
#' 
#' @export
#' 
ridge_control_default <- function()
    list(maxiter = 10,
         tol     = 1e-6,
         verbose = "detailed")

#' @rdname ridge_regression
#'
#' @param fit An object of class \sQuote{ridge} that captures the
#'   state of ridge regression fit, typically the output from
#'   running \sQuote{init_ridge_model}, or an output from a previous
#'   call to \code{fit_ridge_model}.
#'
#' @param dat An object of class \sQuote{mlm_data}, for example the
#'   output from a call to \code{\link{prepare_mlm_full_data}} or
#'   \code{\link{prepare_mlm_summary_data}}. See \link{mlm_data}
#'   for other ways to create \sQuote{mlm_data} objects.
#'
#' @param return_data If \code{return_data = TRUE}, the input data are
#'   included in the output.
#' 
#' @export
#' 
fit_ridge_model <- function (fit, dat, return_data = missing(dat)) {
  #
  # TO DO:
  # - Carefully document the inputs and outputs, including "control".
  # - Also document the console output when verbose = TRUE.
  # - Create ridge_demo.Rmd.
  # - Implement a summary method.
  # - Implement a coef method.
  # - Implement a predict.ridge method.
  #
  # Basic checks and processing of the inputs.
  if (!inherits(fit,"ridge"))
    stop("'fit' should be an object of class 'ridge'",domain = NA)
  if (!inherits(dat,"mlm_data"))
    stop("'dat' should be an object of class 'mlm_data'",domain = NA)
  force(return_data)
  if (missing(dat)) {
    if (is.null(fit$dat))
      stop("the data were not provided",domain = NA)
    dat <- fit$dat
  }  

  # Solve for b using conjugate gradients.
  varnames <- names(fit$b)
  compute_Ax_ridge <- function (b)
    drop(compute_XtXb(dat,b) + fit_eb$shrinkage_level * b)
  z <- dat$ss$bhat / dat$ss$shat
  res <- cg(compute_Ax_ridge,z,fit$b,maxiter = fit$control$maxiter,
            tol = fit$control$tol,verbose = fit$control$verbose)
  fit$b <- res$x
  names(fit$b) <- varnames
  fit$converged <- res$converged

  # Prepare the final output.
  if (return_data)
    fit$dat <- dat
  else
    fit["dat"] <- NULL
  return(fit)
}
