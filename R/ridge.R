#' @name ridge_regression
#'
#' @aliases ridge
#' 
#' @title Ridge Regression
#'
#' @description Compute the \emph{maximum a posteriori} (MAP) estimate
#'   of the regression coefficients in a ridge regression model. The
#'   MAP is estimated using the conjugate gradients (CG)
#'   algorithm. This modeling interface is intentionally simple
#'   because this is used mainly to illustrate some key principles
#'   of the ebverse rather than to implement a detailed ridge
#'   regression analysis.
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
#'   objects of class \sQuote{ridge} storing the state of the ridge
#'   regression model fit. It is a list with the following elements:
#'
#'   \item{shrinkage_level}{The chosen shrinkage level.}
#'
#'   \item{b}{The current coefficients estimate.}
#'
#'   \item{converged}{If \code{converged = TRUE}, the tolerance
#'     setting was satified when the model fitting was performed.}
#' 
#'   \item{control}{A list containing the settings that affect how the
#'     model fitting is performed. See \sQuote{Details} for more
#'     information.}
#' 
#' @details Here we define ridge regression as a multiple linear
#'   regression model of an outcome y, \eqn{y = Xb + e}, \eqn{e \sim
#'   N(0, \sigma^2 I)}, in which the estimate of b is obtained by
#'   solving for \code{b} in the following J x J system of linear 
#'   equations:
#'   \deqn{(X^TX + a I) b = X^Ty,}
#'   where I denotes the J x J identity matrix, and
#'   \eqn{a \ge 0} is the shrinkage level. This system of linear
#'   equations is solved numerically using conjugate gradients.
#'
#'   The \code{control} argument is a list in which the named
#'   components override the default model-fitting settings. The
#'   default settings defined in a separate function,
#'   \code{susie_ridge_default}. The model-fitting options
#'   are as follows:
#'   \describe{
#'
#'   \item{\code{verbose}}{When \code{verbose != "none"}, progress on
#'     the model fitting is outputted to the console.}
#'
#'   \item{\code{tol}}{Setting used to assess convergence of the
#'     iterative solver for obtaining the MAP estimate of the
#'     coefficients; the convergence criterion is satisfied when the
#'     largest (absolute) residual is less than \sQuote{tol}.}
#' 
#'   \item{\code{maxiter}}{Terminate the model fitting after reaching
#'     this many iterations.}
#' 
#'   }
#' 
#' The following information about the model fitting progress is
#' printed to the console when \code{control$verbose = "detailed"}:
#'   \enumerate{
#' 
#'     \item \sQuote{iter}, iteration number.
#'
#'     \item \sQuote{max(res)}, the largest absolute residual.
#'
#' }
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
