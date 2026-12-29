#' @name mlm_summary_data
#'
#' @title Summary Data for Multiple Linear Regression Models
#'
#' @description TO DO: Add description here. (Wait until the
#'   functionality is more fully implemented.)
#' 
#' @param z A vector of z-scores (not yet implemented).
#'
#' @param R A J x J correlation matrix.
#'
#' @param bhat A vector of length J containing least-squares estimates
#'   of the coefficients (e.g., estimated using \code{\link[stats]{lm}}).
#'
#' @param sehat A vector of length J containing the standard errors
#'   of the least-squares estimates.
#' 
#' @param n The number of samples.
#'
#' @param var_y This should be equal to \code{sum(y^2)/(n-1)}.
#'   If y has a mean of zero, this should be the same as
#'   \code{var(y)}.
#'
#' @param df.residual The residual degrees of freedom from estimation
#'   of the coefficients, e.g., using \code{\link[stats]{lm}}.
#'
#' @param check_R If \code{check_R = TRUE}, check whether \code{R} is
#'   symmetric and positive definite, and if not produce a warning
#'   saying that it might not be. This check could be
#'   computationally intensive for large R, and therefore might want
#'   to be avoided in that case (at your own risk, of course).
#'
#' @param check_R_tol A non-negative number specifying the stringency
#'   of the checks of the R matrix; smaller values will result in
#'   more stringent checks.
#' 
#' @return \code{prepare_mlm_summary_data} returns an
#'   \sQuote{mlm_summary_data} object, inheriting from the
#'   \sQuote{mlm_data} class. See \link{mlm_data} for details.
#' 
#' @seealso \link{mlm_data}, \link{generate_mlm_data}
#'
#' @examples
#' # TO DO: Add one or several examples.
#' 
#' @importFrom stats setNames
#' 
#' @export
#'
prepare_mlm_summary_data <- function (z, R, bhat, sehat, n, var_y,
                                      df.residual = n - 2, 
                                      check_R = TRUE, check_R_tol = 1e-8) {
  #  
  # NOTES:
  # - Handle situation when n and/or var_y are missing.
  # - Give messages/warnings to tell user what is going on.
  # - See susie_rss.R.
  # - Assume n is provided, but not necessarily var_y.
  #
  # TO DO:
  # - Check that susie with z-scores produces the same result as
  #   susie with full data when X is standardized. (I don't think 
  #   Y needs to be standardized so long as var_y is provided?)
  #
  if (!missing(z))
    stop("z-scores are not yet implemented")
  
  # Check and process the inputs.  
  if (!(is.numeric(bhat) & 
        length(bhat) > 1 & 
        is.numeric(sehat) & 
        length(bhat) == length(sehat)))
    stop("bhat and sehat should be vectors of the same length")
  if (is.null(names(bhat)) | 
      is.null(names(sehat)))
    stop("bhat and sehat should have named elements")
  if (any(names(bhat) != names(sehat)))
    stop("variable names in bhat and sehat do not match")
  J <- length(bhat)
  if (any(sehat <= 0))
    stop("standard errors sehat should be positive")
  if (n < 2)
    stop("sample size (n) should be 2 or greater")
  if (var_y <= 0)
    stop("var_y should be positive")
  if (!(is.matrix(R) & 
        NROW(R) == J & 
        NCOL(R) == J))
    stop("R should be a J x J symmetric matrix, J = number of variables")
  if (is.null(rownames(R)) | 
      is.null(colnames(R)))
    stop("Row and columns of R should be named")
  if (any(rownames(R) != names(bhat)) |
      any(colnames(R) != names(bhat)))
    stop("row and column names in R do not match bhat, shat")
  if (storage.mode(R) != "double")
    storage.mode(R) <- "double"
  # storage.mode(z)   <- "double"
  storage.mode(bhat)  <- "double"
  storage.mode(sehat) <- "double"
  n           <- as.double(n)
  var_y       <- as.double(var_y)
  df.residual <- as.double(df.residual)

  # Check that R is symmetric and positive definite.
  # The check for positive definiteness follows mvrnorm from the 
  # MASS package.
  if (check_R) {
    if (n > 1000)
      message("R is large, and therefore the checks on R may take some ",
              "time. Consider skipping these checks by setting check_R = ",
              "FALSE",domain = NA)
    if (any(abs(R - t(R))/max(R) > check_R_tol))
      warning("R does not appear to be symmetric, but proceeding anyhow",
              domain = NA)
    res <- eigen(R,symmetric = TRUE)
    v <- res$values
    if (!all(v >= -check_R_tol * abs(v[1])))
      warning("R does not appear to be positive definite, but ",
              "proceeding anyhow",domain = NA)
  } else 
    message("By setting check_R = FALSE, you have skipped the checks on R, ",
            "and thereby accept the risks of skipping these checks")

  # See Lemma 1 of the susie-rss paper (Zou et al 2022 PLoS 
  # Genetics). 
  z     <- bhat/sehat                      # z-scores
  sigma <- var_y*(n-1)/(z^2 + df.residual) # residual variances
  d     <- sqrt(sigma)/sehat               # cov2cor scaling
  shat  <- 1/d^2                           # bhat variances
  XtX   <- t(R * d) * d                     
  XtX   <- (XtX + t(XtX))/2
  ss    <- prepare_ser_data(bhat = bhat,shat = shat,residual_variance = 1)

  # Prepare the output.
  dat <- list(n     = n,
              nvar  = J,
              XtX   = XtX,
              var_y = var_y,
              ss    = ss,
              xs    = setNames(rep(1,J),names(bhat)))
  class(dat) <- c("mlm_summary_data","mlm_data","list")
  return(dat)
}

#' @rdname mlm_summary_data
#' 
#' @param dat An object of class \sQuote{mlm_summary_data}.
#'
#' @param \dots Other arguments.
#' 
#' @export 
#' 
sample.names.mlm_summary_data <- function (dat, ...) {
  warning("mlm_summary_data objects do not contain sample-level data, ",
          "including sample names",domain = NA)
  return(as.character(NA))
}

#' @rdname mlm_summary_data
#'
#' @param object An object of class \sQuote{mlm_summary_data}.
#' 
#' @importFrom stats variable.names
#'
#' @export
#'
variable.names.mlm_summary_data <- function (object, ...)
  rownames(object$ss)

#' @rdname mlm_summary_data
#' 
#' @export
#' 
summary.mlm_summary_data <- function (object, ...) {
  out <- list(n = object$n,nvar = object$nvar)
  class(out) <- c("summary_mlm_summary_data","list")
  return(out)
}

#' @rdname mlm_summary_data
#'
#' @param x An object of class \sQuote{mlm_summary_data}.
#' 
#' @export
#' 
print.summary_mlm_summary_data <- function (x, ...) {
  cat(sprintf("Summary data for MLM models with %d variables.\n",x$nvar))
  cat(sprintf("The sample size is %d.\n",x$n))
  return(invisible(x))
}

#' @rdname mlm_summary_data
#' 
#' @export
#' 
print.mlm_summary_data <- function (x, ...) {
  print(summary(x))
  return(invisible(x))
}
