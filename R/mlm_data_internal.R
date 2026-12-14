#' @name mlm_data_internal
#'
#' @title Internal Methods for MLM Data Objects.
#'
#' @description Here we document some of the non-user-facing methods
#'   needed to implement the MLM data classes.
#'
#' @param dat An \sQuote{mlm_data} object
#'
#' @param b A numeric vector of length J, where J is the number of
#'   variables in the MLM data object.
#' 
#' @return \code{compute_XtXb} returns a numeric vector of length J.
#' 
#' @seealso \link{mlm_data}
#'
#' @export
#'
#' @keywords internal
#' 
compute_XtXb <- function (dat, b)
  UseMethod("compute_XtXb")

#' @rdname mlm_data_internal
#' 
#' @importFrom stats setNames
#' 
#' @export
#' 
compute_XtXb.mlm_full_data <- function (dat, b)
  setNames(drop(t(dat$X %*% b) %*% dat$X),
           variable.names(dat))

#' @rdname mlm_data_internal
#'
#' @importFrom stats setNames
#' 
#' @export
#'
compute_XtXb.mlm_summary_data <- function (dat, b)
  setNames(drop(dat$XtX %*% b),
           variable.names(dat))
