#' @name generate_mlm_data
#' 
#' @title Simulate Data for Multivariate Linear Regression Models
#'
#' @description Add description here.
#'
#' @param n The number of data points to simulate.
#'
#' @param nvar The number of variables to simulate.
#'
#' @param num_numzero The number of variables that have nonzero
#'    coefficients. Setting this to zero will generate a data set
#'    in which none of the variables affect the regression outcome.
#'
#' @param variables_simulator Specifies the variables simulator by
#'   name or by function. If it is a function, the function must
#'   take two input arguments, the number of samples (n) and the
#'   number of variables (nvar), and return an n x nvar matrix
#'   containing the simulated variables. \code{variables_simulator =
#'   "correlated"} calls \code{simulate_correlated_variables} with
#'   default settings; \code{variables_simulator = "decaying"}
#'   calls \code{simulate_variables_decaying_cor} with default
#'   settings; and \code{variables_simulator = "grouped"} calls
#'   \code{simulate_correlated_variables} with default settings.
#'
#' @param coef_simulator TO DO.
#' 
#' @return TO DO: Describe the return value here.
#'
#'   \code{simulate_correlated_variables} returns a matrix of samples
#'   drawn from the multivariate normal distribution with zero mean
#'   and covariance matrix S. S is a matrix with 1 along the diagonal,
#'   and the off-diagonal entries are s, where s is a number between 0
#'   and 1. Setting \code{s = 0.5} reproduces the simulation of the
#'   predictors in Example 3 of Zou & Hastie (2005).
#'
#'   \code{simulate_variables_decaying_cor} returns a matrix of
#'   samples drawn from the multivariate normal distribution with zero
#'   mean and covariance S. S is a matrix with entries \code{S[i,j] =
#'   s^abs(i - j)} for all \code{i, j}, where s is a number between 0
#'   and 1. Setting \code{s = 0.5} reproduces the simulation of the
#'   predictors in Examples 1 and 2 of Zou & Hastie (2005).
#'
#'   \code{simulate_variables_grouped} returns a matrix of samples
#'   drawn following a procedure similar to Example 4 of Zou & Hastie
#'   (2005): each variable \code{X[,j]} is simulated as \code{X[,j] =
#'   Z[,k] + e}, where k is the group for variable j, and
#'   e is zero-mean Gaussian noise, \code{e = rnorm(n,sd = sx)}.
# 
#' @references
#'
#' Zou H, Hastie T (2005). \dQuote{Regularization and variable
#' selection via the Elastic Net.} \emph{Journal of the Royal
#' Statistical Society, Series B}, \bold{67}(2), 301-320.
#' 
#' @seealso \link{mlm_full_data}, \link{mlm_summary_data}
#'
#' @examples
#' TO DO: Add examples here.
#'
#' @importFrom utils modifyList
#' 
#' @export
#'
generate_mlm_full_data <- 
  function (n, nvar, num_nonzero,
            variables_simulator = correlated_variables_simulator(),
            coef_simulator = "+/-1", 
            noise_simulator = "normal",
            extras = generate_mlm_full_data_extras_default()) {
  #
  # TO DO:
  # - Create a couple of genotype matrices from 1kg data in
  #   ebverse-workflowr; see the SuSiEx paper for guidance.
  # - Turn the "simulate" functions into functions that 
  #   return functions.
  # 

  # Check and process the inputs.
  extras <- modifyList(generate_mlm_full_data_extras_default(),
                       extras,keep.null = TRUE)
  n_test <- extras$n_test
  if (n < 2)
    stop("n should be 2 or greater",domain = NA)
  if (n_test == 1)
    stop("n_test cannot be 1",domain = NA)
  if (nvar < 2)
    stop("nvar should be 2 or greater",domain = NA)
  if (num_nonzero == 0)
    warning("this will simulate a 'null' model in which none of the ",
            "variables affect outcome",domain = NA)
  if (num_nonzero > nvar)
    stop("num_nonzero cannot be greater than nvar",domain = NA)
  if (!is.function(variables_simulator))
    variables_simulator <- match.arg(variables_simulator)

  # Simulate the variables.
  n_total <- n + n_test
  if (!is.function(variables_simulator))
    stop("variables_simulator should be a function",domain = NA)
  X <- variables_simulator(n_total,nvar)
  if (!(is.matrix(X) & 
    nrow(X) == n & 
    ncol(X) == nvar))
     stop("the variables_simulator failed to produce an n x nvar matrix",
          domain = NA)
  if (is.null(rownames(X)) | 
      is.null(colnames(X)))
    stop("variables_simulator should supply both row and column names ",
         "to the output",domain = NA)
  varnames <- colnames(X)
      
  # Simulate the coefficients.
  b <- rep(0,nvar)
  if (num_nonzero > 0) {
    # TO DO.
  }
  names(b) <- varnames

  #  
  # TO DO: Add names to outputs.
  #

  # Split the data into a training set and a test set.
  # TO DO.

  # Outputs:
  # train, test.
  # X, y, b, pve
  return(list(b = b,X = X))
}

#' @rdname generate_mlm_data
#'
#' @export
#' 
generate_mlm_full_data_extras_default <- function()
  list(intercept      = 0, 
       covariates     = as.numeric(NA), 
       num_duplicated = 0,
       num_useless    = 0, 
       num_missing    = 0, 
       n_test         = 0)

#' @rdname generate_mlm_data
#'
#' @export
#' 
generate_mlm_summary_data <- function (X, y) {

}

#' @rdname generate_mlm_data
#'
#' @param s A number between 0 and 1 specifying the correlation
#'   structure of the variables. See \sQuote{Value} for details.
#'
#' @importFrom MASS mvrnorm
#' 
#' @export
#' 
correlated_variables_simulator <- function (s = 0.5) {
  if (s < 0 | s > 1)
    stop("s should be a number between 0 and 1",domain = NA)
  simulate_correlated_variables <- function (n, nvar) {
    if (nvar < 2)
      stop("nvar should be 2 or greater",domain = NA)
    S <- matrix(s,nvar,nvar)
    diag(S) <- 1
    X <- mvrnorm(n,rep(0,nvar),S)
    rownames(X) <- paste0("s",1:n)
    colnames(X) <- paste0("v",1:nvar)
    return(X)
  }
  return(simulate_correlated_variables)
}

#' @rdname generate_mlm_data
#' 
#' @importFrom MASS mvrnorm
#' 
#' @export
#' 
decaying_cor_variables_simulator <- function (s = 0.5) {
  if (s < 0 | s > 1)
    stop("s should be a number between 0 and 1",domain = NA)
  simulate_decaying_cor_variables <- function (n, nvar) {
    if (nvar < 2)
      stop("nvar should be 2 or greater",domain = NA)
    S <- s^abs(outer(1:nvar,1:nvar,"-"))
    X <- mvrnorm(n,rep(0,nvar),S)
    rownames(X) <- paste0("s",1:n)
    colnames(X) <- paste0("v",1:nvar)
    return(X)
  }
  return(simulate_decaying_cor_variables)
}

#' @rdname generate_mlm_data
#'
#' @param num_groups In the \dQuote{grouped variables} simulator, the
#'   variables are split into this many groups. See \sQuote{Value}
#'   for details.
#' 
#' @param sx The standard deviation of the Gaussian \dQuote{noise}
#'   added to the grouped variables. See \sQuote{Value} for details.
#'
#' @importFrom stats rnorm
#' 
#' @export
#' 
grouped_variables_simulator <- function (num_groups = 4, sx = 0.1) {
  simulate_grouped_variables <- function (n, nvar) {
    if (nvar < 2)
      stop("nvar should be 2 or greater",domain = NA)
    if (num_groups < 2 | num_groups > nvar)
      stop("num_groups should be greater than 1 and no more than nvar",
           domain = NA)
    Z <- matrix(rnorm(n*num_groups),n,num_groups)
    X <- matrix(rnorm(n*nvar,sd = sx),n,nvar)
    g <- rep(1:num_groups,
             each = ceiling(nvar/num_groups),
             length.out = nvar)
    X <- X + Z[,g]
    rownames(X) <- paste0("s",1:n)
    colnames(X) <- paste0("g",g,"_v",1:nvar)
    return(X)
  } 
  return(simulate_grouped_variables)
}
