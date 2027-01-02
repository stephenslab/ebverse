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
#' @param variables_simulator Specifies how the variables are
#'   simulated. It must be a function that accepts two input
#'   arguments: n, the number of samples to simulate; and nvar, the
#'   number of variables to simulate. The function must return an n
#'   x nvar matrix containing the simulated variables.
#'
#' @param coef_simulator Specifies how the coefficients are
#'   generated. It must be a function that accepts a single input
#'   argument, the number of coefficients to simulate, and returns a
#'   vector containing the simulated coefficients.
#'
#' @param noise_simulator Specifies how to the residuals
#'   (\dQuote{noise}) are simulated. It must be a function that
#'   accepts a single input argument, the number of samples, and
#'   returns a vector containing the simulated residuals.
#'
#' @param extras Describe the "extras" input argument here.
#' 
#' @return TO DO: Describe the return value here.
#'
#' @details TO DO: Explain what the "extras" do.
#' 
#' @section Variable Simulators:
#' 
#' A \code{correlated_variables_simulator} produces a matrix of
#' samples drawn from the multivariate normal distribution with zero
#' mean and covariance matrix S. S is a matrix with 1 along the
#' diagonal, and the off-diagonal entries are s, where s is a number
#' between 0 and 1. Setting \code{s = 0.5} reproduces the simulation
#' of the predictors in Example 3 of Zou & Hastie (2005).
#'
#' A \code{decaying_cor_variables_simulator} produces a matrix of
#' samples drawn from the multivariate normal distribution with zero
#' mean and covariance S. S is a matrix with entries \code{S[i,j] =
#' s^abs(i - j)} for all \code{i, j}, where s is a number between 0
#' and 1. Setting \code{s = 0.5} reproduces the simulation of the
#' predictors in Examples 1 and 2 of Zou & Hastie (2005).
#'
#' A \code{grouped_variables_simulator} produces a matrix of samples
#' drawn following a procedure similar to Example 4 of Zou & Hastie
#' (2005): each variable \code{X[,j]} is simulated as \code{X[,j] =
#' Z[,k] + e}, where k is the group for variable j, and e is zero-mean
#' Gaussian noise, \code{e = rnorm(n,sd = sx)}.
#'
#' @section Coefficient Simulators:
#'
#' A \code{uniform_coefficients_simulator} generates all nonzero
#' coefficients as +1 or -1, times \code{scale}.
#'
#' A \code{normal_coefficients_simulator} simulates nonzero
#' coefficients from the normal distribution with zero mean and
#' standard deviation given by \code{scale}.
#'
#' @section Noise Simulators:
#'
#' A \code{normal_noise_simulator} simulates residuals from a normal
#' distribution with zero mean and standard deviation given by
#' \code{scale}.
#'
#' A \code{t_noise_simulator} simulates residuals from a t
#' distribution with zero mean, scale parameter given by \code{scale}
#' and degrees of freedom \code{df}, such that the variance of the
#' residuals is \code{scale^2*df/(df-2)}
#' 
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
  function (n, 
            nvar, 
            num_nonzero,
            variables_simulator = correlated_variables_simulator(),
            coef_simulator = uniform_coefficients_simulator(),
            noise_simulator = normal_noise_simulator(),
            extras = generate_mlm_full_data_extras_default()) {
  #
  # TO DO:
  # - Create a couple of genotype matrices from 1kg data in
  #   ebverse-workflowr; see the SuSiEx paper for guidance.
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
        nrow(X) == n_total & 
        ncol(X) == nvar))
     stop("the variables_simulator failed to produce a matrix of the ",
          "requested dimension",domain = NA)
  if (is.null(rownames(X)) | 
      is.null(colnames(X)))
    stop("variables_simulator should supply both row and column names ",
         "to the output",domain = NA)
  varnames <- colnames(X)
      
  # Simulate the coefficients.
  b <- rep(0,nvar)
  if (num_nonzero > 0) {
    j <- sort(sample(nvar,num_nonzero))
    bj <- coef_simulator(num_nonzero)
    if (length(bj) != num_nonzero)
      stop("coef_simulator failed to produce the requested number of ",
           "coefficients",domain = NA)
    b[j] <- bj
  }
  names(b) <- varnames

  # Simulate the residuals ("noise").
  e <- noise_simulator(n_total)
  if (length(e) != n_total)
    stop("noise_simulator failed to produce the requested number of ",
         "residuals",domain = NA)

  # Compute y.
  intercept <- extras$intercept
  covariates <- extras$covariates
  if (all(is.na(covariates)))
    covariates <- rep(0,n)
  y <- drop(intercept + covariates + X %*% b + e)
  names(y) <- rownames(X)
  names(covariates) <- rownames(X)

  #  
  # TO DO: Add names to outputs.
  #

  # Split the data into a training set and a test set.
  # TO DO.

  # Outputs:
  # train, test.
  # X, y, b, pve
  return(list(X = X,
              y = y,
              intercept = intercept,
              covariates = covariates,
              b = b))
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
#'   variables are split into this many groups. See \sQuote{Variable
#'   Simulators} for details.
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

#' @rdname generate_mlm_data
#'
#' @param scale A number greater than zero specifying the scale of the
#'   coefficients or noise to simulate.
#' 
#' @export
#' 
uniform_coefficients_simulator <- function (scale = 1) {
  if (scale <= 0)
    stop("scale should be greater than zero",domain = NA)
  simulate_uniform_coefficients <- function (n)
    sample(c(+scale,-scale),n,replace = TRUE)
  return(simulate_uniform_coefficients)
}

#' @rdname generate_mlm_data
#'
#' @importFrom stats rnorm
#' 
#' @export
#' 
normal_coefficients_simulator <- function (scale = 1) {
  if (scale <= 0)
    stop("scale should be greater than zero",domain = NA)
  simulate_normal_coefficients <- function (n)
    rnorm(n,mean = 0,sd = scale)
  return(simulate_normal_coefficients)
}

#' @rdname generate_mlm_data
#'
#' @importFrom stats rnorm
#'
#' @export
#' 
normal_noise_simulator <- function (scale = 1) {
  if (scale <= 0)
    stop("scale should be greater than zero",domain = NA)
  simulate_normal_noise <- function (n)
    rnorm(n,mean = 0,sd = scale)
  return(simulate_normal_noise)
}

#' @rdname generate_mlm_data
#'
#' @param df Degrees of freedom for the t distribution.
#' 
#' @importFrom stats rt
#'
#' @export
#'
t_noise_simulator <- function (df = 4, scale = 1) {
  if (scale <= 0)
    stop("scale should be greater than zero",domain = NA)
  if (df <= 0)
    stop("df should be greater than zero",domain = NA)
  simulate_t_noise <- function (n)
    scale*rt(n,df)
  return(simulate_t_noise)
}
  
