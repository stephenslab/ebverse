#' @name single_effect_regression
#' 
#' @aliases ser
#' 
#' @title Generic interface for Single Effect Regression Models
#'
#' @description Methods for fitting single effect regression (SER)
#'   models and computing posterior statistics from summary
#'   data. Typically the model fitting involves estimating
#'   parameters in the prior (\dQuote{hyperparameters}) by
#'   maximizing the likelihood, but potentially other parameters
#'   could be estimated as well. The \sQuote{fit_ser_model} method
#'   is the main method for fitting SER models and returning key
#'   posterior statistics. SER models are implemented in a modular
#'   (object-oriented) interface, allowing for different
#'   types of SER families. See \sQuote{Details} for a general
#'   specification of SER classes, and see \link{ser_normal} for an
#'   example.
#'
#' @param variable.names The names of the variables in the
#'   SER model.
#' 
#' @param family The SER family. See \dQuote{Details} for more
#'   information.
#' 
#' @param prior An object, possibly a list, specifying the SER
#'   prior. The exact form of this input will depend on which SER
#'   model is used.
#'
#' @param init_method This argument specifies an initial guess of the
#'   posterior statistics.
#' 
#' @param control A list specifying settings that control the model
#'   fitting. See \sQuote{Details} for more information.
#'
#' @param \dots Other arguments.
#' 
#' @return \code{init_ser_model} and \code{fit_ser_model} return
#'   objects of class \sQuote{ser} storing key posterior statistics
#'   for all variables and the state of the SER model fit. It is a
#'   list with, at a minimum, the following elements:
#'
#'   \item{prior}{Data structure specifying the prior. This may
#'     include parameters that change during model fitting.}
#'
#'   \item{lbf}{Log-Bayes factor comparing the SER model to the
#'     \dQuote{null} model (when b = 0). The Bayes factors are not
#'     defined without data, so is \code{NA} when the model is
#'     initialized.}
#'
#'   \item{KL}{Kullback-Leibler divergence between the SER posterior
#'     distribution and the SER prior. It is \code{NA} when the model
#'     is initialized.}
#'
#'   \item{posterior}{A data frame with one row per variable and the
#'     following columns: \sQuote{lbf}, the log-Bayes factor;
#'     \sQuote{pip}, the posterior inclusion probability;
#'     \sQuote{mean}, the posterior mean of the regression
#'     coefficient; \sQuote{var}, the posterior variance of the
#'     regression coefficient. The posterior output from
#'     \code{init_ser_model} is only an initial guess. Also
#'     note that the Bayes factors are not defined without data,
#'     so \sQuote{lbf} is \code{NA} upon model initialization.}
#'
#'   \item{progress}{A data frame containing detailed information
#'     about progress on the model fitting.}
#' 
#'   \item{control}{A data structure, likely a list, containing the
#'     settings that affect how the model fitting is conducted. When
#'     \code{control$local = TRUE}, one or more parameters may be
#'     estimated \dQuote{locally} (that is, they are estimated in this
#'     SER only). When \code{control$global = TRUE}, one or more
#'     parameters may be estimated \dQuote{globally} (that is, they
#'     are estimated simultaneously within multiple SERs). The latter
#'     is onlyrelevant when the SER model is used as a building block
#'     for another model such as a SuSiE model.}
#'
#'   \item{dat}{When \code{return_data = TRUE}, this contains the 
#'     data that were used to fit the model.}
#'
#' @details A single effect regression (SER) model is a Bayesian
#'   multiple regression model in which only a single candidate
#'   variable is \dQuote{active} or \dQuote{included} (that is, the
#'   corresponding coefficient in the regression model is
#'   nonzero). The SER posterior distribution becomes a
#'   \dQuote{mixture} of simpler single-variable regression models.
#'
#'   The first element of an SER model is a multiple regression
#'   model of an outcome y,
#'   \deqn{y = Xb + e,}
#'   where \eqn{e} is a vector of independent, normally
#'   distributed error terms, \eqn{e \sim N(0, \sigma^2 I)}.
#'   The residual variance \eqn{\sigma^2} is assumed to be known.
#'
#'   The second element of a an SER model is an \emph{SER prior} on
#'   the coefficients vector \eqn{b}. An SER prior has the
#'   property that any \eqn{b} drawn from the prior has exactly
#'   one nonzero coefficient. For example, the SER model initialized
#'   by \code{init_ser_model_normal()} defines a prior in which
#'   coefficient \eqn{j} is nonzero with prior probability
#'   \eqn{\pi_j}, and the nonzero coefficient is assigned a normal
#'   prior with zero mean and a variance \eqn{\sigma_0^2} which may be
#'   estimated.
#'
#'   Because the SER posterior reduces to a mixture of single-variable
#'   regression models, the sufficient statistics needed to compute
#'   the posterior are the same as the sufficient statistics needed to
#'   compute the posterior under each single-variable model, such as
#'   the least-squares estimate of each coefficient and its variance.
#'
#'   There is an alternative and more general definition of a single
#'   effect regression model in which the SER model is defined as a
#'   \emph{mapping} from the prior settings and the single-variable
#'   statistics to a posterior distribution.
#' 
#'   The key steps of an analysis with a single effect regression are:
#'   \enumerate{
#'
#'   \item Prepare the data using the \code{prepare_ser_data} function.
#'
#'   \item Initialize the SER model and posterior statistics using the
#'     \code{init_ser_model} function.
#'
#'   \item Fit the model and compute posterior statistics from the
#'     fitted model using the \code{fit_ser_model} function.
#'   }
#' 
#'   The \code{control} argument is a list in which the named components
#'   will override the default model fitting settings. The default
#'   settings are typically defined by a separate function. For example,
#'   for the \sQuote{ser_normal} family the default settings are defined
#'   in \code{ser_normal_control_default()}. The exact model-fitting
#'   options will be different for each SER family, and may include:
#'   \describe{
#'
#'   \item{\code{trace}}{When \code{trace = TRUE}, progress on the model
#'     fitting is recorded and returned.}
#'
#'   \item{\code{verbose}}{When \code{verbose != "none"}, progress on the
#'     model fitting is outputted to the console.}
#'
#'   \item{\code{version}}{The algorithm implementation to use.}
#'
#'   \item{\code{paramtol}}{When this is not \code{NA}, stop the model
#'     fitting if the change in the prior variance parameter between two
#'     successive iterations is less than this value.}
#'
#'   \item{\code{lbftol}}{When this is not \code{NA}, stop the model
#'     fitting if the change in the log-Bayes factor between two
#'     successive iterations is less than this value.}
#' 
#'   \item{\code{maxiter}}{Terminate the model fitting after reaching
#'     this many iterations.}
#'   }
#' 
#' @section Design of single effect regression classes:
#' 
#'   \dQuote{single effect regression} (SER) class has at a minimum
#'   the following four elements:
#'   \enumerate{
#' 
#'   \item A function that initializes the SER model and posterior
#'     statistics (e.g., \code{init_ser_model_normal}). It returns an
#'     \sQuote{ser} model containing the initial parameter estimates
#'     and initial \dQuote{guesses} of the posterior statistics
#'     (they are guesses because we haven't seen the data yet).
#' 
#'   \item A \sQuote{fit_ser_model} method that takes at least two
#'     inputs, an \sQuote{ser} model and an \sQuote{ser_data} data
#'     set. It returns an updated SER model (object of class
#'     \sQuote{ser}). See \sQuote{Value} for details.
#'
#'   \item A \code{\link[stats]{variable.names}} method that returns
#'     the names of the variables.
#'
#'   \item A \code{\link{summary}} method that extracts the estimated
#'     model parameters and other quantities that may be useful.
#'  
#'   }
#'
#' @note This is a \sQuote{lightweight} interface with relatively few
#'   features and few checks; it is mainly used internally for the
#'   \link{susie} methods.
#'
#' @references
#'
#' Wang G, Sarkar A, Carbonetto P, Stephens M (2020). \dQuote{A simple
#' new approach to variable selection in regression, with application
#' to genetic fine mapping.} \emph{Journal of the Royal Statistical
#' Society, Series B}, \bold{82}, 1273-1300.
#'
#' Zou Y, Carbonetto P, Wang G, Stephens M (2022).
#' \dQuote{Fine-mapping from summary data with the \sQuote{Sum of
#' Single Effects} model.} \emph{PLoS Genetics}, \bold{18}(5),
#' e1010299.
#' 
#' @seealso \link{ser_normal}, \link{susie}
#'
#' @examples
#' # TO DO: Add one or several examples.
#' 
#' @export
#' 
init_ser_model <- function (variable.names, 
                            family = "normal",
                            prior = list(prob = 1/length(variable.names),
                                         prior_variance = 1),
                            init_method = "null",
                            control = list(),
                            ...) {
  family <- match.arg(family)
  if (family == "normal")
    fit <- init_ser_model_normal(variable.names,prior,init_method,
                                 control,...)
  return(fit)
}

#' @rdname single_effect_regression
#' 
#' @param bhat A numeric vector containing least-squares estimates of
#'   the coefficients.
#'
#' @param shat A numeric vector containing the variances of the
#'   least-squares estimates. (\bold{Note:} these are \emph{variances},
#'   not standard deviations or standard errors.)
#'
#' @param X A matrix of with rows corresponding to observations
#'   (samples) and columns corresponding to candidate explanatory
#'   variables.
#'
#' @param y A vector of regression outcomes.
#' 
#' @param residual_variance The residual variance parameter which is
#'   used to compute the the outputted statistics. This is only used
#'   when X, y are provided, but a residual variance setting should
#'   still be declared even if it is not actually used.
#'
#' @note In \code{prepare_ser_data}, only provide (bhat, shat) or
#'   (X, y); an error will occur if the wrong combination of data
#'   are provided.
#' 
#' @return \code{prepare_ser_data} returns a data frame with two
#'   columns: \sQuote{bhat}, the least-squares estimates of the
#'   coefficients; \sQuote{shat}, the variances of these
#'   estimates. See \sQuote{Details} for precise definitions of
#'   these terms.
#'   
#' @export
#' 
prepare_ser_data <- function (bhat, shat, X, y, residual_variance) {
  if (!((missing(X) & missing(y) & !missing(bhat) & !missing(shat)) |
        (!missing(X) & !missing(y) & missing(bhat) & missing(shat))))
    stop("Either {bhat, shat} or {X, y} should be provided ",
         "(and not both)",domain = NA)
  residual_variance <- as.double(residual_variance)
  if (missing(bhat) & missing(shat)) {
    J <- ncol(X)
    if (length(residual_variance) != 1)
      stop("residual_variance should be a single number",domain = NA)
    if (storage.mode(X) != "double")
      storage.mode(X) <- "double"
    storage.mode(y) <- "double"
    res  <- compute_lse(X,y,residual_variance)
    bhat <- res$bhat
    shat <- res$shat
  }
  if (length(bhat) != length(shat))
    stop("bhat and s should be the same length",domain = NA)
  if (length(bhat) < 2 | length(shat) < 2)
    stop("bhat and s should have at least two entries",domain = NA)
  if (is.null(names(bhat)) | is.null(names(shat)))
    stop("variables must be named by providing names for bhat and shat, or ",
         "column names for X",domain = NA)
  storage.mode(bhat) <- "double"
  storage.mode(shat) <- "double"
  dat <- data.frame(bhat = bhat,
                    shat = shat,
                    row.names = names(bhat))
  class(dat) <- c("ser_data","data.frame")
  attr(dat,"residual_variance") <- residual_variance
  return(dat)
}

#' @rdname single_effect_regression
#'
#' @param fit An object of class \sQuote{ser} that captures the state
#'   of an SER model fit, typically the output from running an
#'   \sQuote{init_ser_model} function, or an output from a previous
#'   \code{fit_ser_model} call.
#'
#' @param dat An object of class \sQuote{ser_data}, such as the
#'   output from a call to \code{prepare_ser_data}.
#' 
#' @param return_data If \code{return_data = TRUE}, the input data are
#'   included in the output.
#'
#' @export
#'
fit_ser_model <- function (fit, dat, return_data = missing(dat), ...)
   UseMethod("fit_ser_model")

#' @rdname single_effect_regression
#'
#' @param object An object of class \sQuote{ser}.
#' 
#' @return The summary method returns parameter estimates and other
#'   potentially useful information about the fitted SER model.
#' 
#' @export
#' 
summary.ser <- function (object, ...)
  list(family = class(object)[1],
       nvar = length(variable.names(object)))

#' @rdname single_effect_regression
#'
#' @param x An object of class \sQuote{ser}.
#' 
#' @export
#' 
print.ser <- function (x, ...) {
  print(summary(x))
  return(invisible(x))
}

# Compute the least-squares estimate and its variance given the data
# (X, y) and the residual variances (sigma).
compute_lse <- function (X, y, sigma) {
  xx   <- colSums(X^2)
  bhat <- drop(y %*% X)/xx
  shat <- sigma/xx
  names(bhat) <- colnames(X)
  names(shat) <- colnames(X)
  return(list(bhat = bhat,shat = shat))
}

# Compute KL(p_post || p_ser), the Kullback-Leibler divergence between
# the SER posterior and the SER prior. Note that this is a generic
# computation that works for any SER prior.
compute_kl_ser <- function (bhat, shat, b1, s1, lbf)
  -lbf + sum(b1*bhat/shat) - sum((s1 + b1^2)/shat)/2 

# Returns a CS at a given coverage level given the PIPs.
get_cs <- function (pip, coverage) {
  i <- order(pip,decreasing = TRUE)
  n <- which(cumsum(pip[i]) > coverage)[1]
  return(i[1:n])
}
