#' @name ser_normal
#'
#' @title SER Family with Zero-Centered Normal Priors
#'
#' @description Methods for fitting and computing posterior statistics
#'   from single effect regression (SER) models in which the nonzero
#'   coefficients are i.i.d. normal with zero mean and a variance
#'   that can be learned to the data. 
#'
#' @inheritParams single_effect_regression
#'
#' @param prior Specification of the SER prior. This is a list with
#'   two components: \sQuote{prob}, a single number or a vector of
#'   numbers of the same length as the number of variables
#'   specifying the prior inclusion proabilities (if this is a
#'   single number, then the prior inclusion probabilities are the
#'   same for all variables); \sQuote{prior_variance}, a number
#'   specifying the prior variance of the nonzero coefficients. Note
#'   that if the prior inclusion probabilities do not add up to 1,
#'   then are automatically divided by the total to ensure that they
#'   are probabilities.
#' 
#' @param init_method When \code{init_method = "null"}, the initial
#'   guess for the posterior is that the posterior means of the
#'   coefficients are all zero. When \code{init_methd = "random"},
#'   the posterior means are initialized randomly. Alternatively,
#'   when \code{init_method} is a single number or a numeric vector,
#'   the posterior means are initialized to these values.
#' 
#' @return \code{init_ser_model_normal} and \code{fit_ser_model}
#'   return \sQuote{ser_normal} objects, inheriting from the
#'   \sQuote{ser} class. See \link{single_effect_regression} for
#'   details.
#'
#'   The \sQuote{summary} method returns a list with the following
#'   elements:
#'
#'   \item{family}{The SER family.}
#' 
#'   \item{nvar}{The number of variables.}
#'
#'   \item{numiter}{The number of model-fitting iterations
#'     performed.}
#'
#'   \item{lbf}{Log-Bayes factor comparing the SER model to the
#'     \dQuote{null} model (when b = 0).}
#'
#'   \item{prior_variance}{The prior variance of the nonzero
#'     coefficients.}
#' 
#' @details When \code{control$trace = TRUE}, the \sQuote{progress}
#'   return value is a data frame with the following five columns:
#'   \enumerate{
#' 
#'     \item \sQuote{iter}, iteration number.
#'
#'     \item \sQuote{lbf}, log-Bayes factor.
#'
#'     \item \sQuote{s0}, prior variance.
#' 
#'     \item \sQuote{delta.lbf}, change in the log-Bayes factor
#'     from one iteration to the next.
#'
#'     \item \sQuote{delta.s0}, change in the prior variance from
#'     one iteration to the next.
#'
#'   }
#'   This information is also printed to the console when
#'   \code{control$verbose = TRUE}.
#'  
#'   When \code{control$estimate_prior_variance = TRUE}, the
#'   prior variance parameter is estimated.
#' 
#' @seealso \link{single_effect_regression}, \link{susie}
#' 
#' @examples
#' # TO DO: Add one or several examples.
#' 
#' @importFrom utils modifyList
#' @importFrom stats rnorm
#' 
#' @export
#' 
init_ser_model_normal <- 
  function (variable.names, 
            prior = list(prob = 1/length(variable.names), 
                         prior_variance = 1),
            init_method = "null",
            control = list(),
            ...) {

  # Basic checks and processing of the inputs.
  nvar <- length(variable.names)
  if (length(prior$prob) != 1 & length(prior$prob) != nvar)
    stop("prior$prob should be a vector of length 1 or nvar",domain = NA)
  if (length(prior$prob) == 1)
    prior$prob <- rep(1,nvar)
  if (prior$prior_variance <= 0)
    stop("prior$prior_variance should be a positive number",domain = NA)
  storage.mode(prior$prob) <- "double"
  prior$prob <- prior$prob/sum(prior$prob)
  names(prior$prob) <- variable.names
  prior$prior_variance <- as.double(prior$prior_variance)
  control <- modifyList(ser_normal_control_default(),control,
                        keep.null = TRUE)

  # Make an initial guess for the posterior statistics.
  posterior <- data.frame(lbf  = as.numeric(NA),
                          pip  = prior$prob,
                          mean = 0,
                          var  = prior$prior_variance,
                          row.names = variable.names)
  if (is.numeric(init_method))
    posterior$mean <- init_method
  else if (init_method == "random")
    posterior$mean <- rnorm(nvar,0,sqrt(prior$prior_variance))
  else if (init_method != "null")
    stop("Invalid setting of 'init_method'")

  # Initialize the SER model.
  fit <- list(prior     = prior,
              lbf       = as.numeric(NA),
              KL        = as.numeric(NA),
              posterior = posterior,
              progress  = as.numeric(NA),
              control   = control)
  class(fit) <- c("ser_normal","ser","list")
  return(fit)
}

#' @rdname ser_normal
#' 
#' @export
#' 
ser_normal_control_default <- function()
  list(estimate_prior_variance = TRUE,
       paramtol = 1e-6,
       lbftol   = as.numeric(NA),
       maxiter  = 10,
       version  = "Rcpp",
       trace    = TRUE,
       verbose  = "none")

#' @rdname ser_normal
#'
#' @export
#' 
fit_ser_model.ser_normal <- function (fit, dat, 
                                      return_data = missing(dat), ...) {
  #
  # TO DO: 
  # - Add some simple unit tests.
  # - Give a small example illustrating its use.
  #
  force(return_data)
  if (missing(dat)) {
    if (is.null(fit$dat))
      stop("the data were not provided",domain = NA)
    dat <- fit$dat
  }  
  if (!inherits(dat,"ser_data"))
    stop("'dat' should be an object of class 'ser_data'",domain = NA)
        
  # Fit the SER model and compute the posterior statistics.
  res <- fit_ser_model_normal_core(dat,fit$prior,fit$lbf,fit$control)
  fit$prior     <- res$prior
  fit$lbf       <- res$lbf
  fit$KL        <- res$KL
  fit$posterior <- res$posterior
  progress      <- res$progress

  # Prepare the output.
  rownames(fit$posterior) <- rownames(dat)
  if (fit$control$trace) {
    if (is.data.frame(fit$progress)) {
      progress$iter <- progress$iter + max(fit$progress$iter)
      fit$progress <- rbind(fit$progress,progress)
    } else
      fit$progress <- progress
  } else
    fit$progress <- as.numeric(NA)
  if (return_data)
    fit$dat <- dat
  else
    fit["dat"] <- NULL
  return(fit)
}

# This implements the core model fitting algorithm for the single
# effect regression with normal priors.
fit_ser_model_normal_core <- function (dat, prior, lbf, control) {
  progress <- as.numeric(NA)

  # Estimate the prior variance parameter.
  if (control$estimate_prior_variance) {
    if (control$trace | control$verbose == "detailed") {
      progress <- as.data.frame(matrix(0,control$maxiter + 1,5))
      names(progress) <- c("iter","lbf","s0","delta.lbf","delta.s0")
      progress[,"iter"] <- seq(1,control$maxiter + 1)
      if (control$verbose == "detailed") {
        cat("iter         logBF         s0  d(logBF)     d(s0)\n")
      }
    }
    
    reason_for_stopping <- "maxiter"
    for (iter in 1:control$maxiter) {

      # Save some quantities that are used to monitor progress.
      current_state <- list(prior_variance = prior$prior_variance,lbf = lbf)

      # Perform the E and M steps.
      if (control$version == "R") {

        # E step.
        post <- compute_posterior_ebnm_normal(dat$bhat,dat$shat,
                                              prior$prior_variance)
        ans <- normalizelogweights(log(prior$prob) + post$lbf)
        lbf <- ans$weight_sum
        pip <- ans$probs
        b1  <- post$b1
        s1  <- post$s1

        # M-step.
        prior$prior_variance <- sum(pip * (b1^2 + s1))
      } else if (control$version == "Rcpp") {

        # E and M steps.
        post <- compute_posterior_ser_normal_rcpp(dat$bhat,dat$shat,
                                                  prior$prob,
                                                  prior$prior_variance)
        lbf <- post$ws
        pip <- drop(post$pip)
        b1  <- drop(post$b1)
        s1  <- drop(post$s1)
        prior$prior_variance <- post$s0_new
      } else
        stop("Invalid setting of control$version")

      # Update the progress data frame.
      if (is.data.frame(progress)) {
        progress[iter,"lbf"]       <- lbf
        progress[iter,"s0"]        <- prior$prior_variance
        progress[iter,"delta.lbf"] <- lbf - current_state$lbf
        progress[iter,"delta.s0"]  <- prior$prior_variance - 
                                        current_state$prior_variance
      }

      # Update the user about the algorithm's process.
      if (control$verbose == "detailed")
        cat(sprintf("%4d  %+12.6g  %9.4g  %+8.2g  %+8.2g\n",
                    progress[iter,"iter"],
                    progress[iter,"lbf"],
                    progress[iter,"s0"],
                    progress[iter,"delta.lbf"],
                    progress[iter,"delta.s0"]))
       
      # Check for errors as well as the stopping criteria. Some checks
      # are only performed after the first iteration.
      if (prior$prior_variance <= 0)
        stop("prior variance is zero or negative",domain = NA)
      if (iter > 1) {
        if (!is.na(current_state$lbf) && 
            !is.na(control$lbftol) &&
            lbf < current_state$lbf)
          warning("prior variance update decreased the likelihood",
                  domain = NA)
        if (!is.na(control$paramtol) &&
            abs(current_state$prior_variance - 
                prior$prior_variance) < control$paramtol) {
          reason_for_stopping <- "paramtol"
          break
        }
        if (!is.na(current_state$lbf) && 
            !is.na(control$lbftol) &&
            lbf - current_state$lbf < control$lbftol) {
          reason_for_stopping <- "lbftol"
          break
        }
      }
    }

    # Print a message explaining the reason for stopping. 
    if (control$verbose != "none") {
      if (reason_for_stopping == "paramtol")
        message("parameter estimation tolerance is met; model fitting ",
                "is stopped",domain = NA)
      else if (reason_for_stopping == "lbftol")
        message("Bayes factor tolerance is met; model fitting is stopped",
                domain = NA)
      else if (reason_for_stopping == "maxiter")
        message("model fitting is stopped because maximum number of ",
                "iterations was reached",domain = NA)
      else
        stop("unknown stopping condition")
    }
  }
  
  # Compute the posterior statistics one last time.
  current_state <- list(lbf = lbf)
  if (control$version == "R") {
    post <- compute_posterior_ebnm_normal(dat$bhat,dat$shat,
                                          prior$prior_variance)
    ans <- normalizelogweights(log(prior$prob) + post$lbf)
    lbf <- ans$weight_sum 
    pip <- ans$probs
    b1  <- post$b1
    s1  <- post$s1
  } else if (control$version == "Rcpp") {
    post <- compute_posterior_ser_normal_rcpp(dat$bhat,dat$shat,
                                              prior$prob,
                                              prior$prior_variance)
    lbf <- post$ws
    pip <- drop(post$pip)
    b1  <- drop(post$b1)
    s1  <- drop(post$s1)
  } else
    stop("Invalid setting of control$version")
  b2        <- s1 + b1^2
  post_mean <- pip*b1
  post_var  <- pip*b2 - post_mean^2

  # Compute the K-L divergence between the posterior and prior.
  KL <- compute_kl_ser(dat$bhat,dat$shat,post_mean,post_var,lbf)

  # Update the progress data frame to reflect the new posterior
  # calculations.
  if (control$trace) {
    iter <- iter + 1
    progress[iter,"lbf"]       <- lbf
    progress[iter,"s0"]        <- prior$prior_variance
    progress[iter,"delta.lbf"] <- lbf - current_state$lbf
    progress[iter,"delta.s0"]  <- 0
    progress <- progress[1:iter,]
  } else
    progress <- as.numeric(NA)

  # Prepare the output.
  posterior <- data.frame(lbf  = post$lbf,
                          pip  = pip,
                          mean = post_mean,
                          var  = post_var)
  return(list(prior     = prior,
              lbf       = lbf,
              KL        = KL,
              posterior = posterior,
              progress  = progress))
}

#' @rdname ser_normal
#'
#' @param object An object of class \sQuote{ser}.
#'
#' @importFrom stats variable.names
#'
#' @export
#' 
variable.names.ser_normal <- function (object, ...)
  names(object$prior$prob)

#' @rdname ser_normal
#'
#' @inheritParams single_effect_regression
#' 
#' @export
#' 
summary.ser_normal <- function (object, ...) {
  out <- list(family  = "ser_normal",
              nvar    = length(object$prior$prob),
              numiter = ifelse(is.data.frame(object$progress),
                               nrow(object$progress),
                               as.numeric(NA)),
              lbf     = object$lbf,
              prior_variance = object$prior$prior_variance)
  class(out) <- c("summary_ser_normal","list")
  return(out)
}

#' @rdname ser_normal
#' 
#' @param x An object of class \sQuote{ser}.
#' 
#' @export
#' 
print.summary_ser_normal <- function (x, ...) {
  cat(sprintf("Single effect regression (SER) model for %d variables.\n",
              x$nvar))
  cat("Prior on coefficients is i.i.d. normal with zero mean and ")
  cat(sprintf("variance %0.3f.\n",x$prior_variance))
  if (!is.na(x$lbf))
    cat(sprintf("SER (log) Bayes factor is %0.3f.\n",x$lbf))
  if (!is.na(x$numiter))
    cat(sprintf("%d EM updates were performed.\n",x$numiter))
  return(invisible(x))
}

# Compute the Bayes factor and posterior statistics for an EBNM model
# with a zero-centered normal prior. The inputs are the least-squares
# estimates (bhat), the variances of those estimates (s0), and the
# prior variance of the coefficients (s0). The outputs are the
# log-Bayes factor (lbf), the posterior mean estimates (b1), and the
# posterior variances (s1).
#
#' @importFrom stats dnorm
compute_posterior_ebnm_normal <- function (bhat, shat, s0) {
  lbf <- dnorm(bhat,0,sqrt(s0 + shat),log = TRUE) - 
         dnorm(bhat,0,sqrt(shat),log = TRUE)
  s1 <- 1/(1/s0 + 1/shat)
  b1 <- bhat*s1/shat
  return(list(lbf = lbf,b1 = b1,s1 = s1))
}
