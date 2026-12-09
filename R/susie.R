#' @name susie
#'  
#' @title Fitting Sum of Single Effect (SuSiE) Models
#'
#' @description Methods for fitting \dQuote{Sum of Single Effect}
#'   (SuSiE) models and computing posterior statistics from SuSiE
#'   models. \sQuote{fit_susie_model} is the main function for
#'   fitting SuSiE models. Use the \sQuote{summary} method to get
#'   key posterior statistics such as posterior inclusion
#'   probabilities (PIPs) from the fitted model.
#'
#' @param variable.names The names of the variables in the SuSiE
#'   model.
#' 
#' @param L An integer, 1 or greater, specifying the number of single
#'   effects.
#'
#' @param ser An object of class \sQuote{ser} or a list of
#'   \sQuote{ser} objects specifying the SER family for each of the
#'   L single effect regressions. If \code{ser} is a list, it should
#'   have L elements.
#'
#' @param residual_variance Initial estimate of the residual variance
#'   parameter.
#'
#' @param control An object, possibly a list, specifying settings that
#'   affect the model fitting. See \sQuote{Details} for more
#'   information.
#'  
#' @return \code{init_susie_model} and \code{fit_susie_model} return
#'   objects of class \sQuote{susie} storing key posterior statistics
#'   for all variables and the state of the SuSiE model fit. It is a
#'   list with the following elements:
#'
#'   \item{ser}{The L single effect regression models which define the
#'     SuSiE posterior distribution.}
#'
#'   \item{residual_variance}{The residual variance parameter.}
#'
#'   \item{elbo}{The value of the ELBO (an approximate marginal
#'     likelihood) at the current model fit.}
#'
#'   \item{lbf}{Approximate log-Bayes factor comparing the SuSiE model
#'     to the \dQuote{null} model (b = 0).}
#'
#'   \item{ss}{The MLM summary statistics used in fitting the model.
#'     This is always returned even if \code{return_data = FALSE}.}
#' 
#'   \item{dat}{When \code{return_data = TRUE}, this contains the 
#'     data that were used to fit the model.}
#'
#'   \item{fitted_values}{The fitted values of \code{dat$ss$bhat}.}
#' 
#'   \item{progress}{A data frame containing detailed information about
#'     progress on the model fitting.}
#'
#'   \item{control}{A list containing the settings that affect how the
#'     model fitting is performed.}
#' 
#'   \item{version}{The version of the ebverse R package that was
#'     used to generate this object.}
#'
#' The susie \sQuote{summary} method returns a list with the following
#' elements:
#'
#'   \item{nvar}{The number of variables.}
#'
#'   \item{L}{The number of single effects.}
#'
#'   \item{elbo}{The value of the ELBO (an approximate marginal
#'     likelihood) at the current model fit.}
#'
#'   \item{lbf}{Approximate log-Bayes factor comparing the SuSiE model
#'     to the \dQuote{null} model (b = 0).}
#' 
#'   \item{residual_variance}{The residual variance parameter.}
#'
#'   \item{numiter}{The number of iterations of the IBSS model
#'     fitting algorithm performed.}
#'
#'   \item{fitted_values}{The fitted values of \code{dat$ss$bhat}.}
#' 
#'   \item{posterior}{A data frame with one row per variable and the
#'     following columns: \sQuote{pip}, the posterior inclusion
#'     probability; and \sQuote{mean}, the posterior mean of the
#'     regression coefficient.}
#'
#'   \item{credible_sets}{Credible sets estimated from the SuSiE model
#'     fit. For each SER, the CS is a set of variables such that the
#'     sum of the PIPs is equal to or greater than the specified
#'     target coverage.}
#' 
#' @seealso \link{single_effect_regression}, \link{mlm_data}
#'
#' @details
#' TO DO: Explain that the special case of L = 1 reduces to
#' a single effect regression.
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
#' @examples
#' # TO DO: Add one or several examples.
#'
#' @importFrom Rcpp evalCpp
#' @importFrom Matrix sparseMatrix
#' @importFrom utils packageVersion
#' 
#' @useDynLib ebverse
#'
#' @export
#' 
init_susie_model <- 
  function (variable.names, 
            L = 10, 
            ser = init_ser_model(variable.names,family = "normal",
                                 control = list(maxiter = 1,trace = FALSE)),
            residual_variance = 1, 
            control = list()) {
  #
  # NOTES: 
  # - This is a function that is intended to be part of the main
  #   user interface and so there should be more careful checking
  #   of the inputs.
  # 
  if (L < 1)
    stop("L should be at least 1",domain = NA)
  if (inherits(ser,"ser")) {
    ser <- rep(list(ser),L)
  } else if (is.list(ser)) {
    if (length(ser) != L)
      stop("'ser' does not match 'L'",domain = NA)
  } else
    stop("'ser' should be an object of class 'ser', or a list of ser ",
         "objects",domain = NA)
  if (is.null(names(ser)))
    names(ser) <- paste0("L",1:L)
  control <- modifyList(susie_control_default(),control,keep.null = TRUE)
  J <- length(variable.names)
  ss <- data.frame(bhat = rep(as.numeric(NA),J),
                   shat = rep(as.numeric(NA),J),
                   xs   = rep(as.numeric(NA),J),
                   row.names = variable.names)
  fit <- list(elbo              = as.numeric(NA),
              lbf               = as.numeric(NA),
              ss                = ss,
              ser               = ser,
              residual_variance = residual_variance,
              fitted_values     = as.numeric(NA),
              progress          = as.numeric(NA),
              control           = control)
  fit$version <- packageVersion("ebverse")
  class(fit) <- c("susie","list")
  return(fit)
}

#' @rdname susie
#'
#' @param fit An object of class \sQuote{susie} that captures the
#'   state of a SuSiE model fit, typically the output from running
#'   an \sQuote{init_susie_model} function, or an output from a
#'   previous \code{fit_susie_model} call.
#'
#' @param dat An object of class \sQuote{mlm_data}, for example the
#'   output from a call to \code{\link{prepare_mlm_full_data}} or
#'   \code{\link{prepare_mlm_summary_data}}. See \link{mlm_data}
#'   for other ways to create \sQuote{mlm_data} objects.
#' 
#' @param return_data If \code{return_data = TRUE}, the input data are
#'   included in the output.
#' 
#' @examples
#' # TO DO: Add example(s) here.
#' 
#' @export
#'
fit_susie_model <- function (fit, dat, return_data = missing(dat)) {
  #
  # TO DO:
  # - Write a "primer" on SuSiE in ebverse (working title: 
  #   "Revisiting SuSiE models through the ebverse").
  # - Look into the possibility of simulating data using the LD matrix
  #   instead of X.
  # - Update the pkgdown site.
  # - Ask Gao Wang about being an "external advisor".
  # - Fill out "Details", including: (i) a section defining the
  #   SuSiE model, (ii) a section on "Design of the SuSiE 
  #   model fitting and analysis interface", and (iii) a section
  #   on the "control" input argument.
  # - Document (in detail) the "progress" and "verbose" outputs
  #   for fit_susie_model(),
  # - Create a function to perform *model selection* or *model
  #   comparison* by calling susie with different settings of L, 
  #   e.g., compare_susie_models().
  # - Implement some benchmarking experiments to compare running time
  #   of susieR (old and new versions) and ebverse on a variety
  #   of data sets, both individual-level and summary.
  # - Implement a function to load PLINK data into R, then calls 
  #   prepare_mlm_full_data(). See the snpStats package.
  # - Implement a function to load the results of a PLINK association
  #   analysis into R, then calls prepare_mlm_summary_data().
  # - Start to develop a mr.ash implementation (start with writing up 
  #   the model and posterior computations in the Overleaf).
  # - Implement a "predict" method.
  # - Implement a "residuals" method.
  # - Implement a "fitted" method.
  # - Add residuals to summary method? (see lm)
  # - Add r.squared (see lm) or similar (e.g., pve) to summary method.
  # - Run R CMD check --as-cran.
  # - Write a function to simulate different X matrices---
  #   see https://github.com/stephenslab/dsc-linreg.
  #   (Use a coalescent simulator?)
  # - Implement some functions for simulating data from susie models.
  # - Research efficient storage of genotype data (e.g., "pgen").
  # - Think about how to make unit tests "efficient" (i.e., less code).
  # - Implement a new mlm_data object for PLINK "pgen" data sets.
  #   (Idea: specialized packages should be "Suggests".)
  # - Implement "global" estimation of parameters in the SER models.
  #

  # Check and process the inputs.
  if (!inherits(fit,"susie"))
    stop("'fit' should be an object of class 'susie'",domain = NA)
  if (!inherits(dat,"mlm_data"))
    stop("'dat' should be an object of class 'mlm_data'",domain = NA)
  force(return_data)
  if (missing(dat)) {
    if (is.null(fit$dat))
      stop("the data were not provided",domain = NA)
    dat <- fit$dat
  }  
  if (any(attr(dat$ss,"residual_variance") != 1)) 
    stop("dat$ss does not give the correct summary statistics",domain = NA)
  if (any(variable.names(fit) != variable.names(dat)))
      stop("variables in data do not match variables declared in model")
  L <- length(fit$ser)
  if (L == 1)
    message("Note: when L = 1, the SuSiE posterior does not depend on ",
            "the sample correlations between the variables, and ",
            "therefore they have no impact on the results")
    
  # Fit the SuSiE model and compute the posterior statistics.
  fit <- fit_susie_model_core(dat,fit,fit$control)

  # Prepare the output.
  if (return_data)
    fit$dat <- dat
  else
    fit["dat"] <- NULL
  return(fit)
}

# This implements the core SuSiE model fitting algorithm.
fit_susie_model_core <- function (dat, fit, control) {
  progress <- as.numeric(NA)
  if (control$trace | control$verbose == "detailed") {
    progress <- as.data.frame(matrix(0,control$maxiter,7))
    names(progress) <- c("iter","elbo","sigma","delta.elbo","delta.sigma",
                         "delta.coef","delta.pip")
    progress[,"iter"] <- 1:control$maxiter
    if (control$verbose == "detailed")
      cat("iter          ELBO      sigma   d(ELBO)  d(sigma)  d(coef)  ",
          "d(pip)\n") 
  }

  # Get the number of single effects.
  L <- length(fit$ser) 

  # Iterate the SER updates.
  reason_for_stopping <- "maxiter"
  for (iter in 1:control$maxiter) {

    # Save some quantities to monitor progress.
    b <- compute_post_mean_susie(fit$ser)
    current_state <- list(b    = b,
                          pip  = susie_get_pips(fit$ser),
                          elbo = fit$elbo,
                          residual_variance = fit$residual_variance)

    # Perform the SER updates.
    for (k in 1:L) {
      res <- susie_ibss_update(dat,fit$ser[[k]],L,b,fit$residual_variance)
      b <- res$b
      fit$ser[[k]] <- res$ser
    }

    # Compute the Bayes factor and ELBO.
    res      <- susie_compute_elbo(dat,fit)
    fit$lbf  <- res$lbf
    fit$elbo <- res$elbo
    erss     <- res$erss

    # Update the residual variance parameter.
    if (control$estimate_residual_variance)
      fit$residual_variance <- susie_update_residual_variance(dat,erss)

    # Update the progress data frame.
    if (is.data.frame(progress)) {
      pip <- susie_get_pips(fit$ser)
      progress[iter,"elbo"]        <- fit$elbo
      progress[iter,"sigma"]       <- fit$residual_variance
      progress[iter,"delta.elbo"]  <- fit$elbo - current_state$elbo
      progress[iter,"delta.sigma"] <- fit$residual_variance - 
                                      current_state$residual_variance
      progress[iter,"delta.coef"]  <- max(abs(b - current_state$b))
      progress[iter,"delta.pip"]   <- max(abs(pip - current_state$pip))
    }

    # Update the user about the algorithm's process.
    if (control$verbose == "detailed")
      cat(sprintf("%4d  %+12.6g  %9.4g  %+8.2g  %+8.2g  %7.2g  %7.2g\n",
                  progress[iter,"iter"],
                  progress[iter,"elbo"],
                  progress[iter,"sigma"],
                  progress[iter,"delta.elbo"],
                  progress[iter,"delta.sigma"],
                  progress[iter,"delta.coef"],
                  progress[iter,"delta.pip"]))
      
    # Check for errors as well as the stopping criteria. Some checks
    # are only performed after the first iteration.
    if (fit$residual_variance <= 0)
      stop("prior variance is zero or negative",domain = NA)
    if (iter > 1) {
      if (!is.na(current_state$elbo) && 
          !is.na(control$elbotol) &&
          fit$elbo < current_state$elbo)
        warning("updates decreased the ELBO",domain = NA)
      if (!is.na(control$paramtol) &&
          max(abs(current_state$pip - pip)) < control$paramtol) {
        reason_for_stopping <- "paramtol"
        break
      }
      if (!is.na(current_state$elbo) && 
          !is.na(fit$elbo) &&
          !is.na(control$elbotol) &&
          fit$elbo - current_state$elbo < control$elbotol) {
        reason_for_stopping <- "elbotol"
        break
      }
    }
  }

  # Print a message explaining the reason for stopping.
  if (control$verbose != "none") {
    if (reason_for_stopping == "paramtol")
      message("parameter estimation tolerance is met; model fitting ",
              "is stopped",domain = NA)
    else if (reason_for_stopping == "elbotol")
      message("ELBO tolerance is met; model fitting is stopped",
              domain = NA)
    else if (reason_for_stopping == "maxiter")
      message("model fitting is stopped because maximum number of ",
              "iterations was reached",domain = NA)
    else
      stop("unknown stopping condition")
  }
      
  # Prepare the output.
  fit$ss <- data.frame(bhat = dat$ss$bhat,
                       shat = dat$ss$shat,
                       xs   = dat$xs,
                       row.names = variable.names(dat))
  b <- compute_post_mean_susie(fit$ser)
  fit$fitted_values <- dat$ss$shat * compute_XtXb(dat,b)
  names(fit$fitted_values) <- variable.names(dat)
  if (control$trace) {
    progress <- progress[1:iter,]
    if (is.data.frame(fit$progress)) {
      progress$iter <- progress$iter + max(fit$progress$iter)
      fit$progress <- rbind(fit$progress,progress)
    }
    else 
      fit$progress <- progress
  } else
    fit$progress <- as.numeric(NA)
  return(fit)
}
 
#' @rdname susie
#' 
#' @export
#' 
susie_control_default <- function() 
  list(estimate_residual_variance = TRUE,
       paramtol = 1e-6,
       elbotol  = as.numeric(NA),
       maxiter  = 100,
       version  = "R",
       trace    = TRUE,
       verbose  = "detailed")

#' @rdname susie
#'
#' @param object An object of class \dQuote{susie}.
#' 
#' @param \dots Other arguments. (TO DO: Explain what this is used for
#'   in the print.summary_susie method.)
#' 
#' @importFrom stats variable.names
#'
#' @export
#' 
variable.names.susie <- function (object, ...)
  rownames(object$ss)

#' @rdname susie
#' 
#' @param coverage A number between 0 and 1 specifying the target
#'   coverage level for the credible sets.
#' 
#' @export
#' 
summary.susie <- function (object, coverage = 0.95, ...) {
  pip  <- susie_get_pips(object$ser)
  b    <- compute_post_mean_susie(object$ser)
  v    <- compute_post_var_susie(object$ser)
  post <- data.frame(pip  = pip,
                     mean = b,
                     var  = v,
                     row.names = variable.names(object))
  cs  <- susie_get_credible_sets(object,post,coverage)
  out <- list(nvar              = nrow(object$ss),
              L                 = length(object$ser),
              elbo              = object$elbo,
              lbf               = object$lbf,
              residual_variance = object$residual_variance,
              numiter           = ifelse(is.data.frame(object$progress),
                                         nrow(object$progress),
                                         as.numeric(NA)),
              fitted_values     = object$fitted_values,
              posterior         = post,
              ser               = lapply(object$ser,summary),
              credible_sets     = cs,
              cs_summary        = susie_make_cs_summary(object,cs),
              cs_variables      = susie_get_cs_variables(cs))
  class(out) <- c("summary_susie","list")
  return(out)
}

#' @rdname susie
#'
#' @param x An object of class \sQuote{susie}.
#' 
#' @export
#' 
print.susie <- function (x, ...) {
  print(summary(x))
  return(invisible(x))
}

#' @rdname susie
#'
#' @export
#' 
print.summary_susie <- function (x, coverage = 0.95, ...) {
  L <- x$L
  cs <- x$credible_sets
  cat(sprintf("SuSiE model for %d variables with L=%d single %s.\n",
              x$nvar,L,ifelse(L == 1,"effect","effects")))
  cat(sprintf("residual variance is %0.4f.\n",x$residual_variance))
  if (!is.na(x$lbf))
    cat(sprintf("(log) Bayes factor is %0.4f.\n",x$lbf))
  if (!is.na(x$elbo))
    cat(sprintf("ELBO is %0.4f.\n",x$elbo))
  if (!is.na(x$numiter)) {
    cat(sprintf("%d iterations ",x$numiter))
    cat("of the IBSS algorithm were completed.\n")
  }
  a <- 100*attr(cs,"target_coverage")
  cs_sizes <- x$cs_summary$size
  if (L == 1) {
    cat(sprintf("The %0.0f%% CS contains %d %s.\n",a,cs_sizes,
                ifelse(cs_sizes == 1,"variable","variables")))
  } else {
    cat(sprintf("The smallest %0.0f%% CS has %d %s; ",a,min(cs_sizes),
                ifelse(min(cs_sizes) == 1,"variable","variables")))
    cat(sprintf("the largest has %d %s.\n",max(cs_sizes),
                ifelse(max(cs_sizes) == 1,"variable","variables")))
  }
  cat(sprintf("%d variables are included in at least one %0.0f%% CS.\n",
              nrow(x$cs_variables),a))
  cat("Credible set summary:\n")
  print(x$cs_summary,...)
  return(invisible(x))
}

#' @rdname susie
#'
#' @importFrom stats coef
#'
#' @export
#'
coef.susie <- function (object, ...)
  compute_post_mean_susie(object$ser)

#' @rdname susie
#' 
#' @importFrom stats residuals
#'
#' @export
#' 
residuals.susie <- function (object, ...) {
  out <- do.call(cbind,lapply(object$ser,function (x) x$dat$bhat))
  rownames(out) <- variable.names(object)
  colnames(out) <- names(object$ser)
  return(out)
}

#' @rdname susie
#'
#' @param newdata Document "newdata" input argument here.
#' 
#' @importFrom stats predict
#'
#' @export
#' 
predict.susie = function (object, newdata, ...) {
  #
  # TO DO: I need to think about the design of the predict method and
  # what we actually want to predict (consider the case when we only
  # have summary data).
  #
  stop("susie 'predict' method is not yet implemented")
}

#' @rdname susie
#'
#' @param font_size Specifies the font size for the plot.
#' 
#' @importFrom rlang .data
#' @importFrom ggplot2 ggplot
#' @importFrom ggplot2 aes
#' @importFrom ggplot2 geom_point
#' @importFrom ggplot2 geom_abline
#' @importFrom ggplot2 xlim
#' @importFrom ggplot2 ylim
#' @importFrom ggplot2 labs
#' @importFrom cowplot theme_cowplot
#' 
#' @export
#' 
plot.susie <- function (x, font_size = 12, ...) {
  #
  # TO DO NEXT: Modify this plot to show a (very) simple PIP plot.
  # 
  dat <- data.frame(bhat = x$ss$bhat,susie = coef(x))
  xmin <- min(c(dat$bhat,dat$susie))
  xmax <- max(c(dat$bhat,dat$susie))
  return(ggplot(dat,aes(x = .data$bhat,y = .data$susie)) +
         geom_point() +
         geom_abline(intercept = 0,slope = 1,color = "magenta",
                     linetype = "dotted") +
         xlim(xmin,xmax) +
         ylim(xmin,xmax) +
         labs(x = "least squares estimate",y = "susie estimate") +
         theme_cowplot(font_size))
}

# Compute the posterior inclusion probabilities (PIPs) given the
# single effect regression PIPs.
susie_get_pips <- function (ser_list) {
  varnames <- variable.names(ser_list[[1]])
  J <- length(varnames)
  L <- length(ser_list)
  pip <- rep(1,J)
  for (k in 1:L)
    pip <- pip * (1 - ser_list[[k]]$posterior$pip)
  pip <- 1 - pip
  names(pip) <- varnames
  return(pip)
}

# Compute the posterior mean of "b" in a SuSiE model using the
# posterior means of the coefficients in the individual single effect
# regressions. Input "ser_list" is a list of single effect
# regressions.
compute_post_mean_susie <- function (ser_list) {
  L <- length(ser_list)
  varnames <- variable.names(ser_list[[1]])
  J <- length(varnames)
  b <- rep(0,J)
  for (k in 1:L)
    b <- b + ser_list[[k]]$posterior$mean
  names(b) <- varnames
  return(b)
}

# Compute the posterior variance of "b" in a SuSiE model. Input
# "ser_list" is a list of single effect regressions.
compute_post_var_susie <- function (ser_list) {
  L <- length(ser_list)
  varnames <- variable.names(ser_list[[1]])
  J <- length(varnames)
  b <- rep(0,J)
  b2 <- rep(0,J)
  for (k in 1:L) {
    post <- ser_list[[k]]$posterior
    b    <- b + post$mean
    b2   <- b2 + post$var + post$mean^2
  }
  out <- b2 - b^2
  names(out) <- varnames
  return(out)
}

# This implements the core update of the IBSS algorithm for susie,
# which involves updating the (approximate) posterior distribution for
# one SER while the other SERs remain fixed. Here, "ser" the SER that
# will be updated.
#
#' @importFrom stats setNames
susie_ibss_update <- function (dat, ser, L, b, sigma) {
  bhat     <- dat$ss$bhat
  d        <- dat$ss$shat
  varnames <- variable.names(ser)
  if (L > 1) {
    bk   <- ser$posterior$mean
    b    <- b - bk
    bhat <- bhat - d*compute_XtXb(dat,b)
  } 
  dat_ser <- prepare_ser_data(bhat = setNames(bhat,varnames),
                              shat = setNames(sigma*d,varnames),
                              residual_variance = 1)
  ser <- fit_ser_model(ser,dat_ser,return_data = TRUE)
  bk <- ser$posterior$mean
  sk <- ser$posterior$var
  if (L > 1)
    b <- b + bk
  return(list(ser = ser,b = b))
}

# Compute the log-likelihood under the "null" (b = 0) model.
compute_null_loglik <- function (dat, sigma) {
  n <- dat$n
  yy <- (n-1)*dat$var_y
  return(-(yy/sigma + n*log(2*pi*sigma))/2)
}

# Compute the "expected sum of squares" (ERSS) for the SuSiE model,
# omitting the crossprod(y) term.
susie_compute_erss_without_yy <- function (dat, ser_list) {
  L <- length(ser_list)
  b <- compute_post_mean_susie(ser_list)
  d <- dat$ss$shat
  xy <- dat$ss$bhat/d
  erss <- sum(b*compute_XtXb(dat,b)) - 2*sum(b*xy)
  for (k in 1:L) {
    bk   <- ser_list[[k]]$posterior$mean
    sk   <- ser_list[[k]]$posterior$var
    erss <- erss - sum(bk*compute_XtXb(dat,bk)) + sum((sk + bk^2)/d)
  }
  return(erss)
}

# Return (1) ERSS, (2) approximate log-Bayes factor, (3) ELBO. See
# the susie_compute_erss_without_yy function for what we mean by the
# "ERSS".
susie_compute_elbo <- function (dat, fit) {
  L     <- length(fit$ser)
  sigma <- fit$residual_variance
  llik0 <- compute_null_loglik(dat,sigma)
  erss  <- susie_compute_erss_without_yy(dat,fit$ser)
  if (L == 1) {
    KL  <- fit$ser[[1]]$KL
    lbf <- fit$ser[[1]]$lbf
  } else {
    KL  <- sapply(fit$ser,"[[","KL")
    lbf <- -erss/(2*sigma) - sum(KL)
  }
  return(list(erss = erss,lbf = lbf,elbo = llik0 + lbf))
}

# Output the EM update for the residual variance. See the
# susie_compute_erss_without_yy function for an explanation of the
# "erss" input.
susie_update_residual_variance <- function (dat, erss) {
  n <- dat$n
  yy <- (n-1)*dat$var_y
  return((yy + erss)/n)
}

# Returns L credible sets, one for each single effect.
susie_get_credible_sets <- function (fit, posterior, coverage) {
  varnames   <- variable.names(fit)
  L          <- length(fit$ser)
  out        <- vector("list",L)
  names(out) <- names(fit$ser)
  for (k in 1:L) {
    pip <- fit$ser[[k]]$posterior$pip
    cs  <- get_cs(pip,coverage)
    out[[k]] <- data.frame(index = cs,
                           name  = varnames[cs],
                           pip   = pip[cs],
                           mean  = posterior[cs,"mean"],
                           var   = posterior[cs,"var"],
                           stringsAsFactors = FALSE)
    rownames(out[[k]]) <- NULL
  }  
  attr(out,"target_coverage") <- coverage
  return(out)
}

# Given a list of credible sets (cs) --- that is, an output from the
# function susie_get_credible _sets() --- create a data frame
# containing a summary of the credible sets.
susie_make_cs_summary <- function (fit, cs) {
  L <- length(cs)
  out <- data.frame(row.names = names(cs),
                    index     = 1:L,
                    lbf       = sapply(fit$ser,"[[","lbf"),
                    size      = sapply(cs,nrow),
                    sentinel  = sapply(cs,function (x) {
                                  j <- which.max(x$pip)
                                  return(x[j,"name"])
                                }),
                    stringsAsFactors = FALSE)
  return(out)
}

# Given a list of credible sets (cs) --- that is, an output from the
# function susie_get_credible_sets() --- create a single data frame
# listing all the variables included in at least one CS (without
# listing any variable more than once).
susie_get_cs_variables <- function (cs) {
  L <- length(cs)
  out <- NULL
  for (k in 1:L) {
    x    <- cs[[k]]
    x$cs <- k
    out  <- rbind(out,x)
  }
  d   <- duplicated(out$index)
  out <- out[!d,]
  i   <- order(out$index,decreasing = FALSE)
  out <- out[i,]
  out$cs <- factor(out$cs,1:L)
  return(out)
}
