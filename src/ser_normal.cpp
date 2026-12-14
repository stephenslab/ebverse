#include "misc.h"
#include <RcppArmadillo.h>

using namespace arma;

// Compute the Bayes factor and posterior statistics for a single
// effect regression in which the prior on the coefficients is an
// i.i.d. zero-centered normal with variance (s0). The inputs bhat and
// shat are the summary data: least-squares estimates (bhat) and
// variances of those estimates (shat).
//
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::export]]
Rcpp::List compute_posterior_ser_normal_rcpp (const arma::vec& bhat, 
					      const arma::vec& shat,
					      const arma::vec& prior_prob,
					      double s0) {

  // Compute the log-Bayes factors,
  //
  //   lbf = dnorm(bhat,0,sqrt(s0 + shat),log = TRUE) - 
  //         dnorm(bhat,0,sqrt(shat),log = TRUE)
  //
  vec lbf = bhat % bhat;
  vec ss = shat + s0;
  lbf *= s0;
  lbf /= shat % ss;
  lbf += log(shat / ss);
  lbf /= 2.0;

  // Compute the posterior variances, s1 = 1/(1/s0 + 1/shat).
  vec s1 = s0 * (shat / ss);

  // Compute the posterior means.
  vec b1 = bhat % s1 / shat;

  // Compute the posterior inclusion probabilities (pip) and the
  // log-Bayes factor (lbf).
  lbf += log(prior_prob);
  vec pip = lbf;
  double ws = normalizelogweights(lbf,pip);

  // Compute the M-step update for the prior variance parameter,
  double s0_new = sum(pip % (b1 % b1 + s1));

  // Return the log-Bayes factor (ws), M-step update for the prior
  // variance (s0_new), the single-variable log-Bayes factors (lbf),
  // PIPs (pip), posterior means (b1), and posterior variances (s1).
  return Rcpp::List::create(Rcpp::Named("ws")     = ws,
			    Rcpp::Named("s0_new") = s0_new,
			    Rcpp::Named("lbf")    = lbf,
			    Rcpp::Named("pip")    = pip,
			    Rcpp::Named("b1")     = b1,
			    Rcpp::Named("s1")     = s1);
}

