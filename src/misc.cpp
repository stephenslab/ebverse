#include "misc.h"

using namespace arma;

// Given a vector of log-weights (lw), compute the following in a
// numerically stafe way: (1) weight_sum = sum(w), and (2) probs =
// w/sum(w), where w = exp(lw).
double normalizelogweights (const arma::vec& lw, arma::vec& probs) {
  double a = max(lw);

  // Compute w = exp(lw - a).
  probs = exp(lw - a);
  
  // Compute weight_sum = log(sum(w)).
  double weight_sum = a + log(sum(probs));

  // Compute probs = w/sum(w).
  probs /= sum(probs);

  return weight_sum;
}
